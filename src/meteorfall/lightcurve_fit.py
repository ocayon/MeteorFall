"""Fit where a meteoroid released its mass to an observed light curve.

The flares of a fireball are where its main body released mass. Here the main body releases dust at
height-anchored :class:`~meteorfall.fragmentation.FragmentationEvent` s, and a least-squares fit finds the entry
mass and the fraction of the main body released at each event that best reproduce the observed absolute
magnitudes against height (:func:`~meteorfall.lightcurve.model_light_curve`). The meteoroid's other properties
(drag, ablation, density) and the luminous efficiency are fixed.

:func:`fit_releases` runs in two stages:

1. **grid**: a release at every height of a regular grid, heights fixed. It needs no first guess of where the
   flares are, which noisy light curves do not give.
2. **events**: starting from the grid fit, the heights of the releases that take a noticeable fraction of the
   main body (:func:`noticeable_releases`) are fitted as well, each between its neighbours. The other releases
   stay on the grid: together they stand for a gradual loss of mass, such as erosion.

The released dust ablates at once; its grains fly and slow down as single bodies (``grains="flight"``,
:mod:`.grains`), so dust released high up glows for up to seconds, as an eroding fragment's grains do. Releases
on the 1 km grid then reproduce a light curve made by MetSim's eroding fragments (issue #2) to 0.17 mag; eroding
releases themselves were tried: they are slower by more than a factor 30, and the runs that finished did not fit
better. The main body
that survives the last release carries on to the ground. Fragments that keep glowing after they separate (MetSim's "F" fragments) are not modelled: their
light is attributed to releases along the main body's path.

Each evaluation flies the whole fall; the Jacobian (one flight per parameter) is flown in parallel.
"""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
import math
import os

import numpy as np
from scipy.optimize import least_squares

from .atmosphere import AtmosphereTable
from .cases import FallObservation, MeteoroidProperties
from .dynamics import FragmentDynamics, IntegrationSettings
from .fragmentation import FragmentationEvent
from .lightcurve import model_light_curve
from .randomness import NumpyRandomSource
from .simulation import simulate_fall
from .wind import WindProfile

FIT_SETTINGS = IntegrationSettings(relative_tolerance=1e-7, absolute_tolerance=1e-7, record_tracks=True)
"""Integration settings of the fit: tracks recorded; tolerances relaxed a little for speed."""

FAINT_MAGNITUDE = 0.0
"""Magnitude given to the model where it radiates nothing (or less), so that residuals stay finite."""

MAX_FRACTION = 0.995
"""Largest fraction of the main body one release may take."""


def dust_releases(heights_m, fractions) -> tuple[FragmentationEvent, ...]:
    """Events that release a fraction of the main body as dust at each height (no fragments shed).

    Args:
        heights_m: Heights of the releases, descending [m].
        fractions: Fraction of the main body released at each height.

    Returns:
        tuple[FragmentationEvent, ...]: Height-anchored events.
    """
    return tuple(
        FragmentationEvent(math.inf, (float(f), float(f)), (0.0, 0.0), 0, height_m=float(h))
        for h, f in zip(heights_m, fractions, strict=True)
    )


def released_masses(mass_kg: float, fractions: np.ndarray) -> np.ndarray:
    """Mass released by each of a sequence of releases [kg] (ablation between them not included)."""
    fractions = np.asarray(fractions, dtype=float)
    remaining = mass_kg * np.cumprod(np.concatenate([[1.0], 1.0 - fractions[:-1]]))
    return remaining * fractions


@dataclass(frozen=True)
class LightCurveModel:
    """The fixed part of a light-curve fit: trajectory, air, meteoroid and the light-curve settings.

    Attributes:
        observation (FallObservation): Trajectory and epoch.
        meteoroid (MeteoroidProperties): Meteoroid; its mass and events are replaced by the fit.
        atmosphere (AtmosphereTable): Air density and temperature.
        wind (WindProfile): Wind profile.
        settings (IntegrationSettings): Integration settings (must record tracks).
        time_step_s (float): Time step of the model light curve [s].
        dust_flare_s (float): Decay time of a dust flare [s].
        efficiency (str): Luminous efficiency model.
        exposure_s (float): Exposure of the observed frames [s]; the model curve is averaged over it.
        grains (str): Light of the released dust: ``"flight"`` (default: its grains fly and slow down) or
            ``"flare"`` (:func:`model_light_curve`).
    """

    observation: FallObservation
    meteoroid: MeteoroidProperties
    atmosphere: AtmosphereTable
    wind: WindProfile
    settings: IntegrationSettings = FIT_SETTINGS
    time_step_s: float = 0.005
    dust_flare_s: float = 0.05
    efficiency: str = "borovicka2020"
    exposure_s: float = 1.0 / 30.0
    grains: str = "flight"

    def meteoroid_with(self, mass_kg: float, events: tuple[FragmentationEvent, ...]) -> MeteoroidProperties:
        """The meteoroid with the given entry mass and events."""
        return replace(self.meteoroid, mass_kg=mass_kg, events=events)

    def magnitudes(self, meteoroid: MeteoroidProperties, heights_m: np.ndarray) -> np.ndarray:
        """Model absolute magnitude at the given heights of the main body (then of the luminous fragments).

        Args:
            meteoroid (MeteoroidProperties): Meteoroid to fly.
            heights_m (np.ndarray): Heights [m].

        Returns:
            np.ndarray: Absolute magnitudes, at most :data:`FAINT_MAGNITUDE`.
        """
        result = simulate_fall(
            self.observation, meteoroid, self.atmosphere, self.wind, NumpyRandomSource(0), self.settings
        )
        dynamics = FragmentDynamics(meteoroid, self.atmosphere, self.wind, self.observation.ground_height_m,
                                    self.settings)  # fmt: skip
        curve = model_light_curve(result, dynamics, self.atmosphere, self.time_step_s, self.dust_flare_s,
                                  efficiency=self.efficiency, exposure_s=self.exposure_s,
                                  grains=self.grains)  # fmt: skip
        order = np.argsort(curve.height_m)
        magnitude = np.minimum(curve.magnitude[order], FAINT_MAGNITUDE)
        return np.interp(heights_m, curve.height_m[order], magnitude)


@dataclass(frozen=True)
class ReleaseFit:
    """Entry mass and dust releases fitted to a light curve.

    Attributes:
        mass_kg (float): Entry mass [kg].
        release_heights_m (np.ndarray): Heights of the releases [m], descending.
        release_fractions (np.ndarray): Fraction of the main body released at each height.
        heights_m (np.ndarray): Heights of the observed points used [m].
        observed (np.ndarray): Observed absolute magnitudes.
        model (np.ndarray): Model absolute magnitudes at the same heights.
        n_flights (int): Flights of the fall used by the fit.
        message (str): Why the least-squares solver stopped.
    """

    mass_kg: float
    release_heights_m: np.ndarray
    release_fractions: np.ndarray
    heights_m: np.ndarray
    observed: np.ndarray
    model: np.ndarray
    n_flights: int
    message: str = ""

    @property
    def residuals(self) -> np.ndarray:
        """Observed minus model magnitude."""
        return self.observed - self.model

    @property
    def rms_mag(self) -> float:
        """Root-mean-square residual [mag]."""
        return float(np.sqrt(np.mean(self.residuals**2)))

    @property
    def released_mass_kg(self) -> np.ndarray:
        """Mass released at each height [kg] (ablation between releases not included)."""
        return released_masses(self.mass_kg, self.release_fractions)

    @property
    def events(self) -> tuple[FragmentationEvent, ...]:
        """The releases as height-anchored events."""
        return dust_releases(self.release_heights_m, self.release_fractions)


_WORKER: dict = {}


def _init_worker(model: LightCurveModel, heights_m: np.ndarray) -> None:
    _WORKER.update(model=model, heights_m=heights_m)


def _flight(parameters: tuple[float, np.ndarray, np.ndarray]) -> np.ndarray:
    mass_kg, release_heights_m, fractions = parameters
    model: LightCurveModel = _WORKER["model"]
    return model.magnitudes(model.meteoroid_with(mass_kg, dust_releases(release_heights_m, fractions)),
                            _WORKER["heights_m"])  # fmt: skip


def fit_light_curve(
    model: LightCurveModel,
    heights_m: np.ndarray,
    magnitudes: np.ndarray,
    release_heights_m: np.ndarray,
    mass_guess_kg: float,
    fraction_guess: float | np.ndarray = 0.05,
    fit_heights: bool | np.ndarray = False,
    sparsity: float = 0.0,
    max_iterations: int = 100,
    workers: int | None = None,
) -> ReleaseFit:
    """Fit the entry mass and the dust released at given heights to an observed light curve.

    Least squares on the magnitude residuals (Trust Region Reflective). The parameters are the log10 of the
    entry mass (within a factor 100 of the guess), the fraction of each release (0 to :data:`MAX_FRACTION`) and,
    with ``fit_heights``, the heights of the chosen releases in km, each bounded halfway to its neighbours'
    starting heights (and below the start of the trajectory) so that the order of the releases is kept. The
    Jacobian is a forward difference flown in parallel.

    Args:
        model (LightCurveModel): Fixed part of the model.
        heights_m (np.ndarray): Heights of the observed points [m] (the range of the fit).
        magnitudes (np.ndarray): Observed absolute magnitudes.
        release_heights_m (np.ndarray): Heights where the main body releases dust [m], descending.
        mass_guess_kg (float): Starting entry mass [kg].
        fraction_guess (float | np.ndarray): Starting fraction of each release.
        fit_heights (bool | np.ndarray): Fit the heights of all releases (True) or of those where a boolean mask
            is True.
        sparsity (float): Weight of a penalty sqrt(sparsity) * fraction per release, in magnitudes; it favours
            few releases. 0 for none.
        max_iterations (int): Most iterations of the least-squares solver.
        workers (int | None): Processes for the Jacobian (default: CPU count - 1).

    Returns:
        ReleaseFit: The fitted mass and releases, and the residuals.
    """
    heights_m = np.asarray(heights_m, dtype=float)
    magnitudes = np.asarray(magnitudes, dtype=float)
    start_heights = np.asarray(release_heights_m, dtype=float)
    if np.any(np.diff(start_heights) >= 0.0):
        raise ValueError("release heights must descend")
    n = len(start_heights)
    fractions0 = np.broadcast_to(np.asarray(fraction_guess, dtype=float), (n,))
    log_mass = math.log10(mass_guess_kg)
    x0 = [np.array([log_mass]), np.minimum(fractions0, MAX_FRACTION)]
    lower = [np.array([log_mass - 2.0]), np.zeros(n)]
    upper = [np.array([log_mass + 2.0]), np.full(n, MAX_FRACTION)]
    step = [np.array([1e-4]), np.full(n, 1e-4)]
    free = np.broadcast_to(np.asarray(fit_heights, dtype=bool), (n,))
    if free.any():
        midpoints = (start_heights[:-1] + start_heights[1:]) / 2.0 / 1e3
        top = min(start_heights[0] / 1e3 + 1.0, (model.observation.start_height_m - 1.0) / 1e3)
        x0.append(start_heights[free] / 1e3)
        upper.append(np.concatenate([[top], midpoints])[free])
        lower.append(np.concatenate([midpoints, [start_heights[-1] / 1e3 - 1.0]])[free])
        step.append(np.full(int(free.sum()), 1e-3))  # 1 m
    x0, lower, upper, step = (np.concatenate(v) for v in (x0, lower, upper, step))
    penalty = math.sqrt(sparsity)
    n_points = len(heights_m)

    def unpack(x: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        release_heights = start_heights.copy()
        release_heights[free] = x[1 + n:] * 1e3
        return 10.0 ** x[0], release_heights, x[1:1 + n]

    workers = workers or max(1, (os.cpu_count() or 2) - 1)
    flights = [0]
    with ProcessPoolExecutor(workers, initializer=_init_worker, initargs=(model, heights_m)) as pool:
        last: dict[bytes, np.ndarray] = {}

        def predicted(x: np.ndarray) -> np.ndarray:
            key = x.tobytes()
            if key not in last:
                flights[0] += 1
                last.clear()
                last[key] = next(pool.map(_flight, [unpack(x)]))
            return last[key]

        def residuals(x: np.ndarray) -> np.ndarray:
            return np.concatenate([predicted(x) - magnitudes, penalty * x[1:1 + n]])

        def jacobian(x: np.ndarray) -> np.ndarray:
            base = predicted(x)
            steps = np.where(x + step <= upper, step, -step)  # step down where the upper bound is close
            shifted = [unpack(x + steps[i] * np.eye(len(x))[i]) for i in range(len(x))]
            columns = pool.map(_flight, shifted, chunksize=max(1, len(x) // (4 * workers)))
            flights[0] += len(x)
            jac = np.zeros((n_points + n, len(x)))
            for i, column in enumerate(columns):
                jac[:n_points, i] = (column - base) / steps[i]
            jac[n_points:, 1:1 + n] = penalty * np.eye(n)
            return jac

        solution = least_squares(residuals, x0, jac=jacobian, bounds=(lower, upper), method="trf", x_scale=0.1,
                                 max_nfev=max_iterations, xtol=1e-8, ftol=1e-8)  # fmt: skip
        fitted = predicted(solution.x)
    mass_kg, release_heights, fractions = unpack(solution.x)
    return ReleaseFit(
        mass_kg=float(mass_kg),
        release_heights_m=np.array(release_heights, dtype=float),
        release_fractions=np.array(fractions, dtype=float),
        heights_m=heights_m,
        observed=magnitudes,
        model=fitted,
        n_flights=flights[0],
        message=f"{solution.message} ({solution.nfev} iterations)",
    )


def noticeable_releases(fit: ReleaseFit, min_fraction: float = 0.005) -> np.ndarray:
    """Mask of the releases of a fit that take at least ``min_fraction`` of the main body."""
    return fit.release_fractions >= min_fraction


def fit_releases(
    model: LightCurveModel,
    heights_m: np.ndarray,
    magnitudes: np.ndarray,
    mass_guess_kg: float,
    grid_step_m: float = 1000.0,
    min_fraction: float = 0.005,
    max_iterations: int = 100,
    workers: int | None = None,
) -> tuple[ReleaseFit, ReleaseFit]:
    """Fit releases on a height grid over the observed range, then the heights of the noticeable ones.

    The grid runs from two steps above the highest observed point (but below the start of the trajectory) down to
    the lowest one.

    Args:
        model (LightCurveModel): Fixed part of the model.
        heights_m (np.ndarray): Heights of the observed points [m].
        magnitudes (np.ndarray): Observed absolute magnitudes.
        mass_guess_kg (float): Starting entry mass [kg].
        grid_step_m (float): Spacing of the grid [m].
        min_fraction (float): Smallest grid release kept as an event, as a fraction of the main body.
        max_iterations (int): Most iterations of each least-squares stage.
        workers (int | None): Processes for the Jacobian.

    Returns:
        tuple[ReleaseFit, ReleaseFit]: The grid fit and the event fit.
    """
    # from two steps above the highest observed point (a flare above it still lights it), within the trajectory
    start_m = model.observation.start_height_m - 1.0
    top = min(float(np.max(heights_m)) + 2.0 * grid_step_m, start_m)
    grid = np.arange(top, float(np.min(heights_m)) - 1.0, -grid_step_m)
    grid_fit = fit_light_curve(model, heights_m, magnitudes, grid, mass_guess_kg, max_iterations=max_iterations,
                               workers=workers)  # fmt: skip
    event_fit = fit_light_curve(model, heights_m, magnitudes, grid, grid_fit.mass_kg, grid_fit.release_fractions,
                                fit_heights=noticeable_releases(grid_fit, min_fraction), max_iterations=max_iterations,
                                workers=workers)  # fmt: skip
    return grid_fit, event_fit
