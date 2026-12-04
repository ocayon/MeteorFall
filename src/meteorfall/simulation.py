"""Fall simulation: integrate the fragment tree until every fragment lands or ablates.

Thesis Sec. 6.2 (``propagate_all.m``): each fragment is integrated until it
reaches the ground, drops below the minimum mass, or its dynamic pressure
reaches its strength. A breakup creates child fragments that are integrated
in turn (depth first, primary before secondary, as in the recursive thesis
code, so random numbers are drawn in the same order).
"""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field, replace
from enum import Enum
import math
import os
from typing import TYPE_CHECKING
import warnings

import numpy as np
from scipy.integrate import solve_ivp

from .atmosphere import AtmosphereTable
from .cases import FallObservation, MeteoroidProperties, TrajectoryUncertainty
from .dynamics import FragmentDynamics, IntegrationSettings, sphere_shape_density_coefficient
from .fragmentation import BreakupConditions, Fragment, apply_event, split_in_two
from .geodesy import ecef_to_lla, geodetic_height
from .integrator import STEP_TOO_SMALL, CompiledFragmentModel, Track
from .randomness import NumpyRandomSource, RandomSource
from .wind import WindError, WindProfile, perturbed_wind

if TYPE_CHECKING:
    from .terrain import TerrainGrid


class Outcome(str, Enum):
    """How the integration of a fragment ended."""

    GROUND = "ground"
    BREAKUP = "breakup"
    ABLATED = "ablated"
    TIMEOUT = "timeout"


_EVENT_OUTCOMES = (Outcome.GROUND, Outcome.ABLATED, Outcome.BREAKUP, Outcome.BREAKUP)


@dataclass(frozen=True)
class FragmentRecord:
    """Start and end of one fragment integration.

    Attributes:
        fragment_id (str): Lineage id of the fragment.
        start_time_s (float): Start time [s].
        start_state (np.ndarray): State at the start, ECEF.
        end_time_s (float): End time [s].
        end_state (np.ndarray): State at the end, ECEF.
        outcome (Outcome): Why the integration ended.
        n_steps (int): Number of accepted solver steps.
        drag_factor (float): Factor on K the fragment flew with (its shape).
        luminous_end_time_s (float): When the fragment's speed dropped below the
            luminous speed [s], during its own flight or, for a fragment born
            slower, its ancestor's; NaN if it was still faster at its end.
        luminous_end_state (np.ndarray | None): State then, ECEF.
        track (Track | None): Dense output of the fragment's own flight while it
            was faster than the luminous speed (``IntegrationSettings.record_tracks``).
        erosion_coefficient (float): eta the fragment flew with [s^2/m^2] (0: it only ablated).
        ablation_coefficient (float | None): Its own sigma [s^2/m^2]; None for the meteoroid's (an eroding
            fragment simulated by :func:`simulate_fall` always has its sigma here).
    """

    fragment_id: str
    start_time_s: float
    start_state: np.ndarray
    end_time_s: float
    end_state: np.ndarray
    outcome: Outcome
    n_steps: int
    drag_factor: float = 1.0
    luminous_end_time_s: float = math.nan
    luminous_end_state: np.ndarray | None = None
    track: Track | None = None
    erosion_coefficient: float = 0.0
    ablation_coefficient: float | None = None

    def eroded_share(self) -> float:
        """Share of the fragment's mass loss that eroded into grains: eta / (sigma + eta)."""
        if self.erosion_coefficient == 0.0:
            return 0.0
        if self.ablation_coefficient is None:
            raise ValueError(f"eroding fragment {self.fragment_id} has no ablation coefficient")
        return self.erosion_coefficient / (self.ablation_coefficient + self.erosion_coefficient)

    @property
    def luminous_until_s(self) -> float:
        """End of the fragment's own luminous flight [s]: its luminous-speed crossing or its end;
        its start time when it was born slower."""
        if math.isnan(self.luminous_end_time_s):
            return self.end_time_s
        return max(self.start_time_s, min(self.luminous_end_time_s, self.end_time_s))


@dataclass(frozen=True)
class MassBudget:
    """Where the initial mass of a fall ended up [kg].

    Attributes:
        initial (float): Mass of the initial body.
        ground (float): Fragments that reached the ground.
        vapour (float): Lost by ablation during flight.
        dust (float): Released as dust at breakups.
        below_threshold (float): Fragments dropped below the minimum mass.
        airborne (float): Fragments still in flight at the end of the window.
        eroded (float): Eroded into grains by eroding fragments during flight.
    """

    initial: float
    ground: float
    vapour: float
    dust: float
    below_threshold: float
    airborne: float
    eroded: float = 0.0

    @property
    def residual(self) -> float:
        """Initial mass minus all sinks; zero up to round-off."""
        return self.initial - (self.ground + self.vapour + self.dust + self.below_threshold + self.airborne
                               + self.eroded)  # fmt: skip


@dataclass
class FallResult:
    """All fragment integrations of one simulated fall.

    Attributes:
        records (list[FragmentRecord]): One record per fragment, in integration order.
        n_random_draws (int): Random numbers consumed by the fragmentation model.
        inputs (dict): Inputs drawn for this run by a :class:`FallUncertainty`.
    """

    records: list[FragmentRecord] = field(default_factory=list)
    n_random_draws: int = 0
    inputs: dict = field(default_factory=dict)

    @property
    def n_breakups(self) -> int:
        """Number of fragmentation events."""
        return sum(r.outcome is Outcome.BREAKUP for r in self.records)

    @property
    def ground_records(self) -> list[FragmentRecord]:
        """Records of the fragments that reached the ground."""
        return [r for r in self.records if r.outcome is Outcome.GROUND]

    @property
    def impact_points(self) -> np.ndarray:
        """Latitude and longitude [deg] of the fragments on the ground, shape (n, 2)."""
        points = [ecef_to_lla(*r.end_state[:3])[:2] for r in self.ground_records]
        return np.array(points).reshape(-1, 2)

    @property
    def impact_masses(self) -> np.ndarray:
        """Mass [kg] of the fragments on the ground."""
        return np.array([r.end_state[6] for r in self.ground_records])

    @property
    def impact_speeds(self) -> np.ndarray:
        """Ground-relative speed [m/s] of the fragments at impact."""
        return np.array([np.linalg.norm(r.end_state[3:6]) for r in self.ground_records])

    @property
    def impact_times(self) -> np.ndarray:
        """Time of impact [s] after the first trajectory point."""
        return np.array([r.end_time_s for r in self.ground_records])

    def mass_budget(self) -> MassBudget:
        """Split the initial mass into ground, vapour, dust, eroded grains and lost fragments."""
        # Children start where and when their parent broke up: sum their masses by birth time
        born_mass: dict[float, float] = {}
        for record in self.records[1:]:
            born_mass[record.start_time_s] = born_mass.get(record.start_time_s, 0.0) + record.start_state[6]
        end_mass = {outcome: 0.0 for outcome in Outcome}
        vapour = dust = eroded = 0.0
        for record in self.records:
            lost = record.start_state[6] - record.end_state[6]
            share = record.eroded_share()
            vapour += (1.0 - share) * lost
            eroded += share * lost
            end_mass[record.outcome] += record.end_state[6]
            if record.outcome is Outcome.BREAKUP:
                dust += record.end_state[6] - born_mass.get(record.end_time_s, 0.0)
        return MassBudget(
            initial=float(self.records[0].start_state[6]),
            ground=end_mass[Outcome.GROUND],
            vapour=vapour,
            dust=dust,
            below_threshold=end_mass[Outcome.ABLATED],
            airborne=end_mass[Outcome.TIMEOUT],
            eroded=eroded,
        )


def integrate_fragment(fragment: Fragment, dynamics: FragmentDynamics) -> FragmentRecord:
    """Integrate one fragment until its first terminal event.

    Args:
        fragment (Fragment): Fragment at the start of its flight.
        dynamics (FragmentDynamics): Equations of motion and events.

    Returns:
        FragmentRecord: Start and end of the integration and its outcome.
    """
    settings = dynamics.settings
    dynamics = dynamics.with_drag_factor(fragment.drag_factor)
    dynamics = dynamics.with_mass_loss_coefficient(
        fragment.mass_loss_coefficient(dynamics.properties.ablation_coefficient)
    )
    if (dynamics.dynamic_pressure(fragment.state) >= fragment.strength_pa
            or geodetic_height(*fragment.state[:3]) <= fragment.trigger_height_m):
        # born past its strength or below its trigger height: breaks at once (#11), as the compiled solver
        state = np.array(fragment.state, dtype=float)
        return FragmentRecord(fragment.fragment_id, fragment.time_s, state, fragment.time_s, state, Outcome.BREAKUP, 0,
                              fragment.drag_factor, **_erosion(fragment))  # fmt: skip
    terminal = dynamics.events(fragment.strength_pa, fragment.trigger_height_m)
    solution = solve_ivp(
        dynamics.rhs,
        (fragment.time_s, fragment.time_s + settings.max_flight_time_s),
        fragment.state,
        method="RK45",
        rtol=settings.relative_tolerance,
        atol=settings.absolute_tolerance,
        events=[*terminal, dynamics.luminous_event()],
        dense_output=settings.record_tracks,
    )
    if solution.status < 0:
        raise RuntimeError(f"integration of fragment {fragment.fragment_id} failed: {solution.message}")

    outcome = Outcome.TIMEOUT
    end_time, end_state = solution.t[-1], solution.y[:, -1]
    if solution.status == 1:
        triggered = [i for i, times in enumerate(solution.t_events[: len(terminal)]) if len(times) > 0]
        outcome = _EVENT_OUTCOMES[triggered[0]]
        end_time = solution.t_events[triggered[0]][0]
        end_state = solution.y_events[triggered[0]][0]
    crossings, crossing_states = solution.t_events[-1], solution.y_events[-1]
    luminous_end_time = float(crossings[0]) if len(crossings) else math.nan
    track = None
    if settings.record_tracks and np.linalg.norm(fragment.state[3:6]) > settings.luminous_speed_m_s:
        steps = [s for s in solution.sol.interpolants if not s.t_old >= luminous_end_time]  # all if NaN
        track = Track(
            step_start_s=np.array([s.t_old for s in steps]),
            step_length_s=np.array([s.h for s in steps]),
            step_state=np.array([s.y_old for s in steps]),
            coefficients=np.array([s.Q for s in steps]),
        )
    return FragmentRecord(
        fragment_id=fragment.fragment_id,
        start_time_s=fragment.time_s,
        start_state=np.array(fragment.state, dtype=float),
        end_time_s=float(end_time),
        end_state=np.array(end_state, dtype=float),
        outcome=outcome,
        n_steps=len(solution.t) - 1,
        drag_factor=fragment.drag_factor,
        luminous_end_time_s=luminous_end_time,
        luminous_end_state=np.array(crossing_states[0], dtype=float) if len(crossings) else None,
        track=track,
        **_erosion(fragment),
    )


def _erosion(fragment: Fragment) -> dict:
    """The erosion and ablation coefficients of a fragment, for its record."""
    return {"erosion_coefficient": fragment.erosion_coefficient, "ablation_coefficient": fragment.ablation_coefficient}


_COMPILED_OUTCOMES = (Outcome.GROUND, Outcome.ABLATED, Outcome.BREAKUP, Outcome.TIMEOUT)


def integrate_fragment_compiled(
    fragment: Fragment, model: CompiledFragmentModel, record_track: bool = False
) -> FragmentRecord:
    """Integrate one fragment with the compiled integrator (same algorithm as
    :func:`integrate_fragment`).

    Args:
        fragment (Fragment): Fragment at the start of its flight.
        model (CompiledFragmentModel): Packed model of the fall.
        record_track (bool): Keep the dense output while the fragment is luminous.

    Returns:
        FragmentRecord: Start and end of the integration and its outcome.
    """
    run = model.integrate(
        fragment.time_s,
        fragment.state,
        fragment.strength_pa,
        fragment.drag_factor,
        fragment.trigger_height_m,
        record_track,
        fragment.mass_loss_coefficient(model.ablation_coefficient),
    )
    if run.outcome == STEP_TOO_SMALL:
        raise RuntimeError(f"integration of fragment {fragment.fragment_id} failed: step size too small")
    return FragmentRecord(
        fragment_id=fragment.fragment_id,
        start_time_s=fragment.time_s,
        start_state=np.array(fragment.state, dtype=float),
        end_time_s=run.end_time_s,
        end_state=np.array(run.end_state, dtype=float),
        outcome=_COMPILED_OUTCOMES[run.outcome],
        n_steps=run.n_steps,
        drag_factor=fragment.drag_factor,
        luminous_end_time_s=run.luminous_end_time_s,
        luminous_end_state=run.luminous_end_state,
        track=run.track,
        **_erosion(fragment),
    )


def _below_threshold_record(fragment: Fragment) -> FragmentRecord:
    """Record of a fragment born below the minimum mass: not integrated."""
    state = np.array(fragment.state, dtype=float)
    return FragmentRecord(
        fragment.fragment_id, fragment.time_s, state, fragment.time_s, state, Outcome.ABLATED, 0, fragment.drag_factor,
        **_erosion(fragment),
    )


def simulate_fall(
    observation: FallObservation,
    properties: MeteoroidProperties,
    atmosphere: AtmosphereTable,
    wind: WindProfile,
    random: RandomSource,
    settings: IntegrationSettings = IntegrationSettings(),
    drag_factor_range: tuple[float, float] | None = None,
    terrain: "TerrainGrid | None" = None,
) -> FallResult:
    """Simulate one fall, from the first observed point to the ground.

    Args:
        observation (FallObservation): Observed trajectory and epoch.
        properties (MeteoroidProperties): Meteoroid properties.
        atmosphere (AtmosphereTable): Air density and temperature.
        wind (WindProfile): Wind profile.
        random (RandomSource): Source of random numbers for the fragmentation.
        settings (IntegrationSettings): Numerical settings.
        drag_factor_range (tuple[float, float] | None): Range of a factor on K
            drawn for each fragment born at a breakup (its shape), from
            ``random`` after the breakup's own draws. None: every fragment
            uses the calibrated K and no extra numbers are drawn.
        terrain (TerrainGrid | None): Ground heights under the fall; None for a
            flat ground at ``observation.ground_height_m``.

    Returns:
        FallResult: All fragment integrations.
    """
    if settings.solver == "numba":
        model = CompiledFragmentModel.build(
            properties,
            atmosphere,
            wind,
            observation.ground_height_m,
            settings.relative_tolerance,
            settings.absolute_tolerance,
            settings.max_flight_time_s,
            settings.min_fragment_mass_kg,
            terrain,
            settings.luminous_speed_m_s,
        )

        def integrate(fragment: Fragment) -> FragmentRecord:
            return integrate_fragment_compiled(fragment, model, settings.record_tracks)

    else:
        dynamics = FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m, settings, terrain)

        def integrate(fragment: Fragment) -> FragmentRecord:
            return integrate_fragment(fragment, dynamics)

    result = FallResult()
    events = properties.events
    initial_strength = events[0].dynamic_pressure_pa if events else properties.strength_pa
    initial_trigger = events[0].trigger_height_m if events else -math.inf
    pending = [
        Fragment("1", 0.0, observation.initial_state(properties.mass_kg), initial_strength, 1.0, initial_trigger)
    ]
    next_event = {"1": 0} if events else {}  # fragment id of the main body -> index of its next event
    dark_parent: dict[str, FragmentRecord] = {}  # fragment id -> its parent, if the parent had stopped glowing
    while pending:
        fragment = pending.pop()
        if fragment.erosion_coefficient > 0.0 and fragment.ablation_coefficient is None:
            fragment = replace(fragment, ablation_coefficient=properties.ablation_coefficient)  # for its record
        if fragment.state[6] < settings.min_fragment_mass_kg:
            record = _below_threshold_record(fragment)
        else:
            record = integrate(fragment)
        parent_record = dark_parent.pop(fragment.fragment_id, None)
        if parent_record is not None and math.isnan(record.luminous_end_time_s):
            # born slower than the luminous speed: the lineage stopped glowing where the ancestor did
            record = replace(record, luminous_end_time_s=parent_record.luminous_end_time_s,
                             luminous_end_state=parent_record.luminous_end_state)  # fmt: skip
        result.records.append(record)
        if record.outcome is Outcome.TIMEOUT:
            warnings.warn(
                f"fragment {record.fragment_id} still airborne after {settings.max_flight_time_s:.0f} s "
                f"at {geodetic_height(*record.end_state[:3]):.0f} m; increase max_flight_time_s",
                RuntimeWarning,
                stacklevel=2,
            )
        if record.outcome is Outcome.BREAKUP:
            height = geodetic_height(*record.end_state[:3])
            conditions = BreakupConditions(
                atmosphere.density(height), atmosphere.temperature_at(height), wind.velocity_at(height)
            )
            parent = Fragment(fragment.fragment_id, record.end_time_s, record.end_state, fragment.strength_pa,
                              erosion_coefficient=fragment.erosion_coefficient,
                              ablation_coefficient=fragment.ablation_coefficient)  # fmt: skip
            event_index = next_event.pop(fragment.fragment_id, None)
            if event_index is None:
                children = split_in_two(
                    parent, conditions, properties.bulk_density_kg_m3, properties.strength_scaling_exponent, random
                )
            else:
                following = event_index + 1
                next_strength = events[following].dynamic_pressure_pa if following < len(events) else math.inf
                main, children = apply_event(
                    parent,
                    events[event_index],
                    next_strength,
                    conditions,
                    properties.bulk_density_kg_m3,
                    properties.strength_scaling_exponent,
                    random,
                )
                if main is not None:
                    if following < len(events):
                        next_event[main.fragment_id] = following
                        main = replace(main, trigger_height_m=events[following].trigger_height_m)
                    children = [main, *children]
            if drag_factor_range is not None:
                low, high = drag_factor_range
                children = [
                    child if child.fragment_id.endswith("[0]")
                    else replace(child, drag_factor=low + (high - low) * random.uniform())
                    for child in children
                ]
            if not math.isnan(record.luminous_end_time_s):
                dark_parent.update((child.fragment_id, record) for child in children)
            pending.extend(reversed(children))
    result.n_random_draws = getattr(random, "n_drawn", 0)
    return result


# Monte Carlo ----------------------------------------------------------------

_WORKER_MODEL: dict = {}


@dataclass(frozen=True)
class FallUncertainty:
    """Uncertain inputs of a Monte Carlo set, drawn for each run.

    Attributes:
        trajectory (TrajectoryUncertainty | None): Radiant and speed errors;
            each run turns the trajectory about its end point
            (:meth:`FallObservation.with_offsets`).
        winds (tuple[WindProfile, ...]): Wind scenarios (analysis times,
            ensemble members); each run uses one, drawn uniformly. Empty: the
            nominal wind.
        event_pressure_factor (tuple[float, float] | None): Range of a factor
            applied to all event pressures of a run. Events anchored only at a
            height (pressure ``inf``) are not changed by it, so it is drawn only
            when an event has a finite pressure (issue #13).
        event_height_offset_m (tuple[float, float] | None): Range of an offset
            added to the heights of all height-triggered events of a run [m].
        fragment_drag_factor (tuple[float, float] | None): Range of a factor on
            the K of the meteoroid drawn for each fragment born at a breakup
            (its shape); the main body keeps the calibrated K. Prefer
            ``fragment_drag_factor_sphere``, which gives the same shapes for
            every fall.
        fragment_drag_factor_sphere (tuple[float, float] | None): The same
            range in units of a sphere's K at the meteoroid's density
            (:func:`~meteorfall.dynamics.sphere_shape_density_coefficient`,
            issue #43): 1.0 is a sphere whatever the K of the main body. It is
            turned into a factor on K by :meth:`fragment_drag_range`. Give at
            most one of the two.
        mass_factor (tuple[float, float] | None): Range of a factor on the
            entry mass, drawn log-uniformly: an unknown mass (e.g. a photometric
            mass uncertain by the luminous efficiency).
        strength_factor (tuple[float, float] | None): Range of a factor on the
            strength of the main body, drawn log-uniformly (the thesis cascade;
            with events, ``event_pressure_factor`` plays this role).
        wind_error (WindError | None): Error of the wind, drawn once per run
            and applied to the whole profile of the run's wind scenario, in the
            east and north axes of the end of the luminous trajectory (issue #4).
            None: the wind is taken as it is.
    """

    trajectory: TrajectoryUncertainty | None = None
    winds: tuple[WindProfile, ...] = ()
    event_pressure_factor: tuple[float, float] | None = None
    event_height_offset_m: tuple[float, float] | None = None
    fragment_drag_factor: tuple[float, float] | None = None
    mass_factor: tuple[float, float] | None = None
    strength_factor: tuple[float, float] | None = None
    wind_error: WindError | None = None
    fragment_drag_factor_sphere: tuple[float, float] | None = None

    def __post_init__(self) -> None:
        if self.fragment_drag_factor is not None and self.fragment_drag_factor_sphere is not None:
            raise ValueError("give fragment_drag_factor or fragment_drag_factor_sphere, not both")

    def fragment_drag_range(self, properties: MeteoroidProperties) -> tuple[float, float] | None:
        """Range of the factor on the K of ``properties`` drawn for each fragment (None: no draw).

        A range in sphere units is scaled by K_sphere(rho) / K, with rho the bulk density of ``properties``.
        """
        if self.fragment_drag_factor_sphere is None:
            return self.fragment_drag_factor
        to_k = sphere_shape_density_coefficient(properties.bulk_density_kg_m3) / properties.shape_density_coefficient
        low, high = self.fragment_drag_factor_sphere
        return low * to_k, high * to_k

    def draw(
        self,
        observation: FallObservation,
        properties: MeteoroidProperties,
        wind: WindProfile,
        rng: np.random.Generator,
    ) -> tuple[FallObservation, MeteoroidProperties, WindProfile, dict]:
        """Draw the inputs of one run.

        Returns:
            tuple: Observation, properties and wind of the run, and the drawn
            values by name.
        """
        inputs: dict = {}
        site = (observation.end_lat_deg, observation.end_lon_deg)
        if self.trajectory is not None:
            sigma = (self.trajectory.slope_deg, self.trajectory.azimuth_deg, self.trajectory.speed_m_s)
            slope, azimuth, speed = rng.standard_normal(3) * sigma
            observation = observation.with_offsets(slope, azimuth, speed)
            inputs.update(slope_offset_deg=slope, azimuth_offset_deg=azimuth, speed_offset_m_s=speed)
        if self.winds:
            index = int(rng.integers(len(self.winds)))
            wind = self.winds[index]
            inputs["wind_index"] = index
        if self.event_pressure_factor is not None and any(math.isfinite(e.dynamic_pressure_pa) for e in properties.events):
            factor = float(rng.uniform(*self.event_pressure_factor))
            events = tuple(replace(e, dynamic_pressure_pa=e.dynamic_pressure_pa * factor) for e in properties.events)
            properties = replace(properties, events=events)
            inputs["event_pressure_factor"] = factor
        if self.event_height_offset_m is not None and any(e.height_m is not None for e in properties.events):
            offset = float(rng.uniform(*self.event_height_offset_m))
            events = tuple(
                e if e.height_m is None else replace(e, height_m=e.height_m + offset) for e in properties.events
            )
            properties = replace(properties, events=events)
            inputs["event_height_offset_m"] = offset
        # drawn last, so that falls without them keep the same draws as before
        if self.mass_factor is not None:
            factor = _log_uniform(rng, self.mass_factor)
            properties = replace(properties, mass_kg=properties.mass_kg * factor)
            inputs["mass_factor"] = factor
        if self.strength_factor is not None:
            factor = _log_uniform(rng, self.strength_factor)
            properties = replace(properties, strength_pa=properties.strength_pa * factor)
            inputs["strength_factor"] = factor
        if self.wind_error is not None:  # last of all: the other inputs keep their draws with or without it
            values = self.wind_error.draw(rng)
            wind = perturbed_wind(wind, values, *site)
            inputs.update(values)
        return observation, properties, wind, inputs


def _log_uniform(rng: np.random.Generator, bounds: tuple[float, float]) -> float:
    """A value drawn uniformly in log between two positive bounds."""
    low, high = bounds
    return float(math.exp(rng.uniform(math.log(low), math.log(high))))


def _init_worker(observation, properties, atmosphere, wind, settings, uncertainty, terrain) -> None:
    _WORKER_MODEL.update(
        observation=observation,
        properties=properties,
        atmosphere=atmosphere,
        wind=wind,
        settings=settings,
        uncertainty=uncertainty,
        terrain=terrain,
    )


def _run_one(seed: np.random.SeedSequence) -> FallResult:
    model = _WORKER_MODEL
    observation, properties, wind = model["observation"], model["properties"], model["wind"]
    uncertainty: FallUncertainty | None = model["uncertainty"]
    inputs: dict = {}
    drag_factor_range = None
    if uncertainty is not None:
        rng = np.random.default_rng(seed.spawn(1)[0])
        observation, properties, wind, inputs = uncertainty.draw(observation, properties, wind, rng)
        drag_factor_range = uncertainty.fragment_drag_range(properties)
    result = simulate_fall(
        observation,
        properties,
        model["atmosphere"],
        wind,
        NumpyRandomSource(seed),
        model["settings"],
        drag_factor_range,
        model["terrain"],
    )
    result.inputs = inputs
    return result


def run_monte_carlo(
    observation: FallObservation,
    properties: MeteoroidProperties,
    atmosphere: AtmosphereTable,
    wind: WindProfile,
    n_runs: int,
    seed: int = 0,
    settings: IntegrationSettings = IntegrationSettings(),
    n_workers: int | None = None,
    uncertainty: FallUncertainty | None = None,
    terrain: "TerrainGrid | None" = None,
) -> list[FallResult]:
    """Run independent falls with different random draws, in parallel.

    Args:
        observation (FallObservation): Observed trajectory and epoch.
        properties (MeteoroidProperties): Meteoroid properties.
        atmosphere (AtmosphereTable): Air density and temperature.
        wind (WindProfile): Wind profile.
        n_runs (int): Number of falls.
        seed (int): Root seed; run i uses the i-th spawned child seed.
        settings (IntegrationSettings): Numerical settings.
        n_workers (int | None): Worker processes (default: CPU count - 1).
        uncertainty (FallUncertainty | None): Inputs to draw for each run
            (trajectory, wind scenario and error, event pressures, fragment shapes).
            None: every run uses the nominal inputs.
        terrain (TerrainGrid | None): Ground heights under the fall; None for a
            flat ground at ``observation.ground_height_m``.

    Returns:
        list[FallResult]: One result per run, in seed order.
    """
    seeds = np.random.SeedSequence(seed).spawn(n_runs)
    n_workers = n_workers or max(1, (os.cpu_count() or 2) - 1)
    init_args = (observation, properties, atmosphere, wind, settings, uncertainty, terrain)
    if n_workers == 1:
        _init_worker(*init_args)
        return [_run_one(s) for s in seeds]
    with ProcessPoolExecutor(n_workers, initializer=_init_worker, initargs=init_args) as pool:
        return list(pool.map(_run_one, seeds))
