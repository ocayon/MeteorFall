"""Light curve of a simulated fall: the brightness of every fragment and of the dust of every breakup.

A body radiates a fraction tau of the kinetic energy it loses (Borovička et al. 2020, Eq. 2; Ceplecha &
ReVelle 2005, Eq. 20):

    I = -tau * (v^2 / 2 * dm/dt + m v dv/dt)

Two luminous efficiencies are available:

* ``"borovicka2020"`` (default): Borovička et al. (2020, AJ 160, 42, Eqs. 3-4), the efficiency of the
  fragmentation models of meteorite-dropping fireballs (Košice, Žďár nad Sázavou, Winchcombe): the speed
  dependence of Pecina & Ceplecha (1983) and a mass term raised so that tau is about 5 % for bodies over 1 kg
  and 2.5 % for small fragments and dust at 15 km/s; absolute magnitude M = -2.5 log10(I / 1500 W).
* ``"ceplecha_revelle2005"``: the intrinsic efficiency of Ceplecha & ReVelle (2005, Eqs. 31-32), also a
  function of the air density relative to the density at the height of maximum light; it is about five
  times lower. M = -2.5 (log10 I[erg/s] - 10.185), i.e. a zero magnitude of 1531 W.

The dust released at a breakup ablates at once in the model's dynamics. An eroding fragment (issue #2) sheds
grains all along its flight: the eroded share eta / (sigma + eta) of its mass loss (:mod:`.fragmentation`), which
is not counted in the fragment's own light. Both are grains, and their light is modelled in one of two ways:

* ``grains="flare"`` (default): the kinetic energy of the grains is radiated with the efficiency of a grain of
  ``dust_grain_mass_kg`` over a short flare, decaying exponentially with ``dust_flare_s``.
* ``grains="flight"``: the grains fly and slow down as single bodies, as MetSim's do (:mod:`.grains`); they
  glow for seconds when shed high up.

A body is luminous while it is faster than the luminous speed of the integration
(``IntegrationSettings.luminous_speed_m_s``, 3 km/s).

The curve reads the luminous part of each fragment's flight from the track recorded during the simulation
(``IntegrationSettings(record_tracks=True)``), so nothing is integrated again.
"""

from dataclasses import dataclass
import re

import numpy as np

from .atmosphere import AtmosphereTable
from .dynamics import FragmentDynamics
from .geodesy import geodetic_height
from .grains import GrainDistribution, grain_light
from .integrator import CompiledFragmentModel, geodetic_heights
from .simulation import FallResult, Outcome

ZERO_MAGNITUDE_W = {"borovicka2020": 1500.0, "ceplecha_revelle2005": 10.0**10.185 * 1e-7}
"""Power of a zero-magnitude meteor 100 km away, whole spectral range (Ceplecha et al. 1998) [W], per efficiency model."""

LUMINOUS_EFFICIENCIES = tuple(ZERO_MAGNITUDE_W)


def luminous_efficiency(speed_m_s, mass_kg, density_ratio=1.0, model: str = "borovicka2020"):
    """Luminous efficiency tau (a fraction) of a body.

    Args:
        speed_m_s: Speed [m/s] (scalar or array).
        mass_kg: Mass of the radiating body [kg].
        density_ratio: Air density over the density at the height of maximum light (ceplecha_revelle2005 only).
        model (str): "borovicka2020" or "ceplecha_revelle2005".

    Returns:
        Luminous efficiency, as a fraction of the loss of kinetic energy.
    """
    if model == "ceplecha_revelle2005":
        return intrinsic_luminous_efficiency(speed_m_s, mass_kg, density_ratio)
    if model != "borovicka2020":
        raise ValueError(f"unknown luminous efficiency {model!r}; use one of {LUMINOUS_EFFICIENCIES}")
    v = np.asarray(speed_m_s, dtype=float) / 1000.0
    ln_v = np.log(np.maximum(v, 1e-3))
    mass_term = 0.347 * np.tanh(0.38 * np.log(np.maximum(np.asarray(mass_kg, dtype=float), 1e-12)))
    slow = 0.567 - 10.307 * ln_v + 9.781 * ln_v**2 - 3.0414 * ln_v**3 + 0.3213 * ln_v**4
    fast = -1.4286 + ln_v
    return np.exp(np.where(v < 25.372, slow, fast) + mass_term) / 100.0


def intrinsic_luminous_efficiency(speed_m_s, mass_kg, density_ratio=1.0):
    """Intrinsic luminous efficiency tau (fraction, not percent) of Ceplecha & ReVelle (2005), Eqs. 31-32.

    Args:
        speed_m_s: Speed [m/s] (scalar or array).
        mass_kg: Mass of the radiating body [kg].
        density_ratio: Air density over the air density at the height of maximum light.

    Returns:
        Luminous efficiency, as a fraction of the loss of kinetic energy.
    """
    v = np.asarray(speed_m_s, dtype=float) / 1000.0
    ln_v = np.log(np.maximum(v, 1e-3))
    ln_m = np.log(np.maximum(np.asarray(mass_kg, dtype=float), 1e-12))
    ln_r = np.log(np.maximum(np.asarray(density_ratio, dtype=float), 1e-12))
    common = 0.40 * np.tanh(0.38 * ln_m) - 0.64 * ln_r - 0.24 * ln_r**2 - 0.029 * ln_r**3 - 0.0016 * ln_r**4
    slow = -1.230 - 10.307 * ln_v + 9.781 * ln_v**2 - 3.0414 * ln_v**3 + 0.3213 * ln_v**4
    fast = -3.226 + ln_v
    ln_tau_percent = np.where(v < 25.372, slow, fast) + common
    return np.exp(ln_tau_percent) / 100.0


def absolute_magnitude(power_w, model: str = "borovicka2020"):
    """Absolute magnitude of a luminous power [W] (100 km, zenith); +inf for no light."""
    power = np.asarray(power_w, dtype=float)
    with np.errstate(divide="ignore"):
        return np.where(power > 0.0, -2.5 * np.log10(np.maximum(power, 1e-300) / ZERO_MAGNITUDE_W[model]), np.inf)


@dataclass(frozen=True)
class LightCurve:
    """Model light curve of one simulated fall.

    Attributes:
        time_s (np.ndarray): Time from the start of the simulation [s].
        height_m (np.ndarray): Height of the main body while it exists, then the mass-weighted height of the
            luminous fragments [m].
        bodies_w (np.ndarray): Power radiated by the bodies (main body and fragments) [W].
        dust_w (np.ndarray): Power radiated by grains: the dust of the breakups and the grains shed by eroding
            fragments [W].
        efficiency (str): Luminous efficiency model used.
    """

    time_s: np.ndarray
    height_m: np.ndarray
    bodies_w: np.ndarray
    dust_w: np.ndarray
    efficiency: str = "borovicka2020"

    @property
    def total_w(self) -> np.ndarray:
        """Total radiated power [W]."""
        return self.bodies_w + self.dust_w

    @property
    def magnitude(self) -> np.ndarray:
        """Absolute magnitude of the total power."""
        return absolute_magnitude(self.total_w, self.efficiency)

    @property
    def peak(self) -> tuple[float, float]:
        """Height [m] and absolute magnitude of the maximum light."""
        k = int(np.argmax(self.total_w))
        return float(self.height_m[k]), float(self.magnitude[k])


def model_light_curve(
    result: FallResult,
    dynamics: FragmentDynamics,
    atmosphere: AtmosphereTable,
    time_step_s: float = 0.01,
    dust_flare_s: float = 0.05,
    dust_grain_mass_kg: float = 1e-3,
    efficiency: str = "borovicka2020",
    exposure_s: float = 0.0,
    grains: str = "flare",
    grain_distribution: GrainDistribution = GrainDistribution(),
) -> LightCurve:
    """Light curve of a simulated fall.

    The loss of kinetic energy of every record is sampled on its recorded track (the dense output of the
    integration while it was luminous) and turned into light with the luminous efficiency, and the dust of each
    breakup adds a flare. The density ratio of Ceplecha & ReVelle's efficiency needs the height of maximum light,
    so the curve is computed twice: first without the density term, then with the density at the first curve's
    maximum.

    Args:
        result (FallResult): Simulated fall (one run), with ``IntegrationSettings(record_tracks=True)``.
        dynamics (FragmentDynamics): Equations of motion used for the fall (for the rates and the luminous speed).
        atmosphere (AtmosphereTable): Air density.
        time_step_s (float): Time step of the curve [s].
        dust_flare_s (float): Decay time of a dust flare [s] (assumption; ``grains="flare"``).
        dust_grain_mass_kg (float): Mass of a dust grain, for its luminous efficiency [kg] (assumption;
            ``grains="flare"``).
        efficiency (str): Luminous efficiency model, see :func:`luminous_efficiency`.
        exposure_s (float): If positive, each sample is the mean power over the preceding exposure, as a camera
            frame records it [s]: the dust flares exactly, the bodies as the mean of the samples in the window
            (``round(exposure_s / time_step_s)`` of them). The curve is then continuous in the time of a breakup.
        grains (str): Light of the grains of dust and erosion: ``"flare"`` or ``"flight"`` (see the module).
        grain_distribution (GrainDistribution): Grain masses and density (``grains="flight"``).

    Returns:
        LightCurve: The curve on a uniform time grid.

    Raises:
        ValueError: The fall was simulated without tracks.
    """
    if grains not in ("flare", "flight"):
        raise ValueError(f"unknown grain light {grains!r}; use 'flare' or 'flight'")
    luminous_speed_m_s = dynamics.settings.luminous_speed_m_s
    model = CompiledFragmentModel.from_dynamics(dynamics)
    luminous = [r for r in result.records if r.luminous_until_s > r.start_time_s
                and np.linalg.norm(r.start_state[3:6]) > luminous_speed_m_s]  # fmt: skip
    if any(r.track is None for r in luminous):
        raise ValueError("the light curve needs the tracks: simulate with IntegrationSettings(record_tracks=True)")
    end = max(r.luminous_until_s for r in luminous) + 5.0 * dust_flare_s
    times = np.arange(0.0, end + time_step_s, time_step_s)
    samples = []  # (indices in the time grid, speed, mass, kinetic energy rate, height) per record
    releases = []  # grains: (time, mass, speed, height, sine of the path below the horizontal, sigma)
    leading = np.full(times.shape, np.nan)
    weighted_height, total_mass = np.zeros_like(times), np.zeros_like(times)
    for record in luminous:
        inside = (times >= record.start_time_s) & (times <= record.luminous_until_s)
        if not inside.any():
            continue
        states = record.track.states(times[inside])
        rates = model.rates(states, record.drag_factor, _mass_loss_coefficient(record))
        velocity, mass = states[3:6], states[6]
        speed = np.linalg.norm(velocity, axis=0)
        drag = model.drag_accelerations(states, record.drag_factor)  # gravity's work is not light (#10)
        eroded = record.eroded_share()  # the eroded grains radiate on their own, below
        energy_rate = 0.5 * speed**2 * (1.0 - eroded) * rates[6] + mass * np.einsum("ij,ij->j", velocity, drag)
        heights = geodetic_heights(states)
        if eroded > 0.0:
            releases.append(_eroded_grains(record, times[inside], eroded, luminous_speed_m_s))
        samples.append((np.flatnonzero(inside), speed, mass, energy_rate, heights))
        weighted_height[inside] += mass * heights
        total_mass[inside] += mass
        if re.fullmatch(r"1(\[0\])*", record.fragment_id):  # the main body and its continuations
            leading[inside] = np.where(np.isnan(leading[inside]), heights, leading[inside])
    born: dict[float, float] = {}
    for record in result.records[1:]:
        born[record.start_time_s] = born.get(record.start_time_s, 0.0) + record.start_state[6]
    for record in result.records:
        if record.outcome is Outcome.BREAKUP:
            dust = record.end_state[6] - born.get(record.end_time_s, 0.0)
            speed = float(np.linalg.norm(record.end_state[3:6]))
            if dust > 0.0 and speed > luminous_speed_m_s:
                sigma = record.ablation_coefficient
                sigma = model.ablation_coefficient if sigma is None else sigma
                slope = float(_sine_below_horizontal(record.end_state[:, None])[0])
                height = geodetic_height(*record.end_state[:3])
                releases.append(np.array([[record.end_time_s, dust, speed, height, slope, sigma]]))
    releases = np.concatenate(releases) if releases else np.zeros((0, 6))

    def window_mean(power: np.ndarray) -> np.ndarray:
        """Mean of the samples over the preceding exposure."""
        window = max(1, round(exposure_s / time_step_s))
        total = np.concatenate([[0.0], np.cumsum(power)])
        first = np.maximum(np.arange(1, len(times) + 1) - window, 0)
        return (total[1:] - total[first]) / window

    def flare_light(density_at_max: float | None) -> np.ndarray:
        """Grains radiating their kinetic energy in exponentially decaying flares."""
        dust = np.zeros_like(times)
        ratio = 1.0
        if density_at_max is not None:
            ratio = np.array([atmosphere.density(h) for h in releases[:, 3]]) / density_at_max
        tau = luminous_efficiency(releases[:, 2], dust_grain_mass_kg, ratio, efficiency) * np.ones(len(releases))
        energy = tau * 0.5 * releases[:, 1] * releases[:, 2] ** 2
        for chunk in range(0, len(releases), 256):
            t0 = releases[chunk:chunk + 256, 0, None]
            e = energy[chunk:chunk + 256, None]
            if exposure_s > 0.0:  # energy radiated in [t - exposure, t], over the exposure
                start = np.maximum(times - exposure_s - t0, 0.0)
                stop = np.maximum(times - t0, 0.0)
                dust += np.sum(e * (np.exp(-start / dust_flare_s) - np.exp(-stop / dust_flare_s)), axis=0) / exposure_s
            else:
                after = times >= t0
                dust += np.sum(np.where(after, e / dust_flare_s * np.exp(-np.maximum(times - t0, 0.0) / dust_flare_s),
                                        0.0), axis=0)  # fmt: skip
        return dust

    def curve(density_at_max: float | None) -> tuple[np.ndarray, np.ndarray]:
        bodies = np.zeros_like(times)
        for index, speed, mass, energy_rate, heights in samples:
            ratio = 1.0 if density_at_max is None else np.array([atmosphere.density(h) for h in heights]) / density_at_max
            tau = luminous_efficiency(speed, mass, ratio, efficiency)
            power = np.where(speed > luminous_speed_m_s, -tau * energy_rate, 0.0)
            bodies[index] += np.maximum(power, 0.0)
        if grains == "flare":
            dust = flare_light(density_at_max)
        else:
            dust = grain_light(releases, times, grain_distribution, dynamics.properties.shape_density_coefficient,
                               dynamics.properties.bulk_density_kg_m3, model.params, model.log_rho, efficiency,
                               density_at_max, luminous_speed_m_s)  # fmt: skip
            if exposure_s > 0.0:
                dust = window_mean(dust)
        if exposure_s > 0.0:
            bodies = window_mean(bodies)
        return bodies, dust

    bodies, dust = curve(None)
    # after the main body's last breakup, the mass-weighted height of the luminous fragments; after them, the last
    fragments = np.where(total_mass > 0.0, weighted_height / np.maximum(total_mass, 1e-300), np.nan)
    filled = np.where(np.isnan(leading), fragments, leading)
    known = ~np.isnan(filled)
    filled = np.interp(times, times[known], filled[known])
    peak_height = filled[int(np.argmax(bodies + dust))]
    if efficiency == "ceplecha_revelle2005":
        bodies, dust = curve(atmosphere.density(float(peak_height)))
    return LightCurve(times, filled, bodies, dust, efficiency)


def _eroded_grains(record, grid_times: np.ndarray, eroded_share: float, luminous_speed_m_s: float) -> np.ndarray:
    """Grains shed by an eroding fragment between consecutive times of the grid (and its own start and luminous end).

    The mass of each interval is the eroded share of the fragment's mass drop over it, so the grains add up to what
    the fragment lost and change continuously with the time of its birth; they are released in the middle of the
    interval.

    Returns:
        np.ndarray: Releases, rows of (time, mass, speed, height, sine below the horizontal, sigma).
    """
    edges = np.unique(np.concatenate([[record.start_time_s], grid_times, [record.luminous_until_s]]))
    middle = 0.5 * (edges[:-1] + edges[1:])
    shed = -eroded_share * np.diff(record.track.states(edges)[6])
    states = record.track.states(middle)
    speed = np.linalg.norm(states[3:6], axis=0)
    rows = np.column_stack([middle, shed, speed, geodetic_heights(states), _sine_below_horizontal(states),
                            np.full(middle.shape, record.ablation_coefficient)])  # fmt: skip
    return rows[(speed > luminous_speed_m_s) & (shed > 0.0)]


def _mass_loss_coefficient(record) -> float | None:
    """sigma + eta a record flew with [s^2/m^2]; None for the meteoroid's sigma."""
    if record.ablation_coefficient is None:
        return None
    return record.ablation_coefficient + record.erosion_coefficient


def _sine_below_horizontal(states: np.ndarray) -> np.ndarray:
    """Sine of the angle of the velocity below the local horizontal (geocentric up), states of shape (>=6, k)."""
    position, velocity = states[:3], states[3:6]
    up = position / np.linalg.norm(position, axis=0)
    return -np.einsum("ij,ij->j", up, velocity) / np.linalg.norm(velocity, axis=0)
