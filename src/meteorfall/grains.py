"""Light of grains: the dust of a breakup and the grains an eroding fragment sheds (issue #2).

MetSim (Vida et al.; the erosion model of Borovička et al. 2007) flies every grain as a single body: it slows
down and ablates on its own, and radiates a fraction tau of the kinetic energy it loses, like any body. A grain
of 0.1-1 g at 20 km/s slows down within about 0.05 s at 35 km, but within seconds at 70 km, so grains shed high
up glow for a long time and smooth the light curve there.

:func:`grain_light` does the same for a set of releases (a breakup's dust, or the mass an eroding fragment
sheds over one step of the light curve). Each release is split into mass bins of a power-law distribution of
grain masses, dN/dm ~ m^-s between a smallest and a largest grain (MetSim's convention: s is the index of the
differential distribution; s = 2 puts the same mass in every decade). Each bin flies on a straight line along
its parent's path, from the parent's height and speed, with

    dv/dt = -K_g rho_a v^2 m^(-1/3),    dm/dt = -K_g sigma rho_a v^3 m^(2/3),

no gravity and no wind, until it slows below the luminous speed. The energy it radiates is binned on the time
grid of the light curve.

The grains' shape-density coefficient is the meteoroid's, K_g = K (rho_m / rho_g)^(2/3) for a grain density
rho_g; their sigma is their parent's.
"""

from dataclasses import dataclass
import math

import numba
import numpy as np

from .integrator import _density

EFFICIENCY_CODES = {"borovicka2020": 0, "ceplecha_revelle2005": 1}


@numba.njit(cache=True)
def _tau(speed, mass, density_ratio, code):
    """Luminous efficiency (as ``lightcurve.luminous_efficiency``), one body."""
    v = speed / 1000.0
    ln_v = math.log(max(v, 1e-3))
    ln_m = math.log(max(mass, 1e-12))
    polynomial = 9.781 * ln_v**2 - 10.307 * ln_v - 3.0414 * ln_v**3 + 0.3213 * ln_v**4
    if code == 0:
        mass_term = 0.347 * math.tanh(0.38 * ln_m)
        speed_term = 0.567 + polynomial if v < 25.372 else -1.4286 + ln_v
        return math.exp(speed_term + mass_term) / 100.0
    ln_r = math.log(max(density_ratio, 1e-12))
    common = 0.40 * math.tanh(0.38 * ln_m) - 0.64 * ln_r - 0.24 * ln_r**2 - 0.029 * ln_r**3 - 0.0016 * ln_r**4
    speed_term = -1.230 + polynomial if v < 25.372 else -3.226 + ln_v
    return math.exp(speed_term + common) / 100.0


@numba.njit(cache=True)
def _fly_grains(t0, mass, speed, height, sin_slope, sigma, bin_mass, bin_weight, k_grain, time_step, n_times,
                params, log_rho, code, density_at_max, luminous_speed):  # fmt: skip
    """Energy radiated by the grains of every release in each cell (t_{k-1}, t_k] of the time grid [J]."""
    energy = np.zeros(n_times)
    t_end = (n_times - 1) * time_step
    for r in range(t0.shape[0]):
        if mass[r] <= 0.0 or speed[r] <= luminous_speed:
            continue
        for b in range(bin_mass.shape[0]):
            n_grains = mass[r] * bin_weight[b] / bin_mass[b]
            t, v, m, h = t0[r], speed[r], bin_mass[b], height[r]
            while v > luminous_speed and m > 1e-6 * bin_mass[b] and t < t_end and h > 0.0:
                rho = _density(h, params, log_rho)
                cube_root = m ** (1.0 / 3.0)
                deceleration = k_grain * rho * v * v / cube_root
                ablation = k_grain * sigma[r] * rho * v**3 * cube_root * cube_root
                rate = max(deceleration / v, ablation / m)
                dt = min(0.5 * time_step, 0.05 / rate)
                # midpoint (RK2) step of v, m and h
                vm = v - 0.5 * dt * deceleration
                mm = max(m - 0.5 * dt * ablation, 1e-3 * m)
                hm = h - 0.5 * dt * v * sin_slope[r]
                rho = _density(hm, params, log_rho)
                cube_root = mm ** (1.0 / 3.0)
                deceleration = k_grain * rho * vm * vm / cube_root
                ablation = k_grain * sigma[r] * rho * vm**3 * cube_root * cube_root
                ratio = 1.0 if density_at_max <= 0.0 else rho / density_at_max
                power = _tau(vm, mm, ratio, code) * (0.5 * vm * vm * ablation + mm * vm * deceleration)
                # shared linearly between the two nearest cells (centres at t_k - step/2), so that the curve is
                # continuous in the time of the release (the fit's Jacobian needs that)
                position = (t + 0.5 * dt) / time_step + 0.5
                cell = int(math.floor(position))
                share = position - cell
                if cell < n_times:
                    energy[cell] += (1.0 - share) * n_grains * power * dt
                if cell + 1 < n_times:
                    energy[cell + 1] += share * n_grains * power * dt
                t += dt
                v -= dt * deceleration
                m = max(m - dt * ablation, 0.0)
                h -= dt * vm * sin_slope[r]
    return energy


@dataclass(frozen=True)
class GrainDistribution:
    """Masses of the grains of dust and erosion.

    Attributes:
        mass_range_kg (tuple[float, float]): Smallest and largest grain [kg]. MetSim's Novo Mesto solution uses
            1e-4 to 1e-3 kg.
        mass_index (float): s of the differential distribution dN/dm ~ m^-s (MetSim's convention; 2 puts the same
            mass in every decade).
        n_bins (int): Mass bins, logarithmically spaced.
        density_kg_m3 (float | None): Grain density [kg/m^3]; None for the meteoroid's bulk density.
    """

    mass_range_kg: tuple[float, float] = (1e-4, 1e-3)
    mass_index: float = 2.0
    n_bins: int = 4
    density_kg_m3: float | None = None

    def bins(self) -> tuple[np.ndarray, np.ndarray]:
        """Representative mass of each bin (its geometric middle) [kg] and the fraction of the mass in it."""
        low, high = self.mass_range_kg
        if high <= low:
            return np.array([low]), np.array([1.0])
        edges = np.geomspace(low, high, self.n_bins + 1)
        s = self.mass_index
        if abs(s - 2.0) < 1e-12:
            weight = np.log(edges[1:] / edges[:-1])
        else:
            weight = (edges[1:] ** (2.0 - s) - edges[:-1] ** (2.0 - s)) / (2.0 - s)
        return np.sqrt(edges[1:] * edges[:-1]), weight / weight.sum()


def grain_light(
    releases: np.ndarray,
    times_s: np.ndarray,
    distribution: GrainDistribution,
    shape_density_coefficient: float,
    bulk_density_kg_m3: float,
    params: np.ndarray,
    log_rho: np.ndarray,
    efficiency: str,
    density_at_max: float | None,
    luminous_speed_m_s: float,
) -> np.ndarray:
    """Mean power radiated by grains over each step (t_{k-1}, t_k] of a uniform time grid [W].

    Args:
        releases (np.ndarray): One row per release: time [s], mass [kg], speed [m/s], height [m], sine of the
            path's angle below the horizontal, sigma of the grains [s^2/m^2]. Shape (n, 6).
        times_s (np.ndarray): Uniform time grid starting at 0 [s].
        distribution (GrainDistribution): Grain masses and density.
        shape_density_coefficient (float): K of the meteoroid [m^2 kg^(-2/3)].
        bulk_density_kg_m3 (float): Density of the meteoroid [kg/m^3].
        params (np.ndarray): Parameters of the compiled model (for the atmosphere table).
        log_rho (np.ndarray): Log air density of the compiled model.
        efficiency (str): Luminous efficiency model.
        density_at_max (float | None): Air density at the height of maximum light (Ceplecha & ReVelle only).
        luminous_speed_m_s (float): Grains stop glowing below this speed [m/s].

    Returns:
        np.ndarray: Power on the time grid [W].
    """
    releases = np.ascontiguousarray(np.reshape(releases, (-1, 6)), dtype=np.float64)
    time_step = float(times_s[1] - times_s[0])
    grain_density = distribution.density_kg_m3 or bulk_density_kg_m3
    k_grain = shape_density_coefficient * (bulk_density_kg_m3 / grain_density) ** (2.0 / 3.0)
    bin_mass, bin_weight = distribution.bins()
    energy = _fly_grains(*(np.ascontiguousarray(releases[:, j]) for j in range(6)), bin_mass, bin_weight, k_grain,
                         time_step, len(times_s), params, log_rho, EFFICIENCY_CODES[efficiency],
                         density_at_max or 0.0, luminous_speed_m_s)  # fmt: skip
    return energy / time_step
