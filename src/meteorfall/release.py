"""Strewn field from a published dark-flight release point, for falls without a fragmentation model.

Many fall papers publish where the meteorites left the luminous flight
(height, speed, direction) instead of a fragmentation model. Each Monte Carlo
run releases a set of stones there, with:

* the release point and velocity perturbed within their one-sigma errors;
* one wind scenario of the fall;
* masses log-uniform over a range, and a drag factor per stone (its shape).

Each stone is then flown to the ground (or the terrain) without breaking.
"""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
import math
import os
from typing import TYPE_CHECKING

import numpy as np

from .atmosphere import AtmosphereTable
from .cases import DarkFlightRelease, MeteoroidProperties
from .dynamics import IntegrationSettings
from .randomness import NumpyRandomSource
from .simulation import FallResult, simulate_fall
from .wind import WindProfile

if TYPE_CHECKING:
    from .terrain import TerrainGrid

STONE_SETTINGS = IntegrationSettings(min_fragment_mass_kg=1e-5)
"""Follow every stone to the ground, even when ablation takes it below 1 g."""


@dataclass(frozen=True)
class ReleaseUncertainty:
    """One-sigma errors of a release point.

    Attributes:
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].
        height_m (float): Height [m].
        speed_m_s (float): Speed [m/s].
        azimuth_deg (float): Radiant azimuth [deg].
        elevation_deg (float): Radiant elevation [deg].
    """

    lat_deg: float = 0.0
    lon_deg: float = 0.0
    height_m: float = 0.0
    speed_m_s: float = 0.0
    azimuth_deg: float = 0.0
    elevation_deg: float = 0.0


@dataclass(frozen=True)
class StoneModel:
    """Stones released at the release point.

    Attributes:
        shape_density_coefficient (float): K of the reference shape (e.g. a sphere) [m^2 kg^(-2/3)].
        ablation_coefficient (float): sigma [s^2 m^-2].
        bulk_density_kg_m3 (float): Bulk density [kg/m^3].
        mass_range_kg (tuple[float, float]): Masses are drawn log-uniform in this range [kg].
        stones_per_run (int): Stones released in each run.
        drag_factor_range (tuple[float, float]): Range of the factor on K for each stone (its shape).
    """

    shape_density_coefficient: float
    ablation_coefficient: float
    bulk_density_kg_m3: float
    mass_range_kg: tuple[float, float] = (0.001, 1.0)
    stones_per_run: int = 40
    drag_factor_range: tuple[float, float] = (1.0, 1.0)


_WORKER: dict = {}


def _init_worker(release, stones, uncertainty, atmosphere, winds, terrain) -> None:
    _WORKER.update(release=release, stones=stones, uncertainty=uncertainty, atmosphere=atmosphere, winds=winds,
                   terrain=terrain)  # fmt: skip


def _run_one(seed: np.random.SeedSequence) -> FallResult:
    release: DarkFlightRelease = _WORKER["release"]
    stones: StoneModel = _WORKER["stones"]
    sigma: ReleaseUncertainty = _WORKER["uncertainty"]
    winds: tuple[WindProfile, ...] = _WORKER["winds"]
    rng = np.random.default_rng(seed)
    offsets = rng.standard_normal(6) * np.array(
        [sigma.lat_deg, sigma.lon_deg, sigma.height_m, sigma.speed_m_s, sigma.azimuth_deg, sigma.elevation_deg]
    )
    perturbed = replace(
        release,
        lat_deg=release.lat_deg + offsets[0],
        lon_deg=release.lon_deg + offsets[1],
        height_m=release.height_m + offsets[2],
        speed_m_s=release.speed_m_s + offsets[3],
        radiant_azimuth_deg=release.radiant_azimuth_deg + offsets[4],
        radiant_elevation_deg=release.radiant_elevation_deg + offsets[5],
    )
    wind_index = int(rng.integers(len(winds)))
    observation = perturbed.observation()
    low, high = stones.mass_range_kg
    result = FallResult()
    for k in range(stones.stones_per_run):
        mass = math.exp(rng.uniform(math.log(low), math.log(high)))
        factor = float(rng.uniform(*stones.drag_factor_range))
        stone = MeteoroidProperties(mass, stones.shape_density_coefficient * factor, stones.ablation_coefficient,
                                    stones.bulk_density_kg_m3, math.inf, 0.25)  # fmt: skip
        fall = simulate_fall(observation, stone, _WORKER["atmosphere"], winds[wind_index], NumpyRandomSource(0),
                             STONE_SETTINGS, terrain=_WORKER["terrain"])  # fmt: skip
        result.records.extend(replace(r, fragment_id=f"s{k + 1}", drag_factor=factor) for r in fall.records)
    result.inputs = {
        "wind_index": wind_index,
        "release_lat_offset_deg": float(offsets[0]),
        "release_lon_offset_deg": float(offsets[1]),
        "release_height_offset_m": float(offsets[2]),
        "release_speed_offset_m_s": float(offsets[3]),
        "release_azimuth_offset_deg": float(offsets[4]),
        "release_elevation_offset_deg": float(offsets[5]),
    }
    return result


def release_monte_carlo(
    release: DarkFlightRelease,
    stones: StoneModel,
    atmosphere: AtmosphereTable,
    winds: tuple[WindProfile, ...],
    n_runs: int,
    seed: int = 0,
    uncertainty: ReleaseUncertainty = ReleaseUncertainty(),
    terrain: "TerrainGrid | None" = None,
    n_workers: int | None = None,
) -> list[FallResult]:
    """Release stones from a dark-flight release point, in parallel runs.

    Args:
        release (DarkFlightRelease): Published release point.
        stones (StoneModel): Stones released in each run.
        atmosphere (AtmosphereTable): Air density and temperature.
        winds (tuple[WindProfile, ...]): Wind scenarios; each run uses one.
        n_runs (int): Number of runs.
        seed (int): Root seed.
        uncertainty (ReleaseUncertainty): One-sigma errors of the release.
        terrain (TerrainGrid | None): Ground heights; None for a flat ground.
        n_workers (int | None): Worker processes (default: CPU count - 1).

    Returns:
        list[FallResult]: One result per run; each holds one record per stone.
    """
    seeds = np.random.SeedSequence(seed).spawn(n_runs)
    n_workers = n_workers or max(1, (os.cpu_count() or 2) - 1)
    init_args = (release, stones, uncertainty, atmosphere, tuple(winds), terrain)
    if n_workers == 1:
        _init_worker(*init_args)
        return [_run_one(s) for s in seeds]
    with ProcessPoolExecutor(n_workers, initializer=_init_worker, initargs=init_args) as pool:
        return list(pool.map(_run_one, seeds))
