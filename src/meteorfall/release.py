"""Strewn field from a published dark-flight release point, for falls without a fragmentation model.

Many fall papers publish where the meteorites left the luminous flight
(height, speed, direction) instead of a fragmentation model, often one point
for the main mass and others for fragments seen separating earlier. Each
Monte Carlo run releases stones from every point, with:

* the release point and velocity perturbed within their one-sigma errors;
* one wind scenario of the fall, shifted by one draw of its error (issue #4);
* masses log-uniform over a range, and a drag factor per stone (its shape).

Each stone is then flown to the ground (or the terrain) without breaking.
"""

from collections.abc import Sequence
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
from .wind import WindError, WindProfile, perturbed_wind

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


@dataclass(frozen=True)
class ReleasePoint:
    """One release point with its stones and errors.

    Attributes:
        release (DarkFlightRelease): Where and how fast the stones leave the luminous flight.
        stones (StoneModel): Stones released there in each run.
        uncertainty (ReleaseUncertainty): One-sigma errors of the point.
        label (str): Name, e.g. "main mass" or "fragment 12".
    """

    release: DarkFlightRelease
    stones: StoneModel
    uncertainty: ReleaseUncertainty = ReleaseUncertainty()
    label: str = ""


_WORKER: dict = {}


def _init_worker(points, atmosphere, winds, terrain, wind_error) -> None:
    _WORKER.update(points=points, atmosphere=atmosphere, winds=winds, terrain=terrain, wind_error=wind_error)


def wind_site(points: Sequence[ReleasePoint]) -> tuple[float, float]:
    """Latitude and longitude [deg] whose east and north axes carry the wind error: the first release point."""
    return points[0].release.lat_deg, points[0].release.lon_deg


def _perturbed(release: DarkFlightRelease, sigma: ReleaseUncertainty, rng: np.random.Generator):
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
    return perturbed, offsets


def _run_one(seed: np.random.SeedSequence) -> FallResult:
    points: tuple[ReleasePoint, ...] = _WORKER["points"]
    winds: tuple[WindProfile, ...] = _WORKER["winds"]
    rng = np.random.default_rng(seed)
    wind_index = int(rng.integers(len(winds)))
    result = FallResult()
    result.inputs = {"wind_index": wind_index}
    wind = winds[wind_index]
    wind_error: WindError | None = _WORKER["wind_error"]
    if wind_error is not None:  # own stream: the release points and stones keep their draws with or without it
        values = wind_error.draw(np.random.default_rng(seed.spawn(1)[0]))
        wind = perturbed_wind(wind, values, *wind_site(points))
        result.inputs.update(values)
    for p, point in enumerate(points):
        release, offsets = _perturbed(point.release, point.uncertainty, rng)
        prefix = "release" if len(points) == 1 else f"release{p}"
        for name, value in zip(("lat_offset_deg", "lon_offset_deg", "height_offset_m", "speed_offset_m_s",
                                "azimuth_offset_deg", "elevation_offset_deg"), offsets):  # fmt: skip
            result.inputs[f"{prefix}_{name}"] = float(value)
        observation = release.observation()
        stones = point.stones
        low, high = stones.mass_range_kg
        for k in range(stones.stones_per_run):
            mass = math.exp(rng.uniform(math.log(low), math.log(high)))
            factor = float(rng.uniform(*stones.drag_factor_range))
            stone = MeteoroidProperties(mass, stones.shape_density_coefficient * factor, stones.ablation_coefficient,
                                        stones.bulk_density_kg_m3, math.inf, 0.25)  # fmt: skip
            fall = simulate_fall(observation, stone, _WORKER["atmosphere"], wind, NumpyRandomSource(0),
                                 STONE_SETTINGS, terrain=_WORKER["terrain"])  # fmt: skip
            result.records.extend(replace(r, fragment_id=f"p{p}s{k + 1}", drag_factor=factor) for r in fall.records)
    return result


def release_monte_carlo(
    points: Sequence[ReleasePoint],
    atmosphere: AtmosphereTable,
    winds: tuple[WindProfile, ...],
    n_runs: int,
    seed: int = 0,
    terrain: "TerrainGrid | None" = None,
    n_workers: int | None = None,
    wind_error: WindError | None = None,
) -> list[FallResult]:
    """Release stones from dark-flight release points, in parallel runs.

    Args:
        points (Sequence[ReleasePoint]): Release points with their stones and errors.
        atmosphere (AtmosphereTable): Air density and temperature.
        winds (tuple[WindProfile, ...]): Wind scenarios; each run uses one for all points.
        n_runs (int): Number of runs.
        seed (int): Root seed.
        terrain (TerrainGrid | None): Ground heights; None for a flat ground.
        n_workers (int | None): Worker processes (default: CPU count - 1).
        wind_error (WindError | None): Error of the wind, drawn once per run and
            applied to the whole profile, in the east and north axes of the first
            release point (:func:`wind_site`). None: the wind is taken as it is.

    Returns:
        list[FallResult]: One result per run; each holds one record per stone.
    """
    seeds = np.random.SeedSequence(seed).spawn(n_runs)
    n_workers = n_workers or max(1, (os.cpu_count() or 2) - 1)
    init_args = (tuple(points), atmosphere, tuple(winds), terrain, wind_error)
    if n_workers == 1:
        _init_worker(*init_args)
        return [_run_one(s) for s in seeds]
    with ProcessPoolExecutor(n_workers, initializer=_init_worker, initargs=init_args) as pool:
        return list(pool.map(_run_one, seeds))
