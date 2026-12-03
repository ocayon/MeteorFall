"""Terrain: decoding, interpolation, and stones landing on the terrain in both solvers."""

from dataclasses import replace
import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.geodesy import ecef_to_lla
from meteorfall.terrain import _tile_coordinates, decode_terrarium


def tilted_plane(lat_c: float, lon_c: float, base_m: float, slope_m_per_deg: float) -> mf.TerrainGrid:
    """A plane rising northwards by ``slope_m_per_deg`` per degree of latitude."""
    lat = np.arange(lat_c - 0.3, lat_c + 0.3001, 0.01)
    lon = np.arange(lon_c - 0.3, lon_c + 0.3001, 0.01)
    heights = base_m + slope_m_per_deg * (lat[:, None] - lat_c) + 0.0 * lon[None, :]
    return mf.TerrainGrid(lat, lon, heights, source="synthetic")


def test_decode_terrarium():
    rgb = np.array([[[128, 0, 0], [128, 10, 128], [127, 255, 0]]], dtype=np.uint8)
    assert decode_terrarium(rgb)[0] == pytest.approx([0.0, 10.5, -1.0])


def test_tile_coordinates():
    x, y = _tile_coordinates(np.array([0.0]), np.array([0.0]), 1)
    assert (x[0], y[0]) == pytest.approx((1.0, 1.0))


def test_height_at_is_bilinear_and_clamped(tmp_path):
    grid = tilted_plane(42.0, -83.0, 200.0, 1000.0)
    assert grid.height_at(42.05, -83.0) == pytest.approx(250.0)
    assert grid.height_at(43.0, -83.0) == pytest.approx(grid.height_at(42.3, -83.0))  # beyond the edge: constant
    grid.save(tmp_path / "terrain.npz")
    assert mf.TerrainGrid.load(tmp_path / "terrain.npz").height_at(42.05, -83.0) == pytest.approx(250.0, abs=1e-3)


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_stones_land_on_the_terrain(observation, properties, atmosphere, solver):
    terrain = tilted_plane(observation.end_lat_deg, observation.end_lon_deg, 300.0, 2000.0)
    stone = replace(properties, mass_kg=0.05, strength_pa=math.inf)
    settings = mf.IntegrationSettings(solver=solver)
    result = mf.simulate_fall(observation, stone, atmosphere, mf.WindProfile.calm(), mf.NumpyRandomSource(0), settings,
                              terrain=terrain)  # fmt: skip
    lat, lon, height = ecef_to_lla(*result.ground_records[0].end_state[:3])
    assert height == pytest.approx(terrain.height_at(lat, lon), abs=0.01)
    assert height != pytest.approx(observation.ground_height_m, abs=1.0)


def test_both_solvers_agree_on_the_terrain(observation, properties, atmosphere, wind):
    terrain = tilted_plane(observation.end_lat_deg, observation.end_lon_deg, 300.0, 2000.0)
    stone = replace(properties, mass_kg=0.05, strength_pa=math.inf)
    ends = [
        mf.simulate_fall(observation, stone, atmosphere, wind, mf.NumpyRandomSource(0),
                         mf.IntegrationSettings(solver=solver), terrain=terrain).ground_records[0].end_state[:3]  # fmt: skip
        for solver in ("numba", "scipy")
    ]
    assert np.linalg.norm(ends[0] - ends[1]) < 0.1


def test_hamburg_terrain_is_above_the_ellipsoid():
    terrain = mf.TerrainGrid.load(mf.hamburg_2018_data_dir() / "terrain.npz")
    assert terrain.geoid_height_m == pytest.approx(-34.25)
    # 260 m above sea level under the end point, as the thesis assumed, is 226 m above the ellipsoid
    assert terrain.height_at(42.451, -83.857) == pytest.approx(226.0, abs=5.0)
