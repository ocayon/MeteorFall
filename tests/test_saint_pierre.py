"""Saint-Pierre-le-Viger (2023 CX1): published radiant and the terrain box over the finds."""

import math

import pytest

import meteorfall as mf


def test_published_radiant_and_terrain_box():
    from meteorfall.case import _terrain_box
    from meteorfall.frames import ecef_to_gcrs_matrix

    case = mf.load_case("saint_pierre_le_viger_2023")
    observation = case.observation
    v = -(ecef_to_gcrs_matrix(observation.epoch_utc) @ observation.direction_ecef)
    assert math.degrees(math.atan2(v[1], v[0])) % 360 == pytest.approx(128.286, abs=1e-6)
    assert math.degrees(math.asin(v[2])) == pytest.approx(41.505, abs=1e-6)
    assert observation.end_height_m == 29412.0 and observation.start_height_m == pytest.approx(101755.0, abs=0.01)
    (lat_low, lat_high), (lon_low, lon_high) = _terrain_box(case)
    for find in case.recoveries:
        assert lat_low < find.lat_deg < lat_high and lon_low < find.lon_deg < lon_high
