"""Track frame, recovered meteorites and strewn-field statistics."""

import numpy as np
import pytest

import meteorfall as mf


@pytest.fixture(scope="module")
def frame(observation) -> mf.TrackFrame:
    return mf.TrackFrame.from_observation(observation)


def test_hamburg_track_heads_west_north_west(frame):
    assert frame.azimuth_deg == pytest.approx(301.3, abs=0.1)


def test_end_point_is_the_origin_and_start_point_is_up_track(frame, observation):
    along, cross = frame.to_track(
        np.array([observation.end_lat_deg, observation.start_lat_deg]),
        np.array([observation.end_lon_deg, observation.start_lon_deg]),
    )
    assert along[0] == pytest.approx(0.0, abs=1e-9)
    assert cross == pytest.approx([0.0, 0.0], abs=0.05)
    assert along[1] == pytest.approx(-28.0, abs=1.0)  # 28 km ground track


def test_cross_track_is_positive_to_the_left(frame, observation):
    # facing west-north-west, south is on the left
    _, cross = frame.to_track(np.array([observation.end_lat_deg - 0.01]), np.array([observation.end_lon_deg]))
    assert cross[0] > 0.0


def test_recoveries_match_brown_et_al_table_4():
    recoveries = mf.hamburg_2018_recoveries()
    masses = sorted(m.mass_kg for m in recoveries)
    assert len(recoveries) == 26
    assert masses[-1] == pytest.approx(0.1026)
    assert sum(masses) == pytest.approx(0.5701, abs=1e-4)


def test_field_statistics_of_a_known_line():
    mass = np.array([0.001, 0.01, 0.1])
    along = np.array([-1.0, 0.0, 1.0])
    stats = mf.FieldStatistics.from_points(along, np.array([0.1, 0.2, 0.3]), mass)
    assert stats.along_km_per_decade == pytest.approx(1.0)
    assert stats.mean_cross_km == pytest.approx(0.2)
    assert stats.median_along_km == pytest.approx(0.0)
