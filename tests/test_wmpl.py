"""WMPL trajectory report reader, on the Novo Mesto report (CC BY 4.0, data/novo_mesto_2020)."""

import math
from pathlib import Path

import pytest

from meteorfall.case import Case
from meteorfall.cases import DATA_DIR
from meteorfall.frames import EarthEphemeris
from meteorfall.orbit import geocentric_radiant, orbit_from_entry
from meteorfall.wmpl import case_entries, read_gmn_summary, read_wmpl_report

REPORT = DATA_DIR / "novo_mesto_2020" / "wmpl_report_20200228_093032.txt"


def test_report_values():
    report = read_wmpl_report(REPORT)
    assert report.reference_time_utc.isoformat() == "2020-02-28T09:30:32.268919"
    assert report.begin == (45.440491, 15.323708, 72569.27)
    assert report.end == (45.855177, 15.06385, 17075.37)
    assert report.azimuth_deg == (156.58211, 0.0737)
    assert report.elevation_deg == (47.85803, 0.02905)
    assert report.initial_speed_m_s == pytest.approx((22116.51, 13.92))
    assert report.orbit["a"] == (1.454914, 0.00354) and report.orbit["T_J"] == (4.405573, 0.008285)


def test_imported_fall_reproduces_the_wmpl_solution():
    case = Case("imported", {"title": "imported", **case_entries(read_wmpl_report(REPORT))})
    observation = case.observation
    direction = geocentric_radiant(observation).geocentric_direction
    assert math.degrees(math.atan2(direction[1], direction[0])) % 360 == pytest.approx(330.94747, abs=0.01)
    assert math.degrees(math.asin(direction[2])) == pytest.approx(2.36035, abs=0.01)
    elements = orbit_from_entry(observation, EarthEphemeris.default())
    assert elements.semi_major_axis_km / 1.495978707e8 == pytest.approx(1.454914, abs=0.00354)
    assert math.degrees(elements.inclination_rad) == pytest.approx(8.776462, abs=0.021351)


GMN_EXCERPT = Path(__file__).parent / "data" / "gmn_traj_summary_excerpt.txt"  # one row of a GMN summary, CC BY 4.0


def test_gmn_summary_row():
    report = read_gmn_summary(GMN_EXCERPT, "20261114002748_QGcmG")
    assert report.reference_time_utc.isoformat() == "2026-11-14T00:27:48.616256"
    assert report.begin == (47.272091, 4.454995, 108369.6)
    assert report.end == (47.445158, 4.486874, 63344.8)
    assert report.azimuth_deg == (187.1266, 0.1533)
    assert report.elevation_deg == (66.50072, 0.0764)
    assert report.initial_speed_m_s == (30806.26, 26.7)
    assert report.orbit["raan"] == (231.234475, 0.0013) and report.orbit["T_J"] == (2.960185, 0.012)
    with pytest.raises(ValueError, match="no trajectory"):
        read_gmn_summary(GMN_EXCERPT, "20261114002748_xxxxx")


def test_gmn_case_reproduces_the_gmn_orbit():
    entries = case_entries(read_gmn_summary(GMN_EXCERPT, "20261114002748_QGcmG"))
    assert "WGS84" not in entries["observation"]["source"]  # the summary does not state the datum
    case = Case("gmn", {"title": "gmn", **entries})
    elements = orbit_from_entry(case.observation, EarthEphemeris.default())
    assert elements.semi_major_axis_km / 1.495978707e8 == pytest.approx(2.31196, abs=2 * 0.0133)
    assert elements.eccentricity == pytest.approx(0.846364, abs=0.003)
    assert math.degrees(elements.inclination_rad) == pytest.approx(2.743186, abs=2 * 0.0849)
