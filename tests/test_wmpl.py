"""WMPL trajectory report reader, on the Novo Mesto report (CC BY 4.0, data/novo_mesto_2020)."""

import math

import pytest

from meteorfall.case import Case
from meteorfall.cases import DATA_DIR
from meteorfall.frames import EarthEphemeris
from meteorfall.orbit import geocentric_radiant, orbit_from_entry
from meteorfall.wmpl import case_entries, read_wmpl_report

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
