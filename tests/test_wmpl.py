"""WMPL trajectory report reader, on the Novo Mesto report (CC BY 4.0, data/novo_mesto_2020)."""

import math
from pathlib import Path
import re

import pytest

from meteorfall.case import Case
from meteorfall.cases import DATA_DIR
from meteorfall.frames import EarthEphemeris
from meteorfall.orbit import geocentric_radiant, orbit_from_entry
from meteorfall.wmpl import case_entries, on_ellipsoid, read_gmn_summary, read_wmpl_report

REPORT = DATA_DIR / "novo_mesto_2020" / "wmpl_report_20200228_093032.txt"
N_NOVO_MESTO = 46.83  # EGM96 geoid height at the end point (data/novo_mesto_2020/terrain.npz)


def geoid(lat_deg, lon_deg):
    """A constant geoid height: the tests stay offline."""
    return N_NOVO_MESTO


def no_geoid(lat_deg, lon_deg):
    raise AssertionError("WGS84 heights need no geoid")


def test_report_values():
    report = read_wmpl_report(REPORT)
    assert report.reference_time_utc.isoformat() == "2020-02-28T09:30:32.268919"
    assert report.begin == (45.440491, 15.323708, 72569.27)
    assert report.end == (45.855177, 15.06385, 17075.37)
    assert report.height_datum == "EGM96"  # its Notes: "Height (m) is in the EGM96 datum"
    assert report.azimuth_deg == (156.58211, 0.0737)
    assert report.elevation_deg == (47.85803, 0.02905)
    assert report.initial_speed_m_s == pytest.approx((22116.51, 13.92))
    assert report.orbit["a"] == (1.454914, 0.00354) and report.orbit["T_J"] == (4.405573, 0.008285)


def test_egm96_heights_move_to_the_ellipsoid():
    report = on_ellipsoid(read_wmpl_report(REPORT), geoid)
    assert report.height_datum == "WGS84" and report.geoid_heights_m == (N_NOVO_MESTO, N_NOVO_MESTO)
    assert report.begin[2] == pytest.approx(72569.27 + N_NOVO_MESTO)
    assert report.end[2] == pytest.approx(17075.37 + N_NOVO_MESTO)
    entries = case_entries(read_wmpl_report(REPORT), geoid=geoid)
    assert entries["observation"]["end"]["height_m"] == pytest.approx(17075.37 + N_NOVO_MESTO)
    assert "geoid height N, +46.83 m" in entries["observation"]["source"]


def test_report_of_2024_with_msl_and_wgs84_heights(tmp_path):
    """WMPL's reports since April 2024 label the points 'Lat (+N)', 'Lon (+E)', 'Ht MSL' and 'Ht WGS84'."""
    lines, point = [], None
    for line in REPORT.read_text(encoding="utf-8").splitlines():
        if line and not line[0].isspace():
            point = line if line in ("Begin point on the trajectory:", "End point on the trajectory:") else None
        if point and line.startswith(("  Lat =", "  Lon =")):
            line = line.replace("  Lat =", "  Lat (+N) =").replace("  Lon =", "  Lon (+E) =")
        if point and line.startswith("  Ht  ="):
            height = float(re.search(r"=\s*([\d.]+)", line).group(1))
            lines.append(line.replace("  Ht  =", "  Ht MSL   ="))
            line = f"  Ht WGS84 =    {height + 40.0:.2f} +/-  30.00 m"
        lines.append(line)
    path = tmp_path / "20200228_093032_report.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    report = read_wmpl_report(path)
    assert report.height_datum == "WGS84"
    assert report.begin == (45.440491, 15.323708, pytest.approx(72569.27 + 40.0))
    assert report.end == (45.855177, 15.06385, pytest.approx(17075.37 + 40.0))
    assert on_ellipsoid(report, no_geoid) is report

    # a begin point without its WGS84 line must not take the end point's (the blocks follow without a blank line)
    text = path.read_text(encoding="utf-8").replace(f"  Ht WGS84 =    {72569.27 + 40.0:.2f} +/-  30.00 m\n", "", 1)
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="begin height in EGM96, end height in WGS84"):
        read_wmpl_report(path)


def test_imported_fall_reproduces_the_wmpl_solution():
    case = Case("imported", {"title": "imported", **case_entries(read_wmpl_report(REPORT), geoid=geoid)})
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
    assert report.height_datum == "EGM96"  # not stated by the summary: taken as WMPL's
    assert report.azimuth_deg == (187.1266, 0.1533)
    assert report.elevation_deg == (66.50072, 0.0764)
    assert report.initial_speed_m_s == (30806.26, 26.7)
    assert report.orbit["raan"] == (231.234475, 0.0013) and report.orbit["T_J"] == (2.960185, 0.012)
    with pytest.raises(ValueError, match="no trajectory"):
        read_gmn_summary(GMN_EXCERPT, "20261114002748_xxxxx")


def test_gmn_case_reproduces_the_gmn_orbit():
    entries = case_entries(read_gmn_summary(GMN_EXCERPT, "20261114002748_QGcmG"), geoid=geoid)
    assert "does not state the datum" in entries["observation"]["source"]
    assert entries["observation"]["end"]["height_m"] == pytest.approx(63344.8 + N_NOVO_MESTO)
    case = Case("gmn", {"title": "gmn", **entries})
    elements = orbit_from_entry(case.observation, EarthEphemeris.default())
    assert elements.semi_major_axis_km / 1.495978707e8 == pytest.approx(2.31196, abs=2 * 0.0133)
    assert elements.eccentricity == pytest.approx(0.846364, abs=0.003)
    assert math.degrees(elements.inclination_rad) == pytest.approx(2.743186, abs=2 * 0.0849)


def test_gmn_rows_for_matching():
    from datetime import datetime

    from meteorfall.wmpl import read_gmn_rows

    rows = read_gmn_rows(GMN_EXCERPT.read_text(encoding="utf-8"), "excerpt.txt")
    assert len(rows) == 1
    row = rows[0]
    assert row.trajectory_id == "20261114002748_QGcmG" and row.source == "excerpt.txt"
    assert row.begin_utc == datetime(2026, 11, 14, 0, 27, 48, 616256)
    assert row.begin == (47.272091, 4.454995, 108.3696) and row.end == (47.445158, 4.486874, 63.3448)
    assert row.speed_km_s == 30.80626 and row.peak_magnitude == -5.25
    assert row.stations == ("BE000S", "BE000U", "FR000Z", "FR0019", "UK008C")
