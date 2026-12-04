"""Novo Mesto (2020) case, radiosonde-format winds, and the dark flight against the published one."""

import csv
import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.geodesy import ecef_to_enu_vector, lla_to_ecef

SOUNDING = """\
-----------------------------------------------------------------------------
   PRES   HGHT   TEMP   DWPT   RELH   MIXR   DRCT   SKNT   THTA   THTE   THTV
    hPa     m      C      C      %    g/kg    deg   knot     K      K      K
-----------------------------------------------------------------------------
 1000.0    100   +7.5   -1.0     33   1.11    270     10  266.6  277.7  288.8
  500.0   5000  -20.0   -1.0     33   1.11    360     20  266.6  277.7  288.8
-----------------------------------------------------------------------------
"""


def test_profile_from_sounding(tmp_path):
    path = tmp_path / "sounding.txt"
    path.write_text(SOUNDING, encoding="utf-8")
    profile = mf.profile_from_sounding(path, 45.0, 15.0, altitude_m=np.arange(0.0, 10001.0, 100.0))

    def enu(h):
        return ecef_to_enu_vector(np.array(profile.velocity_at(h)), 45.0, 15.0)

    knot = 0.514444
    assert enu(100.0) == pytest.approx([10 * knot, 0.0, 0.0], abs=1e-9)  # from the west: blows east
    assert enu(0.0) == pytest.approx(enu(100.0))  # lowest level kept below
    top = 6371229.0 * 5000.0 / (6371229.0 - 5000.0)  # geometric height of the 5000 m geopotential level
    w = (4000.0 - 100.0) / (top - 100.0)  # linear between the levels; the upper wind blows south
    assert enu(4000.0) == pytest.approx([10 * knot * (1 - w), -20 * knot * w, 0.0], abs=1e-6)
    assert enu(9000.0) == pytest.approx([0.0, 0.0, 0.0])  # above the top


def test_dark_flight_release_sets_position_speed_and_direction():
    release = mf.novo_mesto_2020_dark_flight_release()
    state = release.observation().initial_state(0.1)
    assert np.linalg.norm(state[:3] - lla_to_ecef(release.lat_deg, release.lon_deg, release.height_m)) < 1e-6
    assert np.linalg.norm(state[3:6]) == pytest.approx(release.speed_m_s)
    east, north, up = ecef_to_enu_vector(-state[3:6] / release.speed_m_s, release.lat_deg, release.lon_deg)
    assert math.degrees(math.asin(up)) == pytest.approx(release.radiant_elevation_deg, abs=1e-6)
    assert math.degrees(math.atan2(east, north)) % 360.0 == pytest.approx(release.radiant_azimuth_deg, abs=1e-6)


def test_novo_mesto_recoveries():
    finds = mf.novo_mesto_2020_recoveries()
    assert sorted(round(f.mass_kg * 1e3) for f in finds) == [48, 203, 469]


def test_sphere_dark_flight_agrees_with_wmpl():
    """Same release, same WRF wind: a 100 g sphere lands within 300 m of the published endpoint (clone spread ~1.1 km)."""
    release = mf.novo_mesto_2020_dark_flight_release()
    data = mf.novo_mesto_2020_data_dir()
    wind = mf.profile_from_sounding(data / "wrf_wind_profile.txt", release.lat_deg, release.lon_deg)
    atmosphere = mf.AtmosphereTable.nrlmsise00(release.lat_deg, release.lon_deg, release.epoch_utc)
    sphere_k = 0.58 * 1.209 * 3400.0 ** (-2.0 / 3.0)
    stone = mf.MeteoroidProperties(0.1, sphere_k, 0.004e-6, 3400.0, math.inf, 0.25)
    result = mf.simulate_fall(release.observation(), stone, atmosphere, wind, mf.NumpyRandomSource(0))
    lat, lon = result.impact_points[0]
    rows = csv.DictReader(line for line in data.joinpath("wmpl_common_release_endpoints.csv").open(encoding="utf-8")
                          if not line.startswith("#"))  # fmt: skip
    wmpl = next(r for r in rows if r["shape"] == "sphere" and float(r["mass_kg"]) == 0.1)
    target = lla_to_ecef(float(wmpl["nominal_latitude_deg"]), float(wmpl["nominal_longitude_deg"]), 0.0)
    assert np.linalg.norm(lla_to_ecef(lat, lon, 0.0) - target) < 300.0
