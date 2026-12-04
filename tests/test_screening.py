"""Fireball screen: reading CNEOS records, their flags, trajectories and cases (offline)."""

import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall import screening
from meteorfall.case import Case
from meteorfall.screening import case_config, parse_cneos, screen

# Rows of the CNEOS fireball API (version 1.2, fields as requested with vel-comp=true): Novo Mesto, a record
# without a location or a velocity, and Košice.
PAYLOAD = {
    "signature": {"source": "NASA/JPL Fireball Data API", "version": "1.2"},
    "fields": ["date", "energy", "impact-e", "lat", "lat-dir", "lon", "lon-dir", "alt", "vel", "vx", "vy", "vz"],
    "data": [
        ["2020-02-28 09:30:34", "10.4", "0.31", "45.7", "N", "15.1", "E", "34.5", "21.5", "-18.2", "-11.3", "-2.1"],
        ["2020-02-24 22:21:28", "2.01", "0.073", "3.6", "N", "96.0", "W", None, None, None, None, None],
        ["2010-02-28 22:24:50", "14.9", "0.43", "48.7", "N", "21.0", "E", "37.0", "15.1", "-11.7", "2.7", "-9.1"],
    ],
}


@pytest.fixture(scope="module")
def fireballs():
    return parse_cneos(PAYLOAD)


def angle_deg(a: np.ndarray, b: np.ndarray) -> float:
    return math.degrees(math.acos(np.clip(np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b), -1.0, 1.0)))


def test_parse(fireballs):
    novo_mesto, unlocated, _ = fireballs
    assert novo_mesto.lat_deg == 45.7 and novo_mesto.lon_deg == 15.1 and novo_mesto.height_m == 34.5e3
    assert novo_mesto.speed_m_s == pytest.approx(21.5e3, abs=100.0)  # components rounded to 0.1 km/s
    assert novo_mesto.radiated_energy_j == pytest.approx(10.4e10)
    assert novo_mesto.mass_kg == pytest.approx(2 * 0.31 * 4.184e12 / novo_mesto.speed_m_s**2)
    assert novo_mesto.label == "cneos_20200228_093034"
    assert unlocated.lon_deg == -96.0  # west is negative
    assert math.isnan(unlocated.height_m) and unlocated.velocity_ecef_m_s is None
    assert not unlocated.located and math.isnan(unlocated.speed_m_s) and math.isnan(unlocated.radiant[0])


@pytest.mark.parametrize("index, case_name, max_deg", [(0, "novo_mesto_2020", 1.5), (2, "kosice_2010", 5.0)])
def test_radiant_against_the_camera_trajectory(fireballs, index, case_name, max_deg):
    """The CNEOS radiants of two falls agree with their camera trajectories (0.8 and 3.8 deg)."""
    fireball = fireballs[index]
    camera = mf.load_case(case_name).observation
    assert angle_deg(fireball.velocity_ecef_m_s, camera.direction_ecef) < max_deg


def test_observation_runs_along_the_velocity_through_the_peak(fireballs):
    fireball = fireballs[0]
    observation = fireball.observation()
    assert observation.start_height_m == pytest.approx(100e3, abs=1.0)
    assert (observation.end_lat_deg, observation.end_lon_deg, observation.end_height_m) == (45.7, 15.1, 34.5e3)
    assert angle_deg(observation.direction_ecef, fireball.velocity_ecef_m_s) < 1e-3
    assert observation.entry_speed_m_s == pytest.approx(fireball.speed_m_s)
    with pytest.raises(ValueError):
        fireballs[1].observation()


def test_flags(fireballs, monkeypatch):
    novo_mesto, unlocated, kosice = fireballs
    unchecked = screen(novo_mesto, check_land=False)
    assert unchecked.low and unchecked.slow and not unchecked.candidate
    assert unchecked.reasons == "land not checked"
    assert screen(unlocated, check_land=False).reasons == "no location, no velocity"
    monkeypatch.setattr(screening, "land_fraction", lambda lat, lon, radius_deg=0.5: 1.0)
    assert screen(kosice).candidate and screen(kosice).reasons == "candidate"
    monkeypatch.setattr(screening, "land_fraction", lambda lat, lon, radius_deg=0.5: 0.0)
    assert screen(kosice).reasons == "over sea"


def test_case_from_a_record(fireballs):
    """The case of a candidate loads, keeps the CNEOS trajectory and gives wide priors."""
    fireball = fireballs[0]
    case = Case(name=fireball.label, config=case_config(fireball))
    observation = case.observation
    assert (observation.end_lat_deg, observation.end_lon_deg, observation.end_height_m) == (45.7, 15.1, 34.5e3)
    assert angle_deg(observation.direction_ecef, fireball.velocity_ecef_m_s) < 0.01
    assert observation.entry_speed_m_s == pytest.approx(fireball.speed_m_s, abs=0.1)
    assert case.meteoroid("wide").mass_kg == pytest.approx(fireball.mass_kg, abs=0.1)
    assert case.trajectory_uncertainty is not None
    assert case.config["monte_carlo"]["mass_factor"] == [0.05, 2.0]  # the range of the five calibration falls
    assert case.wind_times_utc == [fireball.time_utc]
