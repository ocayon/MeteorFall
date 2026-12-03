"""Keplerian elements, ephemeris and orbit determination."""

import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.constants import AU_KM, GM_EARTH
from meteorfall.orbit import geocentric_speed


def test_state_to_elements_curtis_example_4_3():
    """Curtis (2010), Example 4.3: geocentric state to elements."""
    elements = mf.state_to_elements(np.array([-6045.0, -3490.0, 2500.0]), np.array([-3.457, 6.618, 2.533]), 398600.0)
    assert elements.semi_major_axis_km == pytest.approx(8788.0, rel=1e-3)
    assert elements.eccentricity == pytest.approx(0.1712, abs=1e-4)
    assert math.degrees(elements.inclination_rad) == pytest.approx(153.2, abs=0.05)
    assert math.degrees(elements.raan_rad) == pytest.approx(255.3, abs=0.05)
    assert math.degrees(elements.argument_of_periapsis_rad) == pytest.approx(20.07, abs=0.05)
    assert math.degrees(elements.true_anomaly_rad) == pytest.approx(28.45, abs=0.05)


def test_earth_heliocentric_state(observation, ephemeris):
    """2018-01-17: two weeks after perihelion (0.98329 AU on Jan 3), ~30.28 km/s.

    Two-body estimate of the distance: q + a e (1 - cos M) with M = 13.8 deg
    gives 0.98377 AU, plus up to 3e-5 AU for Earth's offset from the
    Earth-Moon barycentre. The J2000 ecliptic is tilted ~8.5 arcsec from the
    2018 ecliptic, so Earth can be several 1000 km out of the J2000 plane.
    """
    position, velocity = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    assert np.linalg.norm(position) / AU_KM == pytest.approx(0.98377, abs=5e-5)
    assert np.linalg.norm(velocity) == pytest.approx(30.28, abs=0.02)
    assert abs(position[2]) < 1e4  # [km]


def test_sun_is_offset_from_the_barycentre(observation, ephemeris):
    """The Sun-barycentre offset in 2018 is ~0.005 AU and ~10 m/s (R15)."""
    heliocentric, v_helio = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    barycentric, v_bary = ephemeris.state_ssb_ecliptic(observation.epoch_utc)
    assert 0.002 < np.linalg.norm(barycentric - heliocentric) / AU_KM < 0.01
    assert 0.005 < np.linalg.norm(v_bary - v_helio) < 0.02


def test_orbit_is_a_near_ecliptic_apollo(observation, ephemeris):
    elements = mf.orbit_from_entry(observation, ephemeris).as_degrees()
    assert 2.5 < elements["a"] < 3.0
    assert elements["a"] * (1.0 - elements["e"]) < 1.017  # Apollo: q < 1.017 AU
    assert elements["i"] < 2.0


def test_geocentric_speed_removes_earths_potential_at_the_measurement_point(observation):
    """v_g^2 = v^2 - 2 GM / r with r at the start point (83 km), where v was measured (R13)."""
    r_start = float(np.linalg.norm(observation.start_ecef))
    r_end = float(np.linalg.norm(observation.end_ecef))
    v_g = geocentric_speed(15830.0, r_start)
    assert v_g**2 == pytest.approx(15830.0**2 - 2.0 * GM_EARTH / r_start)
    assert v_g - geocentric_speed(15830.0, r_end) == pytest.approx(54.5, abs=0.5)
    escape_speed = np.sqrt(2.0 * GM_EARTH / 6.371e6)
    assert geocentric_speed(escape_speed * (1.0 + 1e-12), 6.371e6) == pytest.approx(0.0, abs=20.0)
