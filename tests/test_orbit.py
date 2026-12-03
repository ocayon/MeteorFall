"""Keplerian elements, ephemeris and orbit determination."""

import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.constants import AU_KM


def test_state_to_elements_curtis_example_4_3():
    """Curtis (2010), Example 4.3: geocentric state to elements."""
    elements = mf.state_to_elements(np.array([-6045.0, -3490.0, 2500.0]), np.array([-3.457, 6.618, 2.533]), 398600.0)
    assert elements.semi_major_axis_km == pytest.approx(8788.0, rel=1e-3)
    assert elements.eccentricity == pytest.approx(0.1712, abs=1e-4)
    assert math.degrees(elements.inclination_rad) == pytest.approx(153.2, abs=0.05)
    assert math.degrees(elements.raan_rad) == pytest.approx(255.3, abs=0.05)
    assert math.degrees(elements.argument_of_periapsis_rad) == pytest.approx(20.07, abs=0.05)
    assert math.degrees(elements.true_anomaly_rad) == pytest.approx(28.45, abs=0.05)


def test_earth_state_is_plausible(observation, ephemeris):
    """Mid-January: Earth near perihelion, ~0.98 AU and ~30.3 km/s from the barycentre."""
    position, velocity = ephemeris.state_ssb_ecliptic(observation.epoch_utc)
    assert np.linalg.norm(position) / AU_KM == pytest.approx(0.985, abs=0.01)
    assert np.linalg.norm(velocity) == pytest.approx(30.27, abs=0.1)
    assert abs(position[2]) < 5e4  # near the ecliptic plane [km]


def test_orbit_is_a_near_ecliptic_apollo(observation, ephemeris):
    elements = mf.orbit_from_entry(observation, ephemeris).as_degrees()
    assert 2.5 < elements["a"] < 3.0
    assert elements["a"] * (1.0 - elements["e"]) < 1.017  # Apollo: q < 1.017 AU
    assert elements["i"] < 2.0
