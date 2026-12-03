"""Keplerian elements and the thesis orbit determination."""

import math

import numpy as np
import pytest

import meteorfall as mf


def test_state_to_elements_curtis_example_4_3():
    """Curtis (2010), Example 4.3: geocentric state to elements."""
    elements = mf.state_to_elements(np.array([-6045.0, -3490.0, 2500.0]), np.array([-3.457, 6.618, 2.533]), 398600.0)
    assert elements.semi_major_axis_km == pytest.approx(8788.0, rel=1e-3)
    assert elements.eccentricity == pytest.approx(0.1712, abs=1e-4)
    assert math.degrees(elements.inclination_rad) == pytest.approx(153.2, abs=0.05)
    assert math.degrees(elements.raan_rad) == pytest.approx(255.3, abs=0.05)
    assert math.degrees(elements.argument_of_periapsis_rad) == pytest.approx(20.07, abs=0.05)
    assert math.degrees(elements.true_anomaly_rad) == pytest.approx(28.45, abs=0.05)


def test_earth_state_matches_spice(observation, ephemeris, quick_reference):
    position, velocity = ephemeris.state_ssb_ecliptic(observation.epoch_utc)
    np.testing.assert_allclose(position, quick_reference["orbit"].r_earth_ssb_km, atol=0.01)
    np.testing.assert_allclose(velocity, quick_reference["orbit"].v_earth_ssb_kms, atol=1e-7)


def test_thesis_orbit_matches_matlab(observation, ephemeris, quick_reference):
    """Thesis Table 6, 'initial recording' column, as recomputed by the MATLAB code."""
    elements = mf.orbit_from_entry_thesis(observation, ephemeris).as_degrees()
    reference = quick_reference["orbit"]
    assert elements["a"] == pytest.approx(reference.sma, abs=1e-6)
    assert elements["e"] == pytest.approx(reference.ecc, abs=1e-7)
    for key, name in (("i", "inc"), ("raan", "raan"), ("argp", "argp"), ("nu", "nu")):
        assert elements[key] == pytest.approx(getattr(reference, name), abs=1e-5)


def test_thesis_orbit_matches_table_6(observation, ephemeris):
    """Values as printed in thesis Table 6 ('initial recording')."""
    elements = mf.orbit_from_entry_thesis(observation, ephemeris).as_degrees()
    printed = {"a": 2.863, "e": 0.674, "i": 1.41, "raan": 296.041, "argp": 211.037, "nu": 329.286}
    for key, value in printed.items():
        assert elements[key] == pytest.approx(value, abs=1e-3)
