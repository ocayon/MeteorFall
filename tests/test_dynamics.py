"""Equations of motion: wind coupling, conservation checks, events."""

from dataclasses import replace

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.constants import GM_EARTH, OMEGA_EARTH
from meteorfall.dynamics import FragmentDynamics
from meteorfall.fragmentation import Fragment
from meteorfall.geodesy import ecef_to_enu_vector, enu_to_ecef_vector, lla_to_ecef
from meteorfall.simulation import integrate_fragment

LAT, LON = 42.45, -83.86
UNBREAKABLE = 1e15


def drop(properties, atmosphere, wind, velocity_enu, height_m=5000.0, mass_kg=0.01):
    """Integrate a fragment released at ``height_m`` with an ENU velocity."""
    dynamics = FragmentDynamics(replace(properties, strength_pa=UNBREAKABLE), atmosphere, wind, ground_height_m=0.0)
    state = np.concatenate([lla_to_ecef(LAT, LON, height_m), enu_to_ecef_vector(*velocity_enu, LAT, LON), [mass_kg]])
    record = integrate_fragment(Fragment("1", 0.0, state, UNBREAKABLE), dynamics)
    displacement = ecef_to_enu_vector(record.end_state[:3] - state[:3], LAT, LON)
    return record, displacement


def test_fragment_moving_with_the_wind_drifts_with_it(properties, atmosphere):
    """Released at the wind velocity, a fragment keeps it: drift = w * t."""
    wind = mf.WindProfile.uniform(10.0, 0.0, LAT, LON)
    record, displacement = drop(properties, atmosphere, wind, (10.0, 0.0, 0.0))
    assert record.outcome is mf.Outcome.GROUND
    assert displacement[0] == pytest.approx(10.0 * record.end_time_s, rel=0.02)


def test_fragment_released_at_rest_approaches_the_wind_drift(properties, atmosphere):
    wind = mf.WindProfile.uniform(0.0, -15.0, LAT, LON)
    record, displacement = drop(properties, atmosphere, wind, (0.0, 0.0, 0.0))
    assert -15.0 * record.end_time_s < displacement[1] < -0.9 * 15.0 * record.end_time_s


def test_wind_has_no_effect_without_air(properties):
    vacuum = mf.AtmosphereTable(h0=0.0, dh=1e5, log_rho=[-200.0, -200.0, -200.0], temperature=[200.0] * 3)
    still, _ = drop(properties, vacuum, mf.WindProfile.calm(), (100.0, 0.0, -50.0), height_m=3000.0)
    windy, _ = drop(properties, vacuum, mf.WindProfile.uniform(30.0, 30.0, LAT, LON), (100.0, 0.0, -50.0), height_m=3000.0)
    np.testing.assert_allclose(windy.end_state, still.end_state, rtol=0, atol=1e-6)


def test_breakup_criterion_uses_air_relative_speed(properties, atmosphere):
    wind = mf.WindProfile.uniform(20.0, 0.0, LAT, LON)
    dynamics = FragmentDynamics(properties, atmosphere, wind, ground_height_m=0.0)
    state = np.concatenate([lla_to_ecef(LAT, LON, 5000.0), enu_to_ecef_vector(20.0, 0.0, 0.0, LAT, LON), [1.0]])
    assert dynamics.dynamic_pressure(state) == pytest.approx(0.0, abs=1e-9)


def test_body_at_rest_feels_gravity_and_sidereal_centrifugal_acceleration(properties):
    """On the equator, at rest in the Earth-fixed frame and without air: -GM/r^2 + omega^2 r."""
    vacuum = mf.AtmosphereTable(h0=0.0, dh=1e5, log_rho=[-200.0, -200.0, -200.0], temperature=[200.0] * 3)
    dynamics = FragmentDynamics(properties, vacuum, mf.WindProfile.calm(), ground_height_m=0.0)
    r = 6.4e6
    derivative = dynamics.rhs(0.0, [r, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    assert derivative[3] == pytest.approx(-GM_EARTH / r**2 + OMEGA_EARTH**2 * r, rel=1e-12)
    assert OMEGA_EARTH == pytest.approx(2.0 * np.pi / 86164.0905, rel=1e-6)  # sidereal day
