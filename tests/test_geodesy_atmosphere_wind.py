"""Geodesy, atmosphere and wind against analytic values and the MATLAB thesis code."""

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.geodesy import ecef_to_lla, enu_to_ecef_vector, lla_to_ecef


@pytest.mark.parametrize("lat, lon, h", [(42.32, -83.567, 83020.0), (-33.9, 151.2, 0.0), (89.9, 10.0, -50.0)])
def test_geodetic_round_trip(lat, lon, h):
    lat2, lon2, h2 = ecef_to_lla(*lla_to_ecef(lat, lon, h))
    assert lat2 == pytest.approx(lat, abs=1e-10)
    assert lon2 == pytest.approx(lon, abs=1e-10)
    assert h2 == pytest.approx(h, abs=1e-6)


def test_lla_to_ecef_matches_matlab(observation, quick_reference):
    np.testing.assert_allclose(observation.start_ecef, quick_reference["P1"], atol=1e-6)
    np.testing.assert_allclose(observation.end_ecef, quick_reference["P2"], atol=1e-6)


def test_enu_rotation_is_orthonormal():
    columns = [enu_to_ecef_vector(*e, 42.0, -83.0) for e in np.eye(3)]
    np.testing.assert_allclose(np.array(columns) @ np.array(columns).T, np.eye(3), atol=1e-12)


def test_us76_reference_pressures():
    assert mf.us76_pressure(0.0) == pytest.approx(101325.0)
    assert mf.us76_pressure(11000.0, geopotential=True) == pytest.approx(22632.06, rel=1e-5)
    assert mf.us76_pressure(20000.0, geopotential=True) == pytest.approx(5474.89, rel=1e-5)


def test_us76_matches_matlab_atmoscoesa(quick_reference):
    atm = quick_reference["atmosphere"]
    pressure = [mf.us76_pressure(z, geopotential=True) for z in atm.z_coesa]
    np.testing.assert_allclose(pressure, atm.p_coesa, rtol=1e-10)


def test_nrlmsise00_matches_matlab(atmosphere, quick_reference):
    atm = quick_reference["atmosphere"]
    density = [atmosphere.density(h) for h in atm.alt]
    temperature = [atmosphere.temperature_at(h) for h in atm.alt]
    np.testing.assert_allclose(density, atm.rho_end, rtol=1e-5)
    np.testing.assert_allclose(temperature, atm.T_end, atol=1e-2)


def test_wind_profile_matches_matlab(wind, quick_reference):
    ref = quick_reference["wind_profile"]
    np.testing.assert_allclose(wind.altitude_m, ref.z)
    np.testing.assert_allclose(wind.velocity_ecef, np.c_[ref.v_x, ref.v_y, ref.v_z], atol=1e-4)


def test_wind_is_zero_outside_profile(wind):
    assert wind.velocity_at(-1.0) == (0.0, 0.0, 0.0)
    assert wind.velocity_at(30000.0) == (0.0, 0.0, 0.0)
    assert any(abs(c) > 1.0 for c in wind.velocity_at(10000.0))
