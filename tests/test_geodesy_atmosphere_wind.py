"""Geodesy, atmosphere and wind."""

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.constants import WGS84_A, WGS84_F
from meteorfall.geodesy import ecef_to_enu_vector, ecef_to_lla, enu_to_ecef_vector, lla_to_ecef


@pytest.mark.parametrize("lat, lon, h", [(42.32, -83.567, 83020.0), (-33.9, 151.2, 0.0), (89.9, 10.0, -50.0)])
def test_geodetic_round_trip(lat, lon, h):
    lat2, lon2, h2 = ecef_to_lla(*lla_to_ecef(lat, lon, h))
    assert lat2 == pytest.approx(lat, abs=1e-10)
    assert lon2 == pytest.approx(lon, abs=1e-10)
    assert h2 == pytest.approx(h, abs=1e-6)


def test_lla_to_ecef_reference_points():
    np.testing.assert_allclose(lla_to_ecef(0.0, 0.0, 0.0), [WGS84_A, 0.0, 0.0], atol=1e-6)
    np.testing.assert_allclose(lla_to_ecef(90.0, 0.0, 0.0), [0.0, 0.0, WGS84_A * (1.0 - WGS84_F)], atol=1e-6)
    np.testing.assert_allclose(lla_to_ecef(0.0, 90.0, 1000.0), [0.0, WGS84_A + 1000.0, 0.0], atol=1e-6)


def test_enu_rotation_is_orthonormal():
    columns = [enu_to_ecef_vector(*e, 42.0, -83.0) for e in np.eye(3)]
    np.testing.assert_allclose(np.array(columns) @ np.array(columns).T, np.eye(3), atol=1e-12)


def test_ecef_to_enu_inverts_enu_to_ecef():
    vector = np.array([3.0, -2.0, 5.0])
    np.testing.assert_allclose(ecef_to_enu_vector(enu_to_ecef_vector(*vector, 42.4, -83.9), 42.4, -83.9), vector)


def test_up_is_along_the_ellipsoid_normal():
    up = enu_to_ecef_vector(0.0, 0.0, 1.0, 42.4, -83.9)
    lat, lon, h = ecef_to_lla(*(lla_to_ecef(42.4, -83.9, 0.0) + 500.0 * up))
    assert (lat, lon, h) == pytest.approx((42.4, -83.9, 500.0), abs=1e-6)


def test_us76_reference_pressures():
    assert mf.us76_pressure(0.0) == pytest.approx(101325.0)
    assert mf.us76_pressure(11000.0, geopotential=True) == pytest.approx(22632.06, rel=1e-5)
    assert mf.us76_pressure(20000.0, geopotential=True) == pytest.approx(5474.89, rel=1e-5)


def test_us76_geometric_height_is_above_geopotential():
    # 20 km geometric is about 19.94 km geopotential: slightly higher pressure
    assert mf.us76_pressure(20000.0) > mf.us76_pressure(20000.0, geopotential=True)
    assert mf.us76_pressure(20000.0) == pytest.approx(5529.3, rel=1e-4)


def test_nrlmsise00_profile_is_plausible(atmosphere):
    heights = np.arange(0.0, 120e3, 1e3)
    density = np.array([atmosphere.density(h) for h in heights])
    assert 1.1 < density[0] < 1.5  # winter night at the ground
    assert np.all(np.diff(density) < 0.0)
    assert density[80] == pytest.approx(1.8e-5, rel=0.3)  # 80 km
    assert 180.0 < atmosphere.temperature_at(80e3) < 230.0


def test_nrlmsise00_table_is_log_linear_between_nodes(atmosphere):
    h0 = 50e3
    h1 = h0 + atmosphere.dh
    middle = atmosphere.density(h0 + 0.5 * atmosphere.dh)
    assert middle == pytest.approx(np.sqrt(atmosphere.density(h0) * atmosphere.density(h1)), rel=1e-12)


def test_wind_is_zero_outside_profile(wind):
    assert wind.velocity_at(-1.0) == (0.0, 0.0, 0.0)
    assert wind.velocity_at(30000.0) == (0.0, 0.0, 0.0)
    assert any(abs(c) > 1.0 for c in wind.velocity_at(10000.0))
