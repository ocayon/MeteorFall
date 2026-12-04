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


def test_nrlmsise00_uses_observed_space_weather(observation, atmosphere):
    """January 2018 was near solar minimum (F10.7 ~ 71): a cooler, thinner thermosphere
    than with the F10.7 = 150 defaults the thesis code used."""
    defaults = mf.AtmosphereTable.nrlmsise00(
        observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc, f107=150.0, f107a=150.0, ap=4.0
    )
    assert atmosphere.density(200e3) < 0.7 * defaults.density(200e3)  # 0.60
    assert atmosphere.temperature_at(200e3) < defaults.temperature_at(200e3) - 100.0
    assert atmosphere.density(30e3) == pytest.approx(defaults.density(30e3), rel=0.01)


def test_nrlmsise00_table_is_log_linear_between_nodes(atmosphere):
    h0 = 50e3
    h1 = h0 + atmosphere.dh
    middle = atmosphere.density(h0 + 0.5 * atmosphere.dh)
    assert middle == pytest.approx(np.sqrt(atmosphere.density(h0) * atmosphere.density(h1)), rel=1e-12)


def test_wind_is_zero_outside_profile(wind):
    assert wind.taper_m == 0.0  # the thesis GFS profile stops at 30 km
    assert wind.velocity_at(-1.0) == (0.0, 0.0, 0.0)
    assert wind.velocity_at(30000.0) == (0.0, 0.0, 0.0)
    assert any(abs(c) > 1.0 for c in wind.velocity_at(10000.0))


def test_us76_temperature_and_density():
    assert mf.us76_temperature(0.0) == pytest.approx(288.15)
    assert mf.us76_temperature(11000.0, geopotential=True) == pytest.approx(216.65)
    assert mf.us76_density(0.0) == pytest.approx(1.225, rel=1e-4)
    assert mf.us76_density(10000.0) == pytest.approx(0.41351, rel=1e-4)


def synthetic_subset(east_per_pa: float, omega_pa_s: float) -> mf.GfsWindSubset:
    """GFS-like subset with east wind proportional to pressure and uniform omega."""
    levels = np.array([1000.0, 2000.0, 5000.0, 10000.0, 20000.0, 50000.0, 85000.0, 100000.0])
    vertical_levels = levels[levels >= 10000.0]
    lat, lon = np.array([43.0, 42.0]), np.array([276.0, 277.0])
    east = np.broadcast_to(east_per_pa * levels, (2, 2, levels.size)).copy()
    north = np.zeros_like(east)
    vertical = np.full((2, 2, vertical_levels.size), omega_pa_s)
    return mf.GfsWindSubset(
        lon_deg=lon, lat_deg=lat, pressure_pa=levels, pressure_vertical_pa=vertical_levels,
        east=(east, east), north=(north, north), vertical=(vertical, vertical),
        time_first_s=0.0, time_second_s=21600.0, time_event_s=4109.0,
    )


def test_profile_places_pressure_levels_at_geometric_height():
    profile = mf.profile_from_gfs(synthetic_subset(east_per_pa=1e-3, omega_pa_s=0.0), 42.5, -83.5)
    for z in (2000.0, 10000.0, 25000.0):
        east, north, up = ecef_to_enu_vector(np.array(profile.velocity_at(z)), 42.5, -83.5)
        assert east == pytest.approx(1e-3 * mf.us76_pressure(z), rel=1e-9)
        assert north == pytest.approx(0.0, abs=1e-9)


def test_pressure_velocity_is_converted_to_upward_speed():
    """omega = +1 Pa/s (sinking air) is w = -1 / (rho g): -0.08 m/s at the ground, -0.25 m/s at 10 km."""
    profile = mf.profile_from_gfs(synthetic_subset(east_per_pa=0.0, omega_pa_s=1.0), 42.5, -83.5)
    for z in (500.0, 10000.0):
        _, _, up = ecef_to_enu_vector(np.array(profile.velocity_at(z)), 42.5, -83.5)
        assert up == pytest.approx(-1.0 / (mf.us76_density(z) * 9.80665), rel=1e-9)
    _, _, up_above_100_hpa = ecef_to_enu_vector(np.array(profile.velocity_at(20000.0)), 42.5, -83.5)
    assert up_above_100_hpa == 0.0


def test_sounding_speed_units(tmp_path):
    from meteorfall.wind import profile_from_sounding

    rows = "  850.0   1500    0.0   -1.0     90   4.0    270   20.0\n  500.0   5600  -20.0  -25.0     60   1.0    270   20.0\n"
    knots = tmp_path / "knots.txt"
    knots.write_text("   PRES   HGHT   TEMP   DWPT   RELH   MIXR   DRCT   SKNT\n" + rows)
    metres = tmp_path / "metres.txt"
    metres.write_text("   PRES   HGHT   TEMP   DWPT   RELH   MIXR   DRCT   SPED\n" + rows)
    grid = np.array([0.0, 3000.0])
    assert np.linalg.norm(profile_from_sounding(knots, 0.0, 0.0, grid).velocity_ecef[1]) == pytest.approx(20.0 * 0.514444)
    assert np.linalg.norm(profile_from_sounding(metres, 0.0, 0.0, grid).velocity_ecef[1]) == pytest.approx(20.0)


def test_raised_profile_keeps_its_winds_and_reaches_the_ground():
    import numpy as np

    profile = mf.WindProfile(altitude_m=np.array([0.0, 500.0, 1000.0]),
                             velocity_ecef=np.array([[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]]))
    below = profile.raised(-34.0)  # Hamburg: the geoid is 34 m below the ellipsoid
    assert below.velocity_at(250.0 - 34.0) == pytest.approx(profile.velocity_at(250.0))
    assert below.velocity_at(-100.0) == pytest.approx((1.0, 0.0, 0.0))  # ground below the shifted first level
    above = profile.raised(47.0)
    assert above.velocity_at(10.0) == pytest.approx((1.0, 0.0, 0.0))  # ground below the shifted first level
    assert above.taper_m == profile.taper_m
    assert above.velocity_at(1047.0) == pytest.approx((3.0, 0.0, 0.0))  # top moved up too
    assert above.velocity_at(1047.0 + profile.taper_m) == (0.0, 0.0, 0.0)  # and the taper with it


def test_wind_tapers_to_zero_above_the_top():
    """Issue #40: above the top of the grid the wind falls linearly to zero instead of in one step."""
    profile = mf.WindProfile.uniform(10.0, 0.0, 0.0, 0.0, top_m=30000.0, taper_m=5000.0)
    full = np.array(profile.velocity_at(29999.0))
    assert np.linalg.norm(full) == pytest.approx(10.0)
    assert np.array(profile.velocity_at(30000.0)) == pytest.approx(full)
    assert np.array(profile.velocity_at(30001.0)) == pytest.approx(full * (1.0 - 1.0 / 5000.0))
    assert np.array(profile.velocity_at(32500.0)) == pytest.approx(0.5 * full)
    assert profile.velocity_at(35000.0) == (0.0, 0.0, 0.0)
    assert profile.velocity_at(60000.0) == (0.0, 0.0, 0.0)
    step = mf.WindProfile.uniform(10.0, 0.0, 0.0, 0.0, top_m=30000.0, taper_m=0.0)
    assert step.velocity_at(30000.0) == (0.0, 0.0, 0.0)  # no taper: zero from the top, as in the thesis
    with pytest.raises(ValueError, match="taper_m"):
        mf.WindProfile.uniform(10.0, 0.0, 0.0, 0.0, taper_m=-1.0)


def test_compiled_wind_tapers_as_the_profile(atmosphere):
    """The compiled integrator uses the same taper as WindProfile.velocity_at."""
    from meteorfall.integrator import CompiledFragmentModel, _wind

    profile = mf.WindProfile.uniform(10.0, -4.0, 42.5, -83.5, top_m=30000.0, taper_m=5000.0)
    model = CompiledFragmentModel.build(mf.hamburg_2018_thesis_baseline(), atmosphere, profile, 0.0, 1e-8, 1e-3, 100.0, 1e-3)
    for height in (-10.0, 0.0, 15000.0, 29999.0, 30000.0, 31000.0, 34999.0, 35000.0, 50000.0):
        assert _wind(height, model.params, model.wind) == pytest.approx(profile.velocity_at(height), abs=1e-12)
