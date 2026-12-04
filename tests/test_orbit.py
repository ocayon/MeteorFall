"""Keplerian elements, ephemeris and orbit determination."""

import math

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.constants import AU_KM, GM_EARTH, OMEGA_EARTH
from meteorfall.orbit import geocentric_radiant, geocentric_speed, zenith_attraction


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


def test_zenith_attraction_limits():
    assert zenith_attraction(15e3, 11e3, 0.0) == 0.0  # radiant at the zenith
    assert zenith_attraction(15e3, 15e3, 1.0) == 0.0  # no gravity
    # Hamburg: v_c 15.7, v_g 11.1 km/s, z_c 23 deg -> ~4 deg (review estimate)
    assert np.degrees(zenith_attraction(15.71e3, 11.10e3, np.radians(22.8))) == pytest.approx(3.97, abs=0.02)


def test_rotation_correction_is_applied_to_the_velocity_vector(observation):
    """v_inertial - v_fixed = omega x r: ~343 m/s eastwards at 42 deg N."""
    radiant = geocentric_radiant(observation)
    v_fixed = -radiant.entry_speed_m_s * radiant.apparent_direction
    v_inertial = -radiant.inertial_speed_m_s * radiant.corrected_direction
    rotation = v_inertial - v_fixed
    expected = OMEGA_EARTH * np.linalg.norm(radiant.position_gcrs_m[:2])
    assert np.linalg.norm(rotation) == pytest.approx(expected, rel=2e-3)
    assert rotation @ radiant.position_gcrs_m == pytest.approx(0.0, abs=1e-3 * np.linalg.norm(rotation) * 6.4e6)


def test_geocentric_radiant_matches_brown_et_al_2019(observation):
    """Brown et al. (2019) Table 3: apparent (72.83 +- 0.34, 27.37 +- 0.30) deg,
    geocentric (74.29 +- 0.39, 24.71 +- 0.36) deg, v_g = 11.1 +- 0.07 km/s."""
    radiant = geocentric_radiant(observation)
    assert radiant.apparent_ra_dec_deg == pytest.approx((72.83, 27.37), abs=0.34)
    assert radiant.geocentric_ra_dec_deg == pytest.approx((74.29, 24.71), abs=0.36)
    assert radiant.geocentric_speed_m_s == pytest.approx(11.1e3, abs=70.0)


def test_orbit_matches_brown_et_al_2019(observation, ephemeris):
    """Within the 1-sigma uncertainties of Brown et al. (2019), who used the same
    analytic reduction (Ceplecha 1987)."""
    elements = mf.orbit_from_entry(observation, ephemeris).as_degrees()
    assert elements["a"] == pytest.approx(2.73, abs=0.05)
    assert elements["e"] == pytest.approx(0.661, abs=0.006)
    assert elements["i"] == pytest.approx(0.604, abs=0.11)
    assert elements["argp"] == pytest.approx(211.65, abs=0.3)
    assert elements["raan"] == pytest.approx(296.421, abs=0.03)
    assert elements["a"] * (1.0 - elements["e"]) == pytest.approx(0.926, abs=0.002)  # perihelion


def test_node_is_at_the_earth(observation, ephemeris):
    """Ceplecha (1987, Eq. 48): the meteoroid is placed at the Earth, so the line of
    nodes passes through the Earth's heliocentric position (ecliptic longitude)."""
    elements = mf.orbit_from_entry(observation, ephemeris)
    earth, _ = ephemeris.state_heliocentric_ecliptic(observation.epoch_utc)
    earth_longitude = math.degrees(math.atan2(earth[1], earth[0])) % 360.0
    node = math.degrees(elements.raan_rad) % 180.0
    # Earth sits 5400 km below the J2000 ecliptic (ecliptic precession since 2000),
    # which moves the node by ~0.2 deg at i = 0.6 deg
    assert node == pytest.approx(earth_longitude % 180.0, abs=0.3)


def test_zero_offsets_keep_the_observation(observation):
    clone = observation.with_offsets()
    assert np.linalg.norm(clone.start_ecef - observation.start_ecef) < 1e-6
    assert clone.entry_speed_m_s == observation.entry_speed_m_s


def test_offsets_turn_the_radiant_about_the_end_point(observation):
    clone = observation.with_offsets(slope_deg=0.3, azimuth_deg=-1.0, speed_m_s=50.0)
    slope, azimuth = observation.radiant_slope_azimuth_deg
    assert clone.radiant_slope_azimuth_deg == pytest.approx((slope + 0.3, azimuth - 1.0), abs=1e-9)
    assert clone.start_height_m == pytest.approx(observation.start_height_m, abs=1e-3)
    assert np.allclose(clone.end_ecef, observation.end_ecef)
    assert clone.entry_speed_m_s == observation.entry_speed_m_s + 50.0


def test_monte_carlo_without_uncertainty_gives_the_nominal_orbit(observation, ephemeris):
    nominal = mf.orbit_from_entry(observation, ephemeris).as_degrees()
    samples = mf.orbit_monte_carlo(observation, mf.TrajectoryUncertainty(0.0, 0.0, 0.0), ephemeris, n_samples=3)
    assert samples.a_au == pytest.approx(nominal["a"], abs=1e-12)
    assert samples.raan_deg == pytest.approx(nominal["raan"], abs=1e-9)


def test_monte_carlo_reproduces_the_uncertainties_of_brown_et_al(observation, ephemeris):
    """Brown et al.'s trajectory errors give their element errors, except T_J (see docs/source_region.md)."""
    statistics = mf.orbit_monte_carlo(observation, mf.hamburg_2018_uncertainty(), ephemeris, n_samples=2000).statistics()
    reference = mf.hamburg_2018_reference_orbit()
    for name in ("a", "e", "i", "argp", "q", "Q"):
        assert statistics[name][1] == pytest.approx(reference[name][1], rel=0.5), name
        assert statistics[name][0] == pytest.approx(reference[name][0], abs=reference[name][1]), name
    assert statistics["T_J"][1] > 5 * reference["T_J"][1]


def test_clone_statistics_are_robust_and_circular():
    from meteorfall.orbit import _robust_statistics

    rng = np.random.default_rng(1)
    values = rng.normal(0.0, 1.0, 10000)
    median, sigma = _robust_statistics(values)
    assert abs(median) < 0.05 and sigma == pytest.approx(1.0, rel=0.05)
    node = np.concatenate([(359.99 + rng.normal(0.0, 0.01, 9985)) % 360.0, np.full(15, 180.0)])  # 15 clones flipped
    median, sigma = _robust_statistics(node, circular=True)
    assert min(median, 360.0 - median) < 0.02 and sigma == pytest.approx(0.01, rel=0.1)
