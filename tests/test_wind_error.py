"""Wind error drawn once per Monte Carlo run and applied to the whole profile (issue #4)."""

from dataclasses import replace

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.case import DEFAULT_WIND_ERROR
from meteorfall.geodesy import ecef_to_enu_vector, enu_to_ecef_vector
from meteorfall.release import release_monte_carlo
from meteorfall.wind import WIND_ERROR_KEYS

LAT, LON = 42.45, -83.86


def enu_profile(profile: mf.WindProfile) -> np.ndarray:
    """East, north and up wind at every grid altitude, shape (n, 3)."""
    return np.array([ecef_to_enu_vector(v, LAT, LON) for v in profile.velocity_ecef])


@pytest.fixture
def sheared() -> mf.WindProfile:
    """A wind turning and strengthening with height, with a small vertical wind."""
    altitude = np.arange(0.0, 30001.0, 500.0)
    east = 20.0 * np.sin(altitude / 8000.0)
    north = 5.0 + altitude / 2000.0
    up = 0.01 * np.cos(altitude / 3000.0)
    velocity = np.array([enu_to_ecef_vector(e, n, u, LAT, LON) for e, n, u in zip(east, north, up)])
    return mf.WindProfile(altitude_m=altitude, velocity_ecef=velocity)


def test_no_wind_error_returns_the_same_profile(sheared):
    assert mf.perturbed_wind(sheared, {}, LAT, LON) is sheared
    assert mf.perturbed_wind(sheared, {"wind_index": 1, "mass_factor": 2.0}, LAT, LON) is sheared


def test_speed_factor_scales_the_horizontal_wind_only(sheared):
    nominal = enu_profile(sheared)
    scaled = enu_profile(mf.perturbed_wind(sheared, {"wind_speed_factor": 1.15}, LAT, LON))
    assert scaled[:, :2] == pytest.approx(1.15 * nominal[:, :2], abs=1e-9)
    assert scaled[:, 2] == pytest.approx(nominal[:, 2], abs=1e-12)


def test_direction_offset_turns_the_wind_clockwise(sheared):
    north_wind = mf.WindProfile.uniform(0.0, 10.0, LAT, LON)
    turned = enu_profile(mf.perturbed_wind(north_wind, {"wind_direction_offset_deg": 90.0}, LAT, LON))
    assert turned[0] == pytest.approx([10.0, 0.0, 0.0], abs=1e-9)  # blowing north -> blowing east (veered)
    nominal = enu_profile(sheared)
    small = enu_profile(mf.perturbed_wind(sheared, {"wind_direction_offset_deg": 10.0}, LAT, LON))
    assert np.hypot(*small[:, :2].T) == pytest.approx(np.hypot(*nominal[:, :2].T))  # speed kept
    turn = np.degrees(np.arctan2(small[:, 0], small[:, 1]) - np.arctan2(nominal[:, 0], nominal[:, 1])) % 360.0
    assert turn == pytest.approx(10.0)


def test_one_error_for_the_whole_profile(sheared):
    """The error is correlated over height: the same factor and offset at every level, not a draw per layer."""
    values = {"wind_speed_factor": 0.9, "wind_east_offset_m_s": 1.5, "wind_north_offset_m_s": -0.7}
    nominal = enu_profile(sheared)
    shifted = enu_profile(mf.perturbed_wind(sheared, values, LAT, LON))
    expected = 0.9 * nominal[:, :2] + [1.5, -0.7]
    assert shifted[:, :2] == pytest.approx(expected, abs=1e-9)
    assert shifted[:, 2] == pytest.approx(nominal[:, 2], abs=1e-12)
    perturbed = mf.perturbed_wind(sheared, values, LAT, LON)
    assert np.array_equal(perturbed.altitude_m, sheared.altitude_m)


def test_draw_is_within_the_ranges_and_reproducible():
    error = mf.WindError(speed_factor=(0.85, 1.15), direction_offset_deg=(-10.0, 10.0), offset_m_s=(-2.0, 2.0))
    draws = [error.draw(np.random.default_rng(seed)) for seed in range(200)]
    assert set(draws[0]) == set(WIND_ERROR_KEYS)
    assert all(0.85 <= d["wind_speed_factor"] <= 1.15 and -10 <= d["wind_direction_offset_deg"] <= 10 for d in draws)
    assert all(-2 <= d["wind_east_offset_m_s"] <= 2 and -2 <= d["wind_north_offset_m_s"] <= 2 for d in draws)
    east = np.array([d["wind_east_offset_m_s"] for d in draws])
    north = np.array([d["wind_north_offset_m_s"] for d in draws])
    assert abs(np.corrcoef(east, north)[0, 1]) < 0.2  # drawn separately
    assert error.draw(np.random.default_rng(5)) == error.draw(np.random.default_rng(5))
    assert set(mf.WindError(speed_factor=(0.9, 1.1)).draw(np.random.default_rng(0))) == {"wind_speed_factor"}
    assert mf.WindError().draw(np.random.default_rng(0)) == {}


def run(observation, properties, atmosphere, wind, uncertainty, n_runs=3, seed=7):
    return mf.run_monte_carlo(observation, properties, atmosphere, wind, n_runs, seed=seed, n_workers=1,
                              uncertainty=uncertainty)  # fmt: skip


def test_wind_error_in_the_monte_carlo(observation, atmosphere, wind):
    """Drawn last: the other inputs of each run are the same with and without it; same seed, same result."""
    body = replace(mf.hamburg_2018_calibrated(), mass_kg=2.0)
    base = mf.FallUncertainty(trajectory=mf.hamburg_2018_uncertainty(), event_height_offset_m=(-300.0, 300.0))
    with_error = replace(base, wind_error=mf.WindError(speed_factor=(0.85, 1.15), offset_m_s=(-2.0, 2.0)))
    without = run(observation, body, atmosphere, wind, base)
    first = run(observation, body, atmosphere, wind, with_error)
    again = run(observation, body, atmosphere, wind, with_error)
    for old, new, repeat in zip(without, first, again):
        assert not any(key in old.inputs for key in WIND_ERROR_KEYS)
        assert {k: new.inputs[k] for k in old.inputs} == old.inputs
        assert 0.85 <= new.inputs["wind_speed_factor"] <= 1.15
        assert new.inputs == repeat.inputs and np.array_equal(new.impact_points, repeat.impact_points)
        assert not np.allclose(new.impact_points, old.impact_points)
    assert len({r.inputs["wind_east_offset_m_s"] for r in first}) == len(first)


def test_wind_error_moves_a_stone_by_the_offset(observation, atmosphere):
    """A calm profile with only an east offset of 2 m/s carries a falling stone east."""
    calm = mf.WindProfile.uniform(0.0, 0.0, observation.end_lat_deg, observation.end_lon_deg)
    body = replace(mf.hamburg_2018_calibrated(), mass_kg=0.5, events=())
    error = mf.WindError(offset_m_s=(2.0, 2.0))  # a fixed draw: east and north +2 m/s
    rng = np.random.default_rng(0)
    _, _, shifted, inputs = mf.FallUncertainty(wind_error=error).draw(observation, body, calm, rng)
    assert inputs == {"wind_east_offset_m_s": 2.0, "wind_north_offset_m_s": 2.0}
    enu = ecef_to_enu_vector(np.array(shifted.velocity_at(10000.0)), observation.end_lat_deg, observation.end_lon_deg)
    assert enu == pytest.approx([2.0, 2.0, 0.0], abs=1e-9)


def test_case_wind_error_default_override_and_off():
    case = mf.load_case("kosice_2010")
    assert "wind_error" not in case.config.get("monte_carlo", {})
    default = case.wind_error
    assert default.speed_factor == tuple(DEFAULT_WIND_ERROR["speed_factor"])
    assert default.offset_m_s == tuple(DEFAULT_WIND_ERROR["offset_m_s"]) and default.direction_offset_deg is None
    assert "Moscati" in default.source
    assert case.fall_uncertainty(()).wind_error == default
    assert case.fall_uncertainty((), wind_error=False).wind_error is None

    own = {"speed_factor": [0.9, 1.1], "direction_offset_deg": [-5, 5], "source": "test"}
    config = dict(case.config, monte_carlo=dict(case.config["monte_carlo"], wind_error=own))
    overridden = mf.Case(name=case.name, config=config).wind_error
    assert overridden == mf.WindError(speed_factor=(0.9, 1.1), direction_offset_deg=(-5.0, 5.0), source="test")

    config = dict(case.config, monte_carlo=dict(case.config["monte_carlo"], wind_error=None))
    off = mf.Case(name=case.name, config=config)
    assert off.wind_error is None and off.fall_uncertainty(()).wind_error is None


def test_release_monte_carlo_draws_the_wind_error_on_its_own_stream():
    """Dark flight from a release point: the release offsets and stones are the same with and without the error."""
    case = mf.load_case("novo_mesto_2020")
    points = [replace(p, stones=replace(p.stones, stones_per_run=2)) for p in case.release_points[:1]]
    release = points[0].release
    atmosphere = mf.AtmosphereTable.nrlmsise00(release.lat_deg, release.lon_deg, release.epoch_utc)
    winds = (mf.WindProfile.uniform(10.0, 0.0, release.lat_deg, release.lon_deg),)
    error = mf.WindError(speed_factor=(0.85, 1.15), offset_m_s=(-2.0, 2.0))
    without = release_monte_carlo(points, atmosphere, winds, 2, seed=3, n_workers=1)
    first = release_monte_carlo(points, atmosphere, winds, 2, seed=3, n_workers=1, wind_error=error)
    again = release_monte_carlo(points, atmosphere, winds, 2, seed=3, n_workers=1, wind_error=error)
    for old, new, repeat in zip(without, first, again):
        assert {k: new.inputs[k] for k in old.inputs} == old.inputs
        assert set(new.inputs) - set(old.inputs) == set(WIND_ERROR_KEYS) - {"wind_direction_offset_deg"}
        assert [r.start_state[6] for r in new.records] == [r.start_state[6] for r in old.records]  # same stones
        assert [r.drag_factor for r in new.records] == [r.drag_factor for r in old.records]
        assert not np.allclose(new.impact_points, old.impact_points)  # carried by another wind
        assert np.array_equal(new.impact_points, repeat.impact_points)


def test_analysis_rebuilds_the_wind_of_a_run():
    """Figures re-integrate a run's fragments: they must fly in the wind the run drew, error included."""
    from meteorfall.analysis import _dynamics

    case = mf.load_case("hamburg_2018")
    observation = case.observation
    winds = (mf.WindProfile.uniform(10.0, 0.0, observation.end_lat_deg, observation.end_lon_deg),)
    analysis = type("A", (), {"winds": winds, "mode": "full flight", "case": case,
                              "properties": mf.hamburg_2018_calibrated(), "atmosphere": None, "terrain": None})()  # fmt: skip
    values = {"wind_index": 0, "wind_speed_factor": 1.1, "wind_east_offset_m_s": 1.0, "wind_north_offset_m_s": -1.0}
    run_result = mf.FallResult(inputs=values)
    rebuilt = _dynamics(analysis, run_result).wind
    enu = ecef_to_enu_vector(np.array(rebuilt.velocity_at(5000.0)), observation.end_lat_deg, observation.end_lon_deg)
    assert enu == pytest.approx([12.0, -1.0, 0.0], abs=1e-9)


@pytest.mark.parametrize("taper_m", [0.0, 3000.0])
def test_perturbed_wind_keeps_the_taper_of_the_profile(sheared, taper_m):
    profile = replace(sheared, taper_m=taper_m)
    values = {"wind_speed_factor": 1.1, "wind_direction_offset_deg": 5.0}
    assert mf.perturbed_wind(profile, values, LAT, LON).taper_m == taper_m
