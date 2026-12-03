"""Inputs drawn for each Monte Carlo run (FallUncertainty) and per-fragment drag factors."""

from dataclasses import replace

import numpy as np
import pytest

import meteorfall as mf


def run(observation, properties, atmosphere, wind, uncertainty, n_runs=3):
    return mf.run_monte_carlo(observation, properties, atmosphere, wind, n_runs, seed=7, n_workers=1, uncertainty=uncertainty)


@pytest.fixture
def small_body(properties):
    return replace(properties, mass_kg=2.0, strength_pa=0.5e6)


def test_empty_uncertainty_changes_nothing(observation, small_body, atmosphere, wind):
    nominal = run(observation, small_body, atmosphere, wind, None)
    empty = run(observation, small_body, atmosphere, wind, mf.FallUncertainty())
    for a, b in zip(nominal, empty):
        assert np.array_equal(a.impact_points, b.impact_points)
        assert b.inputs == {}


def test_trajectory_offsets_are_drawn_and_recorded(observation, small_body, atmosphere, wind):
    uncertainty = mf.FallUncertainty(trajectory=mf.hamburg_2018_uncertainty())
    results = run(observation, small_body, atmosphere, wind, uncertainty)
    speeds = [r.inputs["speed_offset_m_s"] for r in results]
    assert len(set(speeds)) == len(results)
    for result in results:
        start_speed = np.linalg.norm(result.records[0].start_state[3:6])
        assert start_speed == pytest.approx(observation.entry_speed_m_s + result.inputs["speed_offset_m_s"])


def test_wind_scenarios_and_event_factor(observation, atmosphere, wind):
    uncertainty = mf.FallUncertainty(winds=(mf.WindProfile.calm(), wind), event_pressure_factor=(0.9, 1.1))
    results = run(observation, mf.hamburg_2018_calibrated(), atmosphere, wind, uncertainty, n_runs=4)
    for result in results:
        assert result.inputs["wind_index"] in (0, 1)
        assert 0.9 <= result.inputs["event_pressure_factor"] <= 1.1


def test_fragment_drag_factor_changes_only_the_fragments(observation, atmosphere, wind):
    """Same draws, different K for the shed fragments: the main body flies the same, the fragments land elsewhere.

    The calibrated event case is used because its shed fragments do not break again
    (a different K would change a cascade, which is physics, not a test failure)."""
    body = mf.hamburg_2018_calibrated()
    low = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(3), drag_factor_range=(1.0, 1.0))
    high = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(3), drag_factor_range=(1.5, 1.5))
    assert [r.fragment_id for r in low.records] == [r.fragment_id for r in high.records]
    main = [i for i, r in enumerate(low.records) if r.fragment_id in ("1", "1[0]", "1[0][0]")]
    for i in main:
        assert np.array_equal(low.records[i].end_state, high.records[i].end_state)
    assert not np.allclose(low.impact_points, high.impact_points)


def test_drag_factor_is_the_same_in_both_solvers(observation, small_body, atmosphere, wind):
    settings = mf.IntegrationSettings(solver="scipy")
    compiled = mf.simulate_fall(observation, small_body, atmosphere, wind, mf.NumpyRandomSource(4), drag_factor_range=(0.7, 1.3))
    reference = mf.simulate_fall(
        observation, small_body, atmosphere, wind, mf.NumpyRandomSource(4), settings, drag_factor_range=(0.7, 1.3)
    )
    assert [r.fragment_id for r in compiled.records] == [r.fragment_id for r in reference.records]
    for a, b in zip(compiled.records, reference.records):
        assert np.linalg.norm(a.end_state[:3] - b.end_state[:3]) < 0.1  # [m]


def test_event_height_offset_moves_the_observed_events(observation, atmosphere, wind):
    from meteorfall.diagnostics import breakup_table

    uncertainty = mf.FallUncertainty(event_height_offset_m=(-300.0, 300.0))
    results = run(observation, mf.hamburg_2018_calibrated(), atmosphere, wind, uncertainty, n_runs=3)
    for result in results:
        offset = result.inputs["event_height_offset_m"]
        assert -300.0 <= offset <= 300.0
        heights = [b.height_m for b in breakup_table(result, atmosphere) if b.main_body]
        assert heights == pytest.approx([48.0e3 + offset, 26.5e3 + offset, 22.6e3 + offset], abs=10.0)
