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
        observed = [e.height_m for e in mf.hamburg_2018_calibrated().events]
        assert heights == pytest.approx([h + offset for h in observed], abs=10.0)


def test_mass_and_strength_factors_are_drawn_log_uniformly_and_last(observation, small_body, atmosphere, wind):
    trajectory = mf.hamburg_2018_uncertainty()
    before = run(observation, small_body, atmosphere, wind, mf.FallUncertainty(trajectory=trajectory))
    uncertainty = mf.FallUncertainty(trajectory=trajectory, mass_factor=(0.1, 10.0), strength_factor=(0.5, 2.0))
    results = run(observation, small_body, atmosphere, wind, uncertainty, n_runs=3)
    for old, new in zip(before, results):
        # the earlier draws are untouched: the same trajectory offsets as without the new factors
        assert new.inputs["speed_offset_m_s"] == old.inputs["speed_offset_m_s"]
        assert 0.1 <= new.inputs["mass_factor"] <= 10.0 and 0.5 <= new.inputs["strength_factor"] <= 2.0
        assert new.records[0].start_state[6] == pytest.approx(small_body.mass_kg * new.inputs["mass_factor"])
    rng = np.random.default_rng(1)
    draws = np.log10([mf.simulation._log_uniform(rng, (0.1, 10.0)) for _ in range(4000)])
    assert np.mean(draws < 0) == pytest.approx(0.5, abs=0.03)  # half below the log-centre
    assert np.mean(draws < -0.5) == pytest.approx(0.25, abs=0.03)  # uniform in log


def test_case_reads_mass_and_strength_factors():
    case = mf.load_case("hamburg_2018")
    config = dict(case.config, monte_carlo={"mass_factor": [0.1, 10], "strength_factor": [0.3, 3]})
    uncertainty = mf.Case(name="hamburg_2018", config=config).fall_uncertainty(())
    assert uncertainty.mass_factor == (0.1, 10.0) and uncertainty.strength_factor == (0.3, 3.0)
    assert case.fall_uncertainty(()).mass_factor is None  # not drawn unless asked
