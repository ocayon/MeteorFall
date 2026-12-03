"""Trajectories against the original MATLAB code (reference/matlab/make_reference.m)."""

from dataclasses import replace

import numpy as np
import pytest

import meteorfall as mf

pytestmark = pytest.mark.matlab_reference


@pytest.mark.parametrize("with_wind, key", [(True, "log_single_wind"), (False, "log_single_nowind")])
def test_single_trajectory_without_fragmentation(observation, properties, atmosphere, wind, quick_reference, with_wind, key):
    unbreakable = replace(properties, strength_pa=1e15)
    profile = wind if with_wind else mf.WindProfile.calm()
    result = mf.simulate_fall(observation, unbreakable, atmosphere, profile, mf.NumpyRandomSource(0))
    (record,) = result.records
    reference = quick_reference[key]
    assert record.outcome is mf.Outcome.GROUND
    assert np.linalg.norm(record.end_state[:3] - reference.ye[:3]) < 1.0
    assert record.end_time_s == pytest.approx(reference.te, abs=0.02)
    assert record.end_state[6] == pytest.approx(reference.ye[6], rel=1e-5)


@pytest.mark.slow
def test_fragmentation_tree_matches_matlab_draw_for_draw(observation, properties, atmosphere, wind, fragmentation_reference):
    """Same rand() sequence -> same fragment tree, masses and impact points."""
    reference = fragmentation_reference
    random = mf.SequenceRandomSource(reference["rand_sequence"])
    result = mf.simulate_fall(observation, properties, atmosphere, wind, random)

    log = np.atleast_1d(reference["frag_log"])
    assert [r.fragment_id for r in result.records] == [str(entry.id) for entry in log]
    assert result.n_breakups == reference["END"].n_frag
    assert result.n_random_draws == reference["n_rand_used"]

    end_positions = np.array([r.end_state[:3] for r in result.records])
    reference_positions = np.array([entry.ye[:3] for entry in log])
    distance = np.linalg.norm(end_positions - reference_positions, axis=1)
    assert np.median(distance) < 1.0
    assert distance.max() < 20.0

    np.testing.assert_allclose(np.sort(result.impact_masses), np.sort(np.atleast_1d(reference["END"].mf)), rtol=1e-3)
