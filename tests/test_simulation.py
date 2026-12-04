"""Fall simulation: fragment tree bookkeeping and mass budget."""

from dataclasses import replace

import pytest

import meteorfall as mf
from meteorfall.dynamics import IntegrationSettings


@pytest.fixture(scope="module")
def small_fall(observation, properties, atmosphere, wind) -> mf.FallResult:
    """A 2 kg body: about a dozen breakups, fast to run."""
    body = replace(properties, mass_kg=2.0, strength_pa=0.5e6)
    return mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(11))


def test_small_fall_breaks_and_lands(small_fall):
    assert small_fall.n_breakups >= 1
    assert len(small_fall.ground_records) >= 1
    assert small_fall.n_random_draws == 4 * small_fall.n_breakups  # masses, azimuth, dispersion C


def test_mass_budget_closes(small_fall):
    budget = small_fall.mass_budget()
    assert budget.initial == pytest.approx(2.0)
    assert budget.ground > 0.0 and budget.vapour > 0.0 and budget.dust > 0.0
    assert budget.airborne == 0.0
    assert budget.residual == pytest.approx(0.0, abs=1e-9)


def test_every_breakup_has_two_children(small_fall):
    ids = {r.fragment_id for r in small_fall.records}
    for record in small_fall.records:
        if record.outcome is mf.Outcome.BREAKUP:
            assert {record.fragment_id + "1", record.fragment_id + "2"} <= ids


def test_fragment_born_below_threshold_is_not_integrated(observation, properties, atmosphere, wind):
    # draws: primary 0.5 m, secondary 0.001 of the rest = 0.25 g of a 1 kg body
    body = replace(properties, mass_kg=1.0)
    draws = [0.0, 0.0005, 0.3] + [0.5] * 3000
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.SequenceRandomSource(draws))
    tiny = next(r for r in result.records if r.fragment_id == "12")
    assert tiny.start_state[6] < 0.25e-3  # parent has ablated a little before breaking
    assert tiny.outcome is mf.Outcome.ABLATED and tiny.n_steps == 0
    assert result.mass_budget().below_threshold >= tiny.start_state[6]


def test_fragment_still_airborne_is_reported(observation, properties, atmosphere, wind):
    body = replace(properties, strength_pa=1e15)
    short_window = IntegrationSettings(max_flight_time_s=5.0)
    with pytest.warns(RuntimeWarning, match="still airborne"):
        result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(0), short_window)
    (record,) = result.records
    assert record.outcome is mf.Outcome.TIMEOUT
    assert result.mass_budget().airborne == pytest.approx(record.end_state[6])
