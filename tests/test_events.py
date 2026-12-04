"""Event fragmentation model: mass and momentum balance, and the calibrated Hamburg case."""

from dataclasses import replace
import math
import re

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.diagnostics import breakup_table, luminous_end
from meteorfall.fragmentation import BreakupConditions, Fragment, FragmentationEvent, apply_event, power_law_weights
from meteorfall.geodesy import geodetic_height

CONDITIONS = BreakupConditions(air_density=0.04, air_temperature=220.0)
PARENT = Fragment("1", 3.0, np.array([6.4e6, 0.0, 0.0, -9e3, 3e3, 1e3, 100.0]), 5e6)


def total_momentum(fragments):
    return sum(f.state[6] * f.state[3:6] for f in fragments)


@pytest.mark.parametrize("seed", range(5))
def test_event_conserves_mass_and_momentum(seed):
    event = FragmentationEvent(5e6, dust_fraction=(0.4, 0.6), fragment_fraction=(0.05, 0.1), n_fragments=8)
    main, shed = apply_event(PARENT, event, 7e6, CONDITIONS, 3400.0, 0.25, mf.NumpyRandomSource(seed))
    solid = main.state[6] + sum(f.state[6] for f in shed)
    dust = PARENT.state[6] - solid
    assert 0.4 * PARENT.state[6] <= dust <= 0.6 * PARENT.state[6]
    momentum = total_momentum([main, *shed]) + dust * PARENT.state[3:6]
    assert momentum == pytest.approx(PARENT.state[6] * PARENT.state[3:6], rel=1e-12)
    assert len(shed) == 8 and main.strength_pa == 7e6
    assert main.fragment_id == "1[0]" and [f.fragment_id for f in shed] == [f"1[{k}]" for k in range(1, 9)]


def test_terminal_event_leaves_no_main_body():
    event = FragmentationEvent(7e6, dust_fraction=(0.95, 0.95), fragment_fraction=(0.0, 0.0), n_fragments=20, terminal=True)
    main, shed = apply_event(PARENT, event, np.inf, CONDITIONS, 3400.0, 0.25, mf.NumpyRandomSource(1))
    assert main is None
    assert sum(f.state[6] for f in shed) == pytest.approx(5.0)


def test_shed_fragments_are_stronger_than_the_event():
    event = FragmentationEvent(5e6, dust_fraction=(0.5, 0.5), fragment_fraction=(0.1, 0.1), n_fragments=5)
    _, shed = apply_event(PARENT, event, 7e6, CONDITIONS, 3400.0, 0.25, mf.NumpyRandomSource(2))
    for fragment in shed:
        assert fragment.strength_pa == pytest.approx(5e6 * (100.0 / fragment.state[6]) ** 0.25)


def test_power_law_weights():
    weights = power_law_weights(2000, 1.0, mf.NumpyRandomSource(3))
    assert weights.sum() == pytest.approx(1.0)
    # N(>x) ~ 1/x: ten times fewer weights above 100 w_min than above 10 w_min
    ratio = np.sum(weights > 100 * weights.min()) / np.sum(weights > 10 * weights.min())
    assert 0.05 < ratio < 0.2


def test_calibrated_hamburg_fragments_where_brown_et_al_saw_the_flares(observation, atmosphere, wind):
    properties = mf.hamburg_2018_calibrated()
    result = mf.simulate_fall(observation, properties, atmosphere, wind, mf.NumpyRandomSource(4))
    main = [b for b in breakup_table(result, atmosphere) if b.main_body]
    # The observed 48.0, 26.5 and 22.6 km, above the geoid, plus N = -34 m
    assert [b.height_m / 1e3 for b in main] == pytest.approx([47.966, 26.466, 22.566], abs=0.01)
    # The model's pressures at the observed heights match Brown et al.: ~0.3, > 5, > 7 MPa
    assert main[0].dynamic_pressure_pa == pytest.approx(0.3e6, rel=0.15)
    assert main[1].dynamic_pressure_pa > 5e6 and main[2].dynamic_pressure_pa > 6.5e6
    assert not any(re.fullmatch(r"1(\[0\])*", r.fragment_id) for r in result.ground_records)
    budget = result.mass_budget()
    assert 0.3 < budget.ground < 8.0  # Brown et al.: about 1 kg end mass
    assert abs(budget.residual) < 1e-9
    dynamics = mf.FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m)
    assert 18.5e3 < luminous_end(result, dynamics).height_m < 21.0e3  # observed: 19.73 km


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_height_trigger_fires_even_when_the_pressure_is_out_of_reach(observation, properties, atmosphere, wind, solver):
    event = FragmentationEvent(math.inf, (0.5, 0.5), (0.1, 0.1), 3, terminal=True, height_m=30.0e3)
    body = replace(properties, mass_kg=50.0, events=(event,))
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(1), mf.IntegrationSettings(solver=solver))
    first = result.records[0]
    assert first.outcome is mf.Outcome.BREAKUP
    assert geodetic_height(*first.end_state[:3]) == pytest.approx(30.0e3, abs=1.0)


def test_breakup_table_dust_matches_the_mass_budget(observation, atmosphere, wind):
    result = mf.simulate_fall(observation, mf.hamburg_2018_calibrated(), atmosphere, wind, mf.NumpyRandomSource(6))
    table = breakup_table(result, atmosphere)
    assert sum(b.dust_kg for b in table) == pytest.approx(result.mass_budget().dust, rel=1e-12)


def test_thesis_cascade_is_unchanged_without_events(observation, properties, atmosphere, wind):
    """Empty events: the binary cascade of the thesis (ids without brackets)."""
    result = mf.simulate_fall(observation, properties, atmosphere, wind, mf.NumpyRandomSource(5))
    assert all("[" not in r.fragment_id for r in result.records)
    assert result.n_breakups > 50
