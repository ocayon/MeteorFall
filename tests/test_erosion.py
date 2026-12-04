"""Eroding fragments (issue #2): the event, the dynamics, the mass budget and the light of their grains."""

import importlib.util
import math
from pathlib import Path

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.atmosphere import us76_density, us76_temperature
from meteorfall.case import _event
from meteorfall.dynamics import FragmentDynamics, IntegrationSettings
from meteorfall.fragmentation import BreakupConditions, Fragment, FragmentationEvent, apply_event, split_in_two
from meteorfall.grains import EFFICIENCY_CODES, GrainDistribution, _tau, grain_light
from meteorfall.integrator import CompiledFragmentModel
from meteorfall.lightcurve import luminous_efficiency, model_light_curve

CONDITIONS = BreakupConditions(air_density=0.04, air_temperature=220.0)
PARENT = Fragment("1", 3.0, np.array([6.4e6, 0.0, 0.0, -9e3, 3e3, 1e3, 100.0]), 5e6)
SIGMA, ETA = 5e-9, 1.5e-6  # s^2/m^2: MetSim's main body and its eroding fragment at 55 km (Novo Mesto)
TRACKS = IntegrationSettings(record_tracks=True)


def us76_atmosphere() -> mf.AtmosphereTable:
    heights = np.arange(0.0, 150001.0, 500.0)
    return mf.AtmosphereTable(0.0, 500.0, np.log([us76_density(h) for h in heights]),
                              [us76_temperature(h) for h in heights])  # fmt: skip


@pytest.mark.parametrize("seed", range(3))
def test_eroding_fragments_take_their_share_and_conserve_momentum(seed):
    event = FragmentationEvent(5e6, dust_fraction=(0.1, 0.1), fragment_fraction=(0.05, 0.05), n_fragments=3,
                               eroding_fraction=(0.3, 0.3), n_eroding=2, erosion_coefficient=ETA,
                               eroding_ablation_coefficient=2.5e-8)  # fmt: skip
    main, shed = apply_event(PARENT, event, 7e6, CONDITIONS, 3400.0, 0.25, mf.NumpyRandomSource(seed))
    assert [f.fragment_id for f in shed] == [f"1[{k}]" for k in range(1, 6)]
    plain, eroding = shed[:3], shed[3:]
    assert all(f.erosion_coefficient == 0.0 and f.ablation_coefficient is None for f in plain)
    assert all(f.erosion_coefficient == ETA and f.ablation_coefficient == 2.5e-8 for f in eroding)
    assert [f.state[6] for f in eroding] == pytest.approx([15.0, 15.0])
    assert sum(f.state[6] for f in plain) == pytest.approx(5.0)
    assert main.state[6] == pytest.approx(55.0) and main.erosion_coefficient == 0.0
    momentum = sum(f.state[6] * f.state[3:6] for f in [main, *shed]) + 10.0 * PARENT.state[3:6]
    assert momentum == pytest.approx(PARENT.state[6] * PARENT.state[3:6], rel=1e-12)


def test_an_event_without_erosion_draws_as_before():
    plain = FragmentationEvent(5e6, (0.4, 0.6), (0.05, 0.1), 8)
    explicit = FragmentationEvent(5e6, (0.4, 0.6), (0.05, 0.1), 8, eroding_fraction=(0.0, 0.0), erosion_coefficient=ETA)
    draws = []
    for event in (plain, explicit):
        random = mf.NumpyRandomSource(7)
        main, shed = apply_event(PARENT, event, 7e6, CONDITIONS, 3400.0, 0.25, random)
        draws.append((random.n_drawn, main.state.tolist(), [f.state.tolist() for f in shed]))
    assert draws[0] == draws[1] and draws[0][0] == 2 + 3 * 8  # fractions, weights, azimuth and C per fragment


def test_terminal_event_with_eroding_fragments():
    event = FragmentationEvent(5e6, (0.5, 0.5), (0.0, 0.0), 4, terminal=True, eroding_fraction=(0.2, 0.2),
                               erosion_coefficient=ETA)  # fmt: skip
    main, shed = apply_event(PARENT, event, math.inf, CONDITIONS, 3400.0, 0.25, mf.NumpyRandomSource(1))
    assert main is None and len(shed) == 5
    assert shed[-1].state[6] == pytest.approx(20.0) and shed[-1].erosion_coefficient == ETA
    assert sum(f.state[6] for f in shed[:4]) == pytest.approx(30.0)


def test_children_of_an_eroding_fragment_keep_eroding():
    eroding = Fragment("1[2]", 3.0, PARENT.state, 5e6, erosion_coefficient=ETA, ablation_coefficient=2.5e-8)
    children = split_in_two(eroding, CONDITIONS, 3400.0, 0.25, mf.NumpyRandomSource(0))
    assert all(c.erosion_coefficient == ETA and c.ablation_coefficient == 2.5e-8 for c in children)


def test_event_validation_and_case_keys():
    with pytest.raises(ValueError):
        FragmentationEvent(math.inf, (0.0, 0.0), (0.0, 0.0), 0, eroding_fraction=(0.1, 0.1), n_eroding=0)
    event = _event({"height_m": 55000.0, "dust_fraction": [0.0, 0.0], "fragment_fraction": [0.0, 0.0],
                    "n_fragments": 0, "eroding_fraction": [0.04, 0.04], "n_eroding": 2,
                    "erosion_coefficient": ETA, "eroding_ablation_coefficient": 2.5e-8})  # fmt: skip
    assert event.erodes and event.n_eroding == 2 and event.erosion_coefficient == ETA
    assert event.eroding_ablation_coefficient == 2.5e-8
    assert not _event({"dust_fraction": [0.1, 0.1], "fragment_fraction": [0, 0], "n_fragments": 0}).erodes


def test_an_eroding_fragment_loses_mass_with_sigma_plus_eta():
    model = CompiledFragmentModel.build(mf.MeteoroidProperties(1.0, 0.0046, SIGMA, 3400.0, math.inf, 0.25),
                                        us76_atmosphere(), mf.WindProfile.calm(), 0.0, 1e-8, 1e-8, 3600.0, 1e-3)  # fmt: skip
    state = np.array([[6.371e6 + 50e3], [0.0], [0.0], [-2e4], [0.0], [0.0], [10.0]])
    ablating = model.rates(state)
    eroding = model.rates(state, mass_loss_coefficient=SIGMA + ETA)
    assert eroding[6, 0] == pytest.approx(ablating[6, 0] * (SIGMA + ETA) / SIGMA, rel=1e-12)
    assert eroding[3:6, 0] == pytest.approx(ablating[3:6, 0], rel=1e-12)


def eroding_body(eroding_fraction: float = 0.5, eta: float = ETA) -> mf.MeteoroidProperties:
    """10 kg that splits off an eroding fragment at 60 km and keeps the rest as a plain body."""
    event = FragmentationEvent(math.inf, (0.0, 0.0), (0.0, 0.0), 0, height_m=60e3,
                               eroding_fraction=(eroding_fraction, eroding_fraction), erosion_coefficient=eta)  # fmt: skip
    return mf.MeteoroidProperties(10.0, 0.0046, SIGMA, 3400.0, math.inf, 0.25, events=(event,))


@pytest.mark.parametrize("solver", ["numba", "scipy"])
def test_mass_budget_splits_the_loss_of_eroding_fragments(solver):
    observation = mf.load_case("hamburg_2018").observation
    body = eroding_body()
    settings = IntegrationSettings(solver=solver)
    result = mf.simulate_fall(observation, body, us76_atmosphere(), mf.WindProfile.calm(), mf.NumpyRandomSource(0),
                              settings)  # fmt: skip
    eroding = [r for r in result.records if r.erosion_coefficient > 0.0]
    assert len(eroding) == 1 and eroding[0].ablation_coefficient == SIGMA  # the meteoroid's sigma, resolved
    lost = eroding[0].start_state[6] - eroding[0].end_state[6]
    assert lost > 0.9 * eroding[0].start_state[6]  # eta = 1.5 s^2/km^2 erodes it away in the luminous flight
    budget = result.mass_budget()
    assert budget.eroded == pytest.approx(lost * ETA / (SIGMA + ETA), rel=1e-12)
    assert abs(budget.residual) < 1e-9


def test_both_solvers_fly_an_eroding_fragment_alike():
    observation = mf.load_case("hamburg_2018").observation
    ends = []
    for solver in ("numba", "scipy"):
        result = mf.simulate_fall(observation, eroding_body(eta=2e-7), us76_atmosphere(), mf.WindProfile.calm(),
                                  mf.NumpyRandomSource(0), IntegrationSettings(solver=solver))  # fmt: skip
        ends.append(np.array([r.end_state for r in result.records]))
    assert ends[0][:, :3] == pytest.approx(ends[1][:, :3], abs=1.0)
    assert ends[0][:, 6] == pytest.approx(ends[1][:, 6], rel=1e-5, abs=1e-6)


def test_compiled_efficiency_matches_the_light_curve():
    for model, code in EFFICIENCY_CODES.items():
        for speed in (4e3, 12e3, 25e3, 30e3):
            for mass in (1e-5, 1e-3, 10.0):
                for ratio in (0.1, 1.0, 5.0):
                    expected = float(luminous_efficiency(speed, mass, ratio, model))
                    assert _tau(speed, mass, ratio, code) == pytest.approx(expected, rel=1e-12)


def test_grain_bins():
    masses, weights = GrainDistribution((1e-4, 1e-2), 2.0, n_bins=4).bins()
    assert weights == pytest.approx(np.full(4, 0.25))  # s = 2: the same mass in every decade
    assert masses[0] == pytest.approx(1e-4 * 10**0.25)
    masses, weights = GrainDistribution((1e-4, 1e-2), 1.5, n_bins=4).bins()
    assert weights.sum() == pytest.approx(1.0) and np.all(np.diff(weights) > 0)  # s < 2: mass in large grains
    assert GrainDistribution((1e-3, 1e-3)).bins()[1] == pytest.approx([1.0])


def released_grain_light(height_m: float, distribution=GrainDistribution()) -> tuple[np.ndarray, np.ndarray]:
    """Power of 1 kg of grains released at 20 km/s, 45 deg below the horizontal, at a height."""
    model = CompiledFragmentModel.build(mf.MeteoroidProperties(1.0, 0.0046, SIGMA, 3400.0, math.inf, 0.25),
                                        us76_atmosphere(), mf.WindProfile.calm(), 0.0, 1e-8, 1e-8, 3600.0, 1e-3)  # fmt: skip
    times = np.arange(0.0, 30.0, 0.001)
    release = np.array([[0.1, 1.0, 2e4, height_m, math.sqrt(0.5), SIGMA]])
    return times, grain_light(release, times, distribution, 0.0046, 3400.0, model.params, model.log_rho,
                              "borovicka2020", None, 3000.0)  # fmt: skip


@pytest.mark.parametrize("height_m", [70e3, 35e3])
def test_grains_radiate_tau_times_their_kinetic_energy(height_m):
    times, power = released_grain_light(height_m)
    assert np.all(power[times < 0.1 - 0.001] == 0.0)  # light shared with the cell before the release
    radiated = power.sum() * 0.001
    kinetic = 0.5 * 2e4**2
    grain = GrainDistribution().mass_range_kg
    tau_high = luminous_efficiency(2e4, grain[1])
    tau_low = min(luminous_efficiency(v, grain[0]) for v in np.linspace(3e3, 2e4, 50))
    assert tau_low * (kinetic - 0.5 * 3e3**2) < radiated < tau_high * kinetic


def test_grains_shed_high_up_glow_for_longer():
    durations = []
    for height_m in (70e3, 35e3):
        times, power = released_grain_light(height_m)
        energy = np.cumsum(power)
        durations.append(times[np.searchsorted(energy, 0.9 * energy[-1])] - 0.1)
    assert durations[0] > 1.0 > 0.2 > durations[1]


def test_eroded_light_comes_from_the_grains_not_the_fragment():
    """Half the body erodes at 60 km: every model of the grains' light radiates the same order of energy, and the
    fragment itself radiates only its ablated share."""
    observation = mf.load_case("hamburg_2018").observation
    atmosphere = us76_atmosphere()
    wind = mf.WindProfile.calm()
    body = eroding_body()
    result = mf.simulate_fall(observation, body, atmosphere, wind, mf.NumpyRandomSource(0), TRACKS)
    dynamics = FragmentDynamics(body, atmosphere, wind, observation.ground_height_m, TRACKS)
    eroded = result.mass_budget().eroded
    speed = observation.entry_speed_m_s
    energies = {}
    for grains in ("flare", "flight"):
        curve = model_light_curve(result, dynamics, atmosphere, time_step_s=0.002, grains=grains)
        energies[grains] = float(np.sum(curve.dust_w) * 0.002)
    flare_expected = luminous_efficiency(speed, 1e-3) * 0.5 * eroded * speed**2
    assert energies["flare"] == pytest.approx(flare_expected, rel=0.03)  # all shed near the entry speed
    assert 0.5 < energies["flight"] / energies["flare"] < 1.2
    # without erosion, the same fragment would radiate its whole mass loss itself
    curve = model_light_curve(result, dynamics, atmosphere, time_step_s=0.002)
    record = next(r for r in result.records if r.erosion_coefficient > 0.0)
    inside = (curve.time_s >= record.start_time_s) & (curve.time_s <= record.luminous_until_s)
    fragment_energy = float(np.sum(curve.bodies_w[inside]) * 0.002)
    assert fragment_energy < 0.2 * energies["flare"]


def _novo_mesto_study():
    path = Path(__file__).resolve().parents[1] / "scripts" / "studies" / "novo_mesto_light_curve.py"
    spec = importlib.util.spec_from_file_location("novo_mesto_light_curve", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_novo_mesto_eroding_fragments_reproduce_metsim_above_40_km():
    """MetSim's own events, with its eroding fragments and flying grains, give MetSim's light curve above 40 km,
    where releasing the dust at once made flares up to 4 mag too bright."""
    study = _novo_mesto_study()
    case = mf.load_case("novo_mesto_2020")
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    wind = case.winds("era5")[0]
    metsim_h, metsim_m = study.metsim_light_curve()
    heights = np.arange(41.0, 70.0, 0.25)
    reference = np.interp(heights, metsim_h[::-1], metsim_m[::-1])
    deviation = {}
    for eroding, grains in ((False, "flare"), (True, "flight")):
        meteoroid = study.metsim_meteoroid(eroding)
        result = mf.simulate_fall(observation, meteoroid, atmosphere, wind, mf.NumpyRandomSource(1), TRACKS)
        dynamics = FragmentDynamics(meteoroid, atmosphere, wind, observation.ground_height_m, TRACKS)
        curve = model_light_curve(result, dynamics, atmosphere, grains=grains)
        order = np.argsort(curve.height_m)
        model = np.interp(heights * 1e3, curve.height_m[order], curve.magnitude[order])
        deviation[eroding] = np.abs(model - reference)
    assert np.mean(deviation[True]) < 0.25 and np.max(deviation[True]) < 1.0
    assert np.mean(deviation[False]) > 3.0 * np.mean(deviation[True])
