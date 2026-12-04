"""Summarise the Hamburg (2018) strewn field and orbit with the current model.

Runs a Monte Carlo set of falls and prints fragment counts and the field
statistics of fragments between 1 g and 110 g next to those of the
recovered meteorites, and the drift of a single unbroken body. Then runs
the comparison at each find (does the model put stones of a similar mass
where meteorites were found?), the orbit Monte Carlo (clones drawn from the
trajectory uncertainty) and
prints the elements next to Brown et al. (2019), with the NEO group, the
belt zone and the Tisserand parameter. Used to record the effect of each
change.

    python scripts/studies/hamburg_summary.py --runs 33 --seed 2020 [--calibrated]
"""

import argparse
from dataclasses import replace
import time

import numpy as np

import meteorfall as mf

def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=int, default=33, help="number of Monte Carlo falls")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed")
    parser.add_argument("--wind", choices=("gfs", "era5"), default="gfs", help="wind source (gfs: as the thesis)")
    parser.add_argument("--calibrated", action="store_true",
                        help="fragmentation events of Brown et al. (2019) instead of the thesis cascade")  # fmt: skip
    parser.add_argument("--clones", type=int, default=10000, help="number of orbit Monte Carlo clones")
    parser.add_argument("--skip-orbit", action="store_true", help="do not compute the orbit")
    return parser.parse_args()


def print_field_table(rows: dict[str, mf.FieldStatistics]) -> None:
    print("| Fragments 1-110 g | n | median along [km] | mean cross [km] | cross spread [km] | along per decade [km] |")
    print("|---|---|---|---|---|---|")
    for name, s in rows.items():
        print(
            f"| {name} | {s.n_fragments} | {s.median_along_km:.3f} | {s.mean_cross_km:.3f} "
            f"| {s.spread_cross_km:.3f} | {s.along_km_per_decade:.3f} |"
        )


def main() -> None:
    args = parse_arguments()
    observation = mf.hamburg_2018()
    properties = mf.hamburg_2018_calibrated() if args.calibrated else mf.hamburg_2018_thesis_baseline()
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    wind = mf.hamburg_2018_winds(args.wind)[0]  # at the fall time
    frame = mf.TrackFrame.from_observation(observation)

    unbroken = replace(properties, strength_pa=1e15, events=())
    single = {}
    for label, profile in (("wind", wind), ("calm", mf.WindProfile.calm())):
        result = mf.simulate_fall(observation, unbroken, atmosphere, profile, mf.NumpyRandomSource(0))
        along, cross = frame.to_track(*result.impact_points.T)
        single[label] = np.array([along[0], cross[0]])
        print(f"Unbroken {properties.mass_kg:.0f} kg body, {label}: along {along[0]:.3f} km, cross {cross[0]:.3f} km, "
              f"{result.impact_masses[0]:.2f} kg, t = {result.impact_times[0]:.1f} s")
    drift = single["wind"] - single["calm"]
    print(f"Wind drift of the unbroken body: along {drift[0]:.3f} km, cross {drift[1]:.3f} km\n")

    start = time.perf_counter()
    results = mf.run_monte_carlo(observation, properties, atmosphere, wind, n_runs=args.runs, seed=args.seed)
    elapsed = time.perf_counter() - start
    summary = mf.MonteCarloSummary.from_results(results, frame)
    print(f"Monte Carlo: {summary.n_runs} runs in {elapsed:.0f} s")
    print(f"  ground fragments per run {summary.ground_fragments_per_run:.1f}, breakups {summary.breakups_per_run:.1f}, "
          f"ground mass {summary.ground_mass_per_run_kg:.2f} kg, largest fragment {summary.largest_fragment_kg:.2f} kg\n")
    recoveries = mf.hamburg_2018_recoveries()
    print_field_table({"model": summary.field, "recovered": mf.recovered_statistics(recoveries, frame)})
    score = mf.FindScore.from_comparisons(mf.compare_finds(results, recoveries, frame))
    print(f"\nAt the {score.n_finds} finds of 1 g or more (model fragments within 250 m): covered "
          f"{100.0 * score.covered_fraction:.0f}%, runs with a hit {100.0 * score.mean_hit_fraction:.0f}%, "
          f"log10(m_find / m_model) median {score.median_log_mass_ratio:+.2f}, "
          f"median |.| {score.median_abs_log_mass_ratio:.2f} decades")

    if not args.skip_orbit:
        print_orbit_table(observation, args.clones, args.seed)


def print_orbit_table(observation: mf.FallObservation, n_clones: int, seed: int) -> None:
    ephemeris = mf.EarthEphemeris.default()
    elements = mf.orbit_from_entry(observation, ephemeris).as_degrees()
    nominal = {**elements, "q": elements["a"] * (1.0 - elements["e"]), "Q": elements["a"] * (1.0 + elements["e"])}
    nominal["T_J"] = mf.tisserand_jupiter(elements["a"], elements["e"], np.radians(elements["i"]))
    reference = mf.hamburg_2018_reference_orbit()
    clones = {
        label: mf.orbit_monte_carlo(observation, mf.hamburg_2018_uncertainty(fit_only), ephemeris, n_clones, seed)
        for label, fit_only in (("best estimate", False), ("fit only", True))
    }
    statistics = {label: samples.statistics() for label, samples in clones.items()}
    print(f"\nOrbit: nominal, and median ± sd of {n_clones} clones for Brown et al.'s two sets of trajectory errors")
    print("| | nominal | clones, best-estimate errors | clones, fit-only errors | Brown et al. 2019 |")
    print("|---|---|---|---|---|")
    for name, (value, sigma) in reference.items():
        cells = [f"{statistics[label][name][0]:.4f} ± {statistics[label][name][1]:.4f}" for label in clones]
        print(f"| {name} | {nominal[name]:.4f} | {' | '.join(cells)} | {value} ± {sigma} |")
    for label, samples in clones.items():
        region = samples.source_region()
        print(f"\n{label}: NEO groups {region.group_fractions}; belt zone of the present a "
              f"{ {k: round(v, 3) for k, v in region.zone_fractions.items()} }; T_J < 3 in "
              f"{100.0 * region.fraction_comet_like:.0f}% of the clones")
    distances = clones["best estimate"].source_region().resonance_distance_au
    print("a minus resonance [AU]: " + ", ".join(f"{name} {d:+.3f}" for name, d in distances.items()))

if __name__ == "__main__":
    main()
