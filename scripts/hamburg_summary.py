"""Summarise the Hamburg (2018) strewn field and orbit with the current model.

Runs a Monte Carlo set of falls and prints fragment counts and the field
statistics of fragments between 1 g and 110 g next to those of the
recovered meteorites, the drift of a single unbroken body, and the orbit
next to Brown et al. (2019). Used to record the effect of each change.

    python scripts/hamburg_summary.py --runs 33 --seed 2020
"""

import argparse
from dataclasses import replace
import time

import numpy as np

import meteorfall as mf

BROWN_2019_ORBIT = {"a": 2.73, "e": 0.661, "i": 0.604, "raan": 296.421, "argp": 211.65}


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=int, default=33, help="number of Monte Carlo falls")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed")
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
    properties = mf.hamburg_2018_thesis_baseline()
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    gfs = mf.GfsWindSubset.load(mf.hamburg_2018_data_dir() / "gfs_wind_subset_20180117.npz")
    wind = mf.profile_from_gfs(gfs, observation.end_lat_deg, observation.end_lon_deg)
    frame = mf.TrackFrame.from_observation(observation)

    unbroken = replace(properties, strength_pa=1e15)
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
    print_field_table({"model": summary.field, "recovered": mf.recovered_statistics(mf.hamburg_2018_recoveries(), frame)})

    if not args.skip_orbit:
        elements = mf.orbit_from_entry(observation, mf.EarthEphemeris.default()).as_degrees()
        print("\n| Orbit | a [AU] | e | i [deg] | raan [deg] | argp [deg] |")
        print("|---|---|---|---|---|---|")
        print("| model | " + " | ".join(f"{elements[k]:.4f}" for k in BROWN_2019_ORBIT) + " |")
        print("| Brown et al. 2019 | " + " | ".join(f"{v}" for v in BROWN_2019_ORBIT.values()) + " |")


if __name__ == "__main__":
    main()
