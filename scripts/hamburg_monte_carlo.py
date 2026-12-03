"""Monte Carlo of the Hamburg (2018) fall with the uncertain inputs sampled.

Each run draws:

* the trajectory, turned about its end point within Brown et al.'s errors
  (radiant elevation 0.29 deg, azimuth 1.2 deg, speed 0.05 km/s);
* the wind, from GFS interpolated to a time between 01:08 and 03:00 UT
  (Brown et al. found their radiosonde winds matched the finds best when
  interpolated to 03 UT; when the wind changed is not known);
* a common factor of 0.95-1.05 on the pressures of the fragmentation events;
* for each fragment, a factor of 0.67-1.33 on the drag coefficient K (its
  shape): 0.67 is a sphere, the upper end is an assumption for flatter stones.

The fragmentation is the calibrated event model (``mf.hamburg_2018_calibrated``).
Runs in which the main body does not reach the terminal flare and lands whole
are discarded: the flare was observed, so they contradict the observation.
The script prints the field, the comparison at each find, how much each input
moves the field, and draws the strewn field.

    python scripts/hamburg_monte_carlo.py --runs 1000
"""

import argparse
from dataclasses import replace
from pathlib import Path
import re
import time

import numpy as np

import meteorfall as mf

WIND_TIMES_UT = (4109.0 / 3600.0, 1.5, 2.0, 2.5, 3.0)
OUTPUT_DIR = Path(__file__).resolve().parents[1] / "results" / "figures"


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=int, default=1000, help="number of Monte Carlo falls")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed")
    parser.add_argument("--no-figure", action="store_true", help="do not draw the strewn field")
    return parser.parse_args()


def main_body_landed(result: mf.FallResult) -> bool:
    """True if the main body reached the ground instead of breaking at the terminal event."""
    return any(re.fullmatch(r"1(\[0\])*", r.fragment_id) for r in result.ground_records)


def run_median_along(result: mf.FallResult, frame: mf.TrackFrame, mass_range: mf.MassRange) -> float:
    """Median along-track position of one run's fragments in the mass range [km] (NaN if none)."""
    keep = mass_range.contains(result.impact_masses)
    if not keep.any():
        return float("nan")
    along, _ = frame.to_track(result.impact_points[keep, 0], result.impact_points[keep, 1])
    return float(np.median(along))


def main() -> None:
    args = parse_arguments()
    observation = mf.hamburg_2018()
    properties = mf.hamburg_2018_calibrated()
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    gfs = mf.GfsWindSubset.load(mf.hamburg_2018_data_dir() / "gfs_wind_subset_20180117.npz")
    winds = tuple(
        mf.profile_from_gfs(replace(gfs, time_event_s=hours * 3600.0), observation.end_lat_deg, observation.end_lon_deg)
        for hours in WIND_TIMES_UT
    )
    uncertainty = mf.FallUncertainty(
        trajectory=mf.hamburg_2018_uncertainty(),
        winds=winds,
        event_pressure_factor=(0.95, 1.05),
        fragment_drag_factor=(0.67, 1.33),
    )
    frame = mf.TrackFrame.from_observation(observation)
    recoveries = mf.hamburg_2018_recoveries()

    start = time.perf_counter()
    results = mf.run_monte_carlo(
        observation, properties, atmosphere, winds[0], n_runs=args.runs, seed=args.seed, uncertainty=uncertainty
    )
    print(f"Monte Carlo: {args.runs} runs in {time.perf_counter() - start:.0f} s")
    rejected = [r for r in results if main_body_landed(r)]
    results = [r for r in results if not main_body_landed(r)]
    print(f"  {len(rejected)} runs discarded: the main body did not reach the observed terminal flare")
    summary = mf.MonteCarloSummary.from_results(results, frame)
    field = summary.field
    recovered = mf.recovered_statistics(recoveries, frame)
    print(f"  ground fragments per run {summary.ground_fragments_per_run:.1f}, ground mass {summary.ground_mass_per_run_kg:.2f} kg, "
          f"largest fragment {summary.largest_fragment_kg:.2f} kg")
    print(f"  1-110 g: median along {field.median_along_km:+.2f} km (finds {recovered.median_along_km:+.2f}), "
          f"mean cross {field.mean_cross_km:+.2f} km ({recovered.mean_cross_km:+.2f}), "
          f"cross spread {field.spread_cross_km:.2f} km ({recovered.spread_cross_km:.2f})")

    print("\nAt the finds (model stones within 250 m):")
    print("| Runs | finds | covered | runs with a stone there | median log10(m_find/m_model) | median abs |")
    print("|---|---|---|---|---|---|")
    groups = {"all": results}
    for index, hours in enumerate(WIND_TIMES_UT):
        groups[f"wind {hours:.2f} UT"] = [r for r in results if r.inputs["wind_index"] == index]
    for label, group in groups.items():
        score = mf.FindScore.from_comparisons(mf.compare_finds(group, recoveries, frame))
        print(f"| {label} ({len(group)}) | {score.n_finds} | {100 * score.covered_fraction:.0f}% | {100 * score.mean_hit_fraction:.0f}% "
              f"| {score.median_log_mass_ratio:+.2f} | {score.median_abs_log_mass_ratio:.2f} |")

    medians = np.array([run_median_along(r, frame, mf.MassRange()) for r in results])
    valid = np.isfinite(medians)
    print("\nWhat moves the field: correlation of each run's input with its median along-track position (1-110 g)")
    for name in ("slope_offset_deg", "azimuth_offset_deg", "speed_offset_m_s", "wind_index", "event_pressure_factor"):
        values = np.array([r.inputs[name] for r in results], dtype=float)
        correlation = np.corrcoef(values[valid], medians[valid])[0, 1]
        print(f"  {name:22s} r = {correlation:+.2f}")
    print(f"  run-to-run spread of the median along-track position: {np.std(medians[valid]):.2f} km")

    if not args.no_figure:
        import matplotlib

        matplotlib.use("Agg")
        from meteorfall.plotting import plot_strewn_field

        OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
        figure = plot_strewn_field(results, recoveries, observation, frame, 1e-3, "Recovered, Brown et al. (2019)")
        path = OUTPUT_DIR / "strewn_field_monte_carlo.png"
        figure.savefig(path, dpi=200)
        print(f"\nFigure: {path.relative_to(OUTPUT_DIR.parents[1])}")


if __name__ == "__main__":
    main()
