"""Monte Carlo of a meteorite fall in data/<fall>/, compared with its finds.

Each run draws the inputs of the fall's ``case.json`` (``Case.fall_uncertainty``):
the trajectory within its errors, one wind scenario, the heights or pressures
of the fragmentation events, and the shape (drag) of every fragment. Stones
land on the fall's terrain when ``terrain.npz`` is present.

Writes ``results/<fall>/summary.md`` and ``results/<fall>/strewn_field_monte_carlo.png``.

    python scripts/run_case.py hamburg_2018 --runs 1000
    python scripts/run_case.py hamburg_2018 --wind gfs --meteoroid thesis --flat
"""

import argparse
import time

import numpy as np

import meteorfall as mf
from meteorfall.diagnostics import is_main_body


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fall", choices=mf.list_cases(), help="folder name under data/")
    parser.add_argument("--runs", type=int, default=1000, help="number of Monte Carlo falls (default 1000)")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed")
    parser.add_argument("--wind", choices=("era5", "gfs", "sounding"), default="era5", help="wind source")
    parser.add_argument("--meteoroid", default=None, help="meteoroid variant of case.json (default: the first)")
    parser.add_argument("--flat", action="store_true", help="flat ground instead of the terrain")
    parser.add_argument("--no-figure", action="store_true", help="do not draw the strewn field")
    return parser.parse_args()


def run_median_along(result: mf.FallResult, frame: mf.TrackFrame, mass_range: mf.MassRange) -> float:
    """Median along-track position of one run's fragments in the mass range [km] (NaN if none)."""
    keep = mass_range.contains(result.impact_masses)
    if not keep.any():
        return float("nan")
    along, _ = frame.to_track(result.impact_points[keep, 0], result.impact_points[keep, 1])
    return float(np.median(along))


def main() -> None:
    args = parse_arguments()
    case = mf.load_case(args.fall)
    if not case.meteoroid_variants:
        raise SystemExit(f"{case.title} has no meteoroid model in its case.json; see its own scripts (e.g. novo_mesto_dark_flight.py)")
    observation = case.observation
    properties = case.meteoroid(args.meteoroid)
    variant = args.meteoroid or case.meteoroid_variants[0]
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    winds = case.winds(args.wind)
    terrain = None if args.flat else case.terrain
    frame = mf.TrackFrame.from_observation(observation)
    recoveries = case.recoveries
    ground = "terrain" if terrain is not None else f"flat ground at {observation.ground_height_m:.0f} m"
    configuration = f"meteoroid '{variant}', {args.wind.upper()} wind, {ground}, sampled inputs"

    start = time.perf_counter()
    results = mf.run_monte_carlo(
        observation, properties, atmosphere, winds[0], n_runs=args.runs, seed=args.seed,
        uncertainty=case.fall_uncertainty(winds), terrain=terrain,
    )  # fmt: skip
    lines = [f"# {case.title}: Monte Carlo", "", f"{args.runs} runs ({configuration}), seed {args.seed}, "
             f"{time.perf_counter() - start:.0f} s.", ""]  # fmt: skip
    landed = sum(any(is_main_body(r) for r in result.ground_records) for result in results)
    if landed:
        lines += [f"**Warning:** in {landed} runs the main body reached the ground without its terminal fragmentation.", ""]
    summary = mf.MonteCarloSummary.from_results(results, frame)
    field = summary.field
    found = mf.recovered_statistics(recoveries, frame)
    lines += [
        "| | Model | Finds |",
        "|---|---|---|",
        f"| Ground fragments per run | {summary.ground_fragments_per_run:.1f} | {len(recoveries)} found |",
        f"| Ground mass per run [kg] | {summary.ground_mass_per_run_kg:.2f} | {sum(f.mass_kg for f in recoveries):.3f} found |",
        f"| Largest fragment [kg] | {summary.largest_fragment_kg:.2f} | {max(f.mass_kg for f in recoveries):.3f} |",
        f"| Median along-track, 1-110 g [km] | {field.median_along_km:+.2f} | {found.median_along_km:+.2f} |",
        f"| Mean cross-track [km] | {field.mean_cross_km:+.2f} | {found.mean_cross_km:+.2f} |",
        f"| Cross-track spread [km] | {field.spread_cross_km:.2f} | {found.spread_cross_km:.2f} |",
        "",
        "At the finds (model stones within 250 m of each find of 1 g or more):",
        "",
        "| Runs | Finds | Covered | Runs with a stone there | Median log10(m_find / m_model) | Median abs |",
        "|---|---|---|---|---|---|",
    ]
    groups = {"all": results}
    if len(winds) > 1:
        for index, epoch in enumerate(case.wind_times_utc):
            groups[f"wind {epoch:%H:%M} UTC"] = [r for r in results if r.inputs.get("wind_index") == index]
    for label, group in groups.items():
        score = mf.FindScore.from_comparisons(mf.compare_finds(group, recoveries, frame))
        lines.append(f"| {label} ({len(group)}) | {score.n_finds} | {100 * score.covered_fraction:.0f} % | "
                     f"{100 * score.mean_hit_fraction:.0f} % | {score.median_log_mass_ratio:+.2f} | {score.median_abs_log_mass_ratio:.2f} |")  # fmt: skip

    medians = np.array([run_median_along(r, frame, mf.MassRange()) for r in results])
    valid = np.isfinite(medians)
    lines += ["", "What moves the field (correlation of each run's input with its median along-track position, 1-110 g):", ""]
    for name in sorted({key for r in results for key in r.inputs}):
        values = np.array([r.inputs[name] for r in results], dtype=float)
        if np.ptp(values[valid]) > 0:
            lines.append(f"- {name}: r = {np.corrcoef(values[valid], medians[valid])[0, 1]:+.2f}")
    lines.append(f"- run-to-run spread of the median along-track position: {np.std(medians[valid]):.2f} km")

    text = "\n".join(lines) + "\n"
    print(text)
    (case.results_dir / "summary.md").write_text(text, encoding="utf-8")
    if not args.no_figure:
        import matplotlib

        matplotlib.use("Agg")
        from meteorfall.plotting import plot_strewn_field

        figure = plot_strewn_field(results, recoveries, observation, frame, 1e-3, "Recovered meteorites", note=configuration)
        figure.savefig(case.results_dir / "strewn_field_monte_carlo.png", dpi=200)
    print(f"Written to {case.results_dir.relative_to(mf.case.RESULTS_DIR.parent)}")


if __name__ == "__main__":
    main()
