"""Analyse a meteorite fall: strewn field, orbit, origin, figures and a report.

Reads ``data/<fall>/case.json`` (see docs/cases.md for the inputs: the minimum
is the observed trajectory), downloads the ERA5 winds and the terrain it does
not have yet, runs the Monte Carlo and the orbit, and writes a clean folder:

    results/<fall>/report.md         the report, from src/meteorfall/templates/report.md
    results/<fall>/figures/          strewn field on the terrain, atmospheric flight, orbit,
                                     source region, orbit uncertainty, approach animation
    results/<fall>/results.npz       every ground stone of every run, the inputs drawn per run,
                                     the orbit clones
    results/<fall>/summary.json      the key numbers

    python scripts/analyse.py hamburg_2018
    python scripts/analyse.py novo_mesto_2020 --wind sounding
    python scripts/analyse.py hamburg_2018 --quick       # a fast check
"""

import argparse
import shutil
import sys
import time

import meteorfall as mf
from meteorfall.analysis import AnalysisOptions, make_figures, render_report, run_analysis, save_results
from meteorfall.case import RESULTS_DIR


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fall", choices=mf.list_cases(), help="folder under data/")
    parser.add_argument("--runs", type=int, default=1000, help="Monte Carlo falls (default 1000)")
    parser.add_argument("--clones", type=int, default=10000, help="orbit clones (default 10000)")
    parser.add_argument("--wind", choices=("era5", "gfs", "sounding"), default="era5", help="wind source (default era5)")
    parser.add_argument("--no-wind-error", action="store_true", help="take the wind as it is, without its error (issue #4)")
    parser.add_argument("--meteoroid", default=None, help="meteoroid variant of case.json (default: the first)")
    parser.add_argument("--flat", action="store_true", help="flat ground instead of the terrain")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed (default 2020)")
    parser.add_argument("--no-fetch", action="store_true", help="do not download missing ERA5 or terrain data")
    parser.add_argument("--no-animation", action="store_true", help="skip the animation")
    parser.add_argument("--quick", action="store_true", help="4 runs, 1000 clones and a short animation, for a check")
    return parser.parse_args()


def clean(folder) -> None:
    """Empty a results folder so it holds only this analysis (the folder itself may be open elsewhere)."""
    if not folder.exists():
        return
    for path in folder.iterdir():
        try:
            shutil.rmtree(path) if path.is_dir() else path.unlink()
        except OSError as error:
            print(f"  could not remove {path.name}: {error}")


def main() -> None:
    args = parse_arguments()
    case = mf.load_case(args.fall)
    options = AnalysisOptions(
        runs=args.runs, clones=args.clones, wind=args.wind, wind_error=not args.no_wind_error, meteoroid=args.meteoroid, flat=args.flat, seed=args.seed,
        fetch=not args.no_fetch, animation=not args.no_animation, quick=args.quick,
    )  # fmt: skip
    start = time.perf_counter()
    analysis = run_analysis(case, options)

    out_dir = RESULTS_DIR / case.name
    clean(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    figures = make_figures(analysis, out_dir / "figures")
    save_results(analysis, out_dir)
    (out_dir / "report.md").write_text(render_report(analysis, figures), encoding="utf-8")
    print(f"{case.title}: {analysis.mode} in {time.perf_counter() - start:.0f} s -> {out_dir.relative_to(RESULTS_DIR.parent)}")
    for path in sorted(out_dir.rglob("*")):
        if path.is_file():
            print(f"  {path.relative_to(out_dir)}  {path.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")  # fall names such as "Žďár" on a cp1252 console
    main()
