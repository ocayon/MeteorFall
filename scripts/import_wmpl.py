"""Start or update a fall from a WMPL trajectory report or a GMN trajectory summary.

Reads the begin and end points, the radiant, the initial speed with their errors and WMPL's orbit from a
``*_report.txt`` of WMPL's trajectory solver, or from one row of a Global Meteor Network trajectory summary
(``traj_summary_*.txt``, with ``--gmn-id``), and writes them into ``data/<fall>/case.json``
(``observation``, ``trajectory_uncertainty``, ``reference_orbit``). A new fall gets a minimal case; an
existing one keeps everything else (meteoroid, release points, finds, wind times). The report, or the header
and row of the summary, is copied into the folder as its source.

    python scripts/import_wmpl.py path/to/20200228_093032_report.txt my_fall_2020 --title "My fall (Country) 2020"
    python scripts/import_wmpl.py traj_summary_monthly_202611.txt gmn_20261114 --gmn-id 20261114002748_QGcmG
    python scripts/analyse.py my_fall_2020
"""

import argparse
import json
from pathlib import Path
import shutil
import sys

from meteorfall.cases import DATA_DIR
from meteorfall.wmpl import case_entries, gmn_summary_excerpt, on_ellipsoid, read_gmn_summary, read_wmpl_report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("report", type=Path, help="WMPL *_report.txt, or a GMN traj_summary_*.txt with --gmn-id")
    parser.add_argument("fall", help="folder name under data/, e.g. novo_mesto_2020")
    parser.add_argument("--gmn-id", help="unique trajectory identifier of a row of a GMN summary (its first column)")
    parser.add_argument("--title", help="title of a new fall (default: the folder name)")
    parser.add_argument("--ground-height", type=float, default=0.0,
                        help="flat ground height [m above the WGS84 ellipsoid] used only where there is no terrain (default 0)")  # fmt: skip
    args = parser.parse_args()

    report = read_gmn_summary(args.report, args.gmn_id) if args.gmn_id else read_wmpl_report(args.report)
    if report.height_datum != "WGS84":
        report = on_ellipsoid(report)  # GeographicLib's GeoidEval: needs the network
        print("heights: EGM96 + geoid height N = {:+.2f} m (begin), {:+.2f} m (end) -> WGS84".format(*report.geoid_heights_m))
    folder = DATA_DIR / args.fall
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "case.json"
    config = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {"title": args.title or args.fall}
    new = case_entries(report, ground_height_m=args.ground_height)
    if path.exists() and "ground_height_m" in config.get("observation", {}):
        new["observation"]["ground_height_m"] = config["observation"]["ground_height_m"]
    for key, entry in new.items():
        print(f"{'updated' if key in config else 'added'}: {key}")
        config[key] = entry
    config.setdefault("wind", {"times_utc": [report.reference_time_utc.isoformat()]})
    path.write_text(json.dumps(config, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    if args.gmn_id:
        excerpt = folder / f"gmn_{args.gmn_id}.txt"
        excerpt.write_text(gmn_summary_excerpt(args.report, args.gmn_id), encoding="utf-8", newline="\n")
    elif args.report.resolve() != (folder / args.report.name).resolve():
        shutil.copyfile(args.report, folder / args.report.name)
    lat, lon, height = report.end
    print(f"{path}: trajectory {report.begin[2] / 1e3:.1f} -> {height / 1e3:.1f} km, end {lat:.4f} N {lon:.4f} E, "
          f"{report.initial_speed_m_s[0] / 1e3:.2f} km/s, radiant az {report.azimuth_deg[0]:.2f} el {report.elevation_deg[0]:.2f} deg")
    print(f"Next: add finds, a meteoroid or release points if known (docs/cases.md), then python scripts/analyse.py {args.fall}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
