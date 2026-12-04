"""Screen the CNEOS fireballs of a period for possible meteorite falls; write cases for the candidates.

For each fireball of the CNEOS database (NASA/JPL) in the period: the flags of ``meteorfall.screening``
(located, velocity given, peak at or below 40 km, at or below 25 km/s, over land), the radiant, a mass from the
impact energy, and the orbit with its NEO group and Tisserand parameter. The table is printed and written to
``results/screening/<period>.md``.

Independent observations of the same fireballs (``meteorfall.crosscheck``): the GOES satellites' GLM detections
(NASA bolide site) for every located fireball, and the US NEXRAD weather radars within 300 km of each candidate.
For each candidate, the camera trajectories that match it: the Global Meteor Network's (daily summaries, cached
in ``data/gmn/``) and the UK Meteor Network's (WMPL reports, from its API). ``import_wmpl.py`` turns either into
the case's trajectory; with ``--cases`` a UKMON report is downloaded into the case's folder.

With ``--cases``, each candidate gets ``data/cneos_<date>_<time>/case.json``: the CNEOS trajectory through the
point of peak brightness, assumed errors, and a meteoroid with wide priors (generic stony, the cascade, the mass
0.05 to 2 times the CNEOS mass and the strength 0.1-10 times the default, ``docs/screening.md``). The folder also
gets the GLM light curves (``glm/``) and the radar scans of the dark flight (``radar.json``), if any. Then
``python scripts/analyse.py cneos_<date>_<time>`` fetches the winds and the terrain and gives the strewn field.

    python scripts/screen_fireballs.py --month 2026-11
    python scripts/screen_fireballs.py --from 2010-01-01 --to 2026-12-31 --no-land   # the whole archive, quickly
    python scripts/screen_fireballs.py --month 2020-02 --cases
    python scripts/screen_fireballs.py --from 2010-01-01 --to 2026-12-31 --figure   # docs/figures/fireball_screen.png
"""

import argparse
import calendar
from dataclasses import dataclass, field
from datetime import timedelta
import json
import math
from pathlib import Path
import sys
import urllib.request

import meteorfall as mf
from meteorfall.cases import DATA_DIR
from meteorfall.crosscheck import (
    GMN_MATCH_M, GMN_MATCH_S, RADAR_RANGE_M, GlmBolide, NexradSite, fetch_glm_bolides, fetch_nexrad_sites,
    UkmonEvent, gmn_rows_near, match_gmn, match_glm, match_ukmon, nexrad_scans, nexrad_sites_near,
)
from meteorfall.wmpl import GmnRow
from meteorfall.orbit import orbit_from_entry
from meteorfall.screening import (
    CNEOS_SOURCE, LOW_PEAK_HEIGHT_M, SLOW_SPEED_M_S, CneosFireball, Screening, case_config, fetch_cneos, screen
)
from meteorfall.source_region import neo_group, tisserand_jupiter

RESULTS = Path(__file__).resolve().parents[1] / "results" / "screening"
FIGURE = Path(__file__).resolve().parents[1] / "docs" / "figures" / "fireball_screen.png"
AU_KM = 149_597_870.7
RADAR_BEFORE_MIN = 10  # radar scans from this long before the peak (the weather before the fall) ...
RADAR_AFTER_MIN = 30  # ... to this long after it (small stones take tens of minutes to fall)
KNOWN_FALLS = {
    "cneos_20100228_222450": "Košice",
    "cneos_20130215_032026": "Chelyabinsk",
    "cneos_20180602_164412": "Motopi Pan (2018 LA)",
    "cneos_20180621_011620": "Ozerki",
    "cneos_20190201_181709": "Viñales",
    "cneos_20200228_093034": "Novo Mesto",
}
"""Meteorite falls among the CNEOS records, labelled in the figure."""


def orbit_columns(fireball: CneosFireball, ephemeris) -> str:
    """a, e, i, NEO group and T_J of the fireball's orbit, as table cells ("-" without a velocity)."""
    if fireball.velocity_ecef_m_s is None or not fireball.located:
        return "- | - | - | - | -"
    try:
        elements = orbit_from_entry(fireball.observation(), ephemeris)
    except ValueError:  # speed below the escape speed: within CNEOS's errors, but no heliocentric orbit
        return "- | - | - | below escape speed | -"
    a = elements.semi_major_axis_km / AU_KM
    e, i = elements.eccentricity, elements.inclination_rad
    if e >= 1.0:
        return f"- | {e:.2f} | {math.degrees(i):.1f} | hyperbolic | -"
    return (f"{a:.2f} | {e:.2f} | {math.degrees(i):.1f} | {neo_group(a, e)[0]} | "
            f"{float(tisserand_jupiter(a, e, i)):.2f}")  # fmt: skip


@dataclass
class Checks:
    """Independent observations found for one fireball."""

    glm: list[GlmBolide] = field(default_factory=list)
    radars: list[tuple[NexradSite, float]] = field(default_factory=list)
    gmn: list[tuple[GmnRow, float, float]] | None = None
    """GMN matches with their time difference [s] and distance [m]; None if not searched (or before GMN)."""
    ukmon: list[tuple[UkmonEvent, float, float]] | None = None
    """UKMON matches, likewise; None if not searched."""


def find_checks(screening: Screening, bolides: list[GlmBolide] | None, sites: list[NexradSite] | None,
                gmn: bool = False, ukmon: bool = False) -> Checks:
    """GLM detections of a located fireball; for a candidate the NEXRAD radars within range and, with ``gmn`` and
    ``ukmon``, the matching camera trajectories."""
    fireball = screening.fireball
    if not fireball.located:
        return Checks()
    glm = match_glm(fireball.time_utc, fireball.lat_deg, fireball.lon_deg, bolides) if bolides is not None else []
    radars = nexrad_sites_near(fireball.lat_deg, fireball.lon_deg, sites) if sites and screening.candidate else []
    matches = None
    if gmn and screening.candidate:
        rows = gmn_rows_near(fireball.time_utc)
        if rows is not None:
            matches = match_gmn(fireball.time_utc, fireball.lat_deg, fireball.lon_deg, rows)
    uk = match_ukmon(fireball.time_utc, fireball.lat_deg, fireball.lon_deg) if ukmon and screening.candidate else None
    return Checks(glm, radars, matches, uk)


def gmn_cell(checks: Checks) -> str:
    if checks.gmn is None:
        return "-"
    if not checks.gmn:
        return "none"
    return ", ".join(f"{row.trajectory_id} ({row.peak_magnitude:+.1f} mag, {len(row.stations)} stations)"
                     for row, _, _ in checks.gmn)


def ukmon_cell(checks: Checks) -> str:
    if checks.ukmon is None:
        return "-"
    if not checks.ukmon:
        return "none"
    return ", ".join(f"[{event.orbname}]({event.page_url}) ({event.begin[2]:.0f}-{event.end[2]:.0f} km)"
                     for event, _, _ in checks.ukmon)


def table(screenings: list[Screening], checks: list[Checks], ephemeris) -> list[str]:
    lines = [
        "| Time (UTC) | Lat | Lon | Peak height [km] | Speed [km/s] | Radiant az / el [deg] | Impact energy [kt] "
        "| CNEOS mass [t] | Land | a [AU] | e | i [deg] | Group | T_J | GLM | NEXRAD ≤ 300 km | GMN | UKMON | Flags |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for s, c in zip(screenings, checks, strict=True):
        f = s.fireball
        az, el = f.radiant
        cells = [
            f"{f.time_utc:%Y-%m-%d %H:%M:%S}",
            f"{f.lat_deg:.1f}" if f.located else "-",
            f"{f.lon_deg:.1f}" if f.located else "-",
            f"{f.height_m / 1e3:.1f}" if math.isfinite(f.height_m) else "-",
            f"{f.speed_m_s / 1e3:.1f}" if math.isfinite(f.speed_m_s) else "-",
            f"{az:.0f} / {el:.0f}" if math.isfinite(az) else "-",
            f"{f.impact_energy_kt:g}",
            f"{f.mass_kg / 1e3:.2g}" if math.isfinite(f.mass_kg) else "-",
            f"{100 * s.land:.0f} %" if math.isfinite(s.land) else "-",
            orbit_columns(f, ephemeris),
            c.glm[0].detected_by if c.glm else "-",
            ", ".join(f"{site.icao} ({d / 1e3:.0f} km)" for site, d in c.radars) or "-",
            gmn_cell(c),
            ukmon_cell(c),
            f"**{s.reasons}**" if s.candidate else s.reasons,
        ]
        lines.append("| " + " | ".join(cells) + " |")
    return lines


def write_case(fireball: CneosFireball) -> Path:
    """``data/<label>/case.json`` for a candidate (an existing case is left alone)."""
    path = DATA_DIR / fireball.label / "case.json"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(case_config(fireball), indent=2, ensure_ascii=False) + "\n", encoding="utf-8",
                        newline="\n")  # fmt: skip
    return path


def write_checks(fireball: CneosFireball, checks: Checks) -> list[str]:
    """The GLM light curves (``data/<label>/glm/``) and the radar scans of the dark flight (``radar.json``).

    Returns the lines that describe them for the table's notes.
    """
    folder = DATA_DIR / fireball.label
    notes = []
    for bolide in checks.glm[:1]:
        (folder / "glm").mkdir(parents=True, exist_ok=True)
        for path, url in zip(bolide.light_curves, bolide.light_curve_urls, strict=True):
            target = folder / "glm" / path.rsplit("/", 1)[-1]
            if not target.exists():
                request = urllib.request.Request(url, headers={"User-Agent": "meteorfall"})
                with urllib.request.urlopen(request, timeout=60) as response:
                    target.write_bytes(response.read())
        notes.append(f"GLM light curves ({bolide.detected_by}) in `glm/`")
    if checks.radars:
        start = fireball.time_utc - timedelta(minutes=RADAR_BEFORE_MIN)
        end = fireball.time_utc + timedelta(minutes=RADAR_AFTER_MIN)
        radar = {
            "source": "NEXRAD Level II volume scans (NOAA, unidata-nexrad-level2 on AWS) of the radars within "
            f"{RADAR_RANGE_M / 1e3:.0f} km of the CNEOS peak point, from {RADAR_BEFORE_MIN} min before to "
            f"{RADAR_AFTER_MIN} min after it: the scans before show the weather, those after may show falling stones "
            "(to be checked by a person, docs/screening.md)",
            "radars": [{"icao": site.icao, "name": site.name, "lat_deg": site.lat_deg, "lon_deg": site.lon_deg,
                        "distance_km": round(d / 1e3, 1), "scans": nexrad_scans(site.icao, start, end)}
                       for site, d in checks.radars],  # fmt: skip
        }
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "radar.json").write_text(json.dumps(radar, indent=2) + "\n", encoding="utf-8", newline="\n")
        notes.append(f"{sum(len(r['scans']) for r in radar['radars'])} radar scans in `radar.json`")
    for row, _, _ in (checks.gmn or [])[:1]:
        notes.append(f"a GMN trajectory: `python scripts/import_wmpl.py {Path(row.source).relative_to(DATA_DIR.parent).as_posix()} {folder.name} "
                     f"--gmn-id {row.trajectory_id}` replaces the CNEOS line")
    for event, _, _ in (checks.ukmon or [])[:1]:
        target = folder / f"ukmon_{event.report_url.rsplit('/', 1)[-1]}"
        if not target.exists():
            folder.mkdir(parents=True, exist_ok=True)
            request = urllib.request.Request(event.report_url, headers={"User-Agent": "meteorfall"})
            with urllib.request.urlopen(request, timeout=60) as response:
                target.write_bytes(response.read())
        notes.append(f"a UKMON trajectory (automatic, compare it with the CNEOS line before use): "
                     f"`python scripts/import_wmpl.py {target.relative_to(DATA_DIR.parent).as_posix()} {folder.name}` "
                     "replaces the CNEOS line")
    return notes


def figure(screenings: list[Screening], period: str) -> None:
    """Peak height against speed of the located records with a velocity; the screen's box; known falls."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    shown = [s for s in screenings if s.located and s.has_velocity]
    others = [s for s in shown if not s.candidate]
    candidates = [s for s in shown if s.candidate]
    fig, axes = plt.subplots(figsize=(8.0, 5.2), layout="constrained")
    axes.fill_between([10.0, SLOW_SPEED_M_S / 1e3], 0.0, LOW_PEAK_HEIGHT_M / 1e3, color="#1c7ed6", alpha=0.07, linewidth=0)
    for group, color, label in ((others, "#adb5bd", f"Others ({len(others)}): high, fast or over sea"),
                                (candidates, "#1c7ed6", f"Candidates ({len(candidates)})")):  # fmt: skip
        axes.scatter([s.fireball.speed_m_s / 1e3 for s in group], [s.fireball.height_m / 1e3 for s in group], s=18,
                     color=color, edgecolors="white", linewidths=0.6, label=label, zorder=3)  # fmt: skip
    known = [s for s in shown if s.fireball.label in KNOWN_FALLS]
    axes.scatter([s.fireball.speed_m_s / 1e3 for s in known], [s.fireball.height_m / 1e3 for s in known], s=70,
                 facecolors="none", edgecolors="#212529", linewidths=1.2, label="Known meteorite falls", zorder=4)  # fmt: skip
    for s in known:
        name = KNOWN_FALLS[s.fireball.label]
        if name:
            axes.annotate(name, (s.fireball.speed_m_s / 1e3, s.fireball.height_m / 1e3), xytext=(8, 5),
                          textcoords="offset points", fontsize=8.5, color="#212529")  # fmt: skip
    axes.set_xlim(10.0, 50.0)
    axes.set_ylim(0.0, 80.0)
    axes.set_xlabel("Entry speed [km/s]")
    axes.set_ylabel("Height of peak brightness [km]")
    axes.set_title(f"CNEOS fireballs {period.replace('_', ' to ')}: located, with a velocity ({len(shown)})", loc="left",
                   fontweight="bold")  # fmt: skip
    axes.text(10.5, 41.5, f"screen: peak ≤ {LOW_PEAK_HEIGHT_M / 1e3:.0f} km, ≤ {SLOW_SPEED_M_S / 1e3:.0f} km/s, over land",
              fontsize=8.5, color="#1c7ed6")  # fmt: skip
    axes.grid(alpha=0.3)
    axes.legend(frameon=False, loc="upper right", fontsize=9)
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE, dpi=150)
    print(f"figure: {FIGURE}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--month", help="YYYY-MM")
    parser.add_argument("--from", dest="date_min", help="first date, YYYY-MM-DD")
    parser.add_argument("--to", dest="date_max", help="last date, YYYY-MM-DD")
    parser.add_argument("--no-land", action="store_true", help="skip the land check (no terrain downloads)")
    parser.add_argument("--cases", action="store_true", help="write data/<label>/case.json for each candidate")
    parser.add_argument("--figure", action="store_true", help="draw docs/figures/fireball_screen.png")
    parser.add_argument("--no-glm", action="store_true", help="skip the GLM bolides (a 30 MB download)")
    parser.add_argument("--no-radar", action="store_true", help="skip the NEXRAD radars")
    parser.add_argument("--no-gmn", action="store_true", help="skip the GMN trajectories (daily files, up to 4 MB each)")
    parser.add_argument("--no-ukmon", action="store_true", help="skip the UKMON trajectories")
    args = parser.parse_args()
    if args.month:
        year, month = (int(v) for v in args.month.split("-"))
        date_min, date_max = f"{args.month}-01", f"{args.month}-{calendar.monthrange(year, month)[1]:02d}"
        period = args.month
    elif args.date_min and args.date_max:
        date_min, date_max, period = args.date_min, args.date_max, f"{args.date_min}_{args.date_max}"
    else:
        parser.error("give --month or --from and --to")

    fireballs = fetch_cneos(date_min, f"{date_max}T23:59:59")
    screenings = [screen(f, check_land=not args.no_land) for f in fireballs]
    ephemeris = mf.EarthEphemeris.default()
    candidates = [s for s in screenings if s.candidate]
    bolides = None if args.no_glm else fetch_glm_bolides()
    sites = None if args.no_radar or not candidates else fetch_nexrad_sites()
    checks = [find_checks(s, bolides, sites, gmn=not args.no_gmn, ukmon=not args.no_ukmon) for s in screenings]
    lines = [
        f"# Fireball screen {period}",
        "",
        f"{CNEOS_SOURCE}, {date_min} to {date_max}: {len(fireballs)} fireballs, {len(candidates)} candidates (located, with a "
        f"velocity, peak at or below {LOW_PEAK_HEIGHT_M / 1e3:.0f} km, at or below {SLOW_SPEED_M_S / 1e3:.0f} km/s, "
        "over land).",
        "",
        "- **CNEOS mass:** m = 2E/v² from the impact energy. Below about 1 kt it is 4.5 to 6 times the independent "
        "masses of three falls, so the cases vary it from 0.05 to 2 times (docs/screening.md).",
        "- **Orbit:** analytic, from the CNEOS velocity (no errors given).",
        "- **GLM:** the GOES satellites that detected the same fireball (NASA bolide site, from mid-2017, the Americas "
        "and the Pacific)" + (": not checked." if bolides is None else "."),
        f"- **NEXRAD:** US weather radars within {RADAR_RANGE_M / 1e3:.0f} km of a candidate"
        + (": not checked." if sites is None and candidates else "."),
        f"- **GMN:** Global Meteor Network trajectories of a candidate, beginning within {GMN_MATCH_S:.0f} s of the peak and "
        f"within {GMN_MATCH_M / 1e3:.0f} km of the peak point (daily summaries, from December 2018; '-' before or not "
        "checked)" + (": not checked." if args.no_gmn else ". Few droppers are in them (docs/screening.md)."),
        "- **UKMON:** UK Meteor Network events of a candidate, within the same time and distance (its API; automatic WMPL "
        "solutions, to be checked)" + (": not checked." if args.no_ukmon else "."),
        "",
        *table(screenings, checks, ephemeris),
    ]
    if args.cases:
        lines += ["", "Cases written:", ""]
        for s, c in zip(screenings, checks, strict=True):
            if s.candidate:
                folder = write_case(s.fireball).parent.name
                notes = write_checks(s.fireball, c)
                lines.append(f"- `{folder}`: `python scripts/analyse.py {folder}`" + (f"; {', '.join(notes)}" if notes else ""))
    text = "\n".join(lines) + "\n"
    print(text)
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{period}.md").write_text(text, encoding="utf-8", newline="\n")
    if args.figure:
        figure(screenings, period)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
