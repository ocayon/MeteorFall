"""Screen the CNEOS fireballs of a period for possible meteorite falls; write cases for the candidates.

For each fireball of the CNEOS database (NASA/JPL) in the period: the flags of ``meteorfall.screening``
(located, velocity given, peak at or below 40 km, at or below 25 km/s, over land), the radiant, a mass from the
impact energy, and the orbit with its NEO group and Tisserand parameter. The table is printed and written to
``results/screening/<period>.md``.

With ``--cases``, each candidate gets ``data/cneos_<date>_<time>/case.json``: the CNEOS trajectory through the
point of peak brightness, assumed errors, and a meteoroid with wide priors (generic stony, the cascade, the
mass within a factor 10 and the strength in 0.1-10 MPa, as in ``docs/wide_priors.md``). Then
``python scripts/analyse.py cneos_<date>_<time>`` fetches the winds and the terrain and gives the strewn field.

    python scripts/screen_fireballs.py --month 2026-11
    python scripts/screen_fireballs.py --from 2010-01-01 --to 2026-12-31 --no-land   # the whole archive, quickly
    python scripts/screen_fireballs.py --month 2020-02 --cases
    python scripts/screen_fireballs.py --from 2010-01-01 --to 2026-12-31 --figure   # docs/figures/fireball_screen.png
"""

import argparse
import calendar
import json
import math
from pathlib import Path
import sys

import meteorfall as mf
from meteorfall.cases import DATA_DIR
from meteorfall.orbit import orbit_from_entry
from meteorfall.screening import (
    CNEOS_SOURCE, LOW_PEAK_HEIGHT_M, SLOW_SPEED_M_S, CneosFireball, Screening, case_config, fetch_cneos, screen
)
from meteorfall.source_region import neo_group, tisserand_jupiter

RESULTS = Path(__file__).resolve().parents[1] / "results" / "screening"
FIGURE = Path(__file__).resolve().parents[1] / "docs" / "figures" / "fireball_screen.png"
AU_KM = 149_597_870.7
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


def table(screenings: list[Screening], ephemeris) -> list[str]:
    lines = [
        "| Time (UTC) | Lat | Lon | Peak height [km] | Speed [km/s] | Radiant az / el [deg] | Impact energy [kt] "
        "| Mass, order [t] | Land | a [AU] | e | i [deg] | Group | T_J | Flags |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for s in screenings:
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
    lines = [
        f"# Fireball screen {period}",
        "",
        f"{CNEOS_SOURCE}, {date_min} to {date_max}: {len(fireballs)} fireballs, {len(candidates)} candidates (located, with a "
        f"velocity, peak at or below {LOW_PEAK_HEIGHT_M / 1e3:.0f} km, at or below {SLOW_SPEED_M_S / 1e3:.0f} km/s, "
        "over land). Mass: from the impact energy, an order of magnitude. Orbit: analytic, from the CNEOS velocity "
        "(no errors given).",
        "",
        *table(screenings, ephemeris),
    ]
    if args.cases:
        lines += ["", "Cases written:", ""]
        lines += [f"- `{write_case(s.fireball).parent.name}`: `python scripts/analyse.py {s.fireball.label}`" for s in candidates]
    text = "\n".join(lines) + "\n"
    print(text)
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{period}.md").write_text(text, encoding="utf-8", newline="\n")
    if args.figure:
        figure(screenings, period)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
