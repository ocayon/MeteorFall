"""Figures of the README and the results gallery, drawn from the saved results of each fall.

Reads ``results/<fall>/results.npz``, ``summary.json`` and ``figures/approach.gif`` (written by
``scripts/analyse.py``) and the finds in ``data/<fall>/``; nothing is simulated here. Writes:

    docs/figures/readme_falls.png      the strewn fields against the recovered meteorites
    docs/figures/readme_approach.gif   the approach animation of one fall, smaller for the README
    results/README.md                  the gallery of the falls, with the numbers of each summary.json

    python scripts/readme_figures.py
    python scripts/readme_figures.py --animation-fall kosice_2010
"""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

from matplotlib.colors import LightSource

import meteorfall as mf
from meteorfall.case import RESULTS_DIR
from meteorfall.plotting.strewn import recovery_marker_size
from meteorfall.plotting.style import LIGHT, format_mass, mass_axis_formatter, mass_norm, new_figure, theme_context

FALLS = (
    "almahata_sitta_2008", "kosice_2010", "saint_pierre_le_viger_2023", "hamburg_2018", "motopi_pan_2018",
    "winchcombe_2021", "zdar_nad_sazavou_2014", "novo_mesto_2020", "murrili_2015",
)  # fmt: skip
"""Order of the panels: the falls with many finds first."""
AFTER_FREEZE = {"almahata_sitta_2008", "motopi_pan_2018", "murrili_2015", "winchcombe_2021"}
"""Falls added after the model was frozen (tag freeze-2026-12), run without tuning: out of sample."""

FIGURES_DIR = RESULTS_DIR.parent / "docs" / "figures"
PANEL_ASPECT = 0.62
"""Height over width of each map panel; the limits are widened to fill it at equal scale."""
MAX_POINTS = 40_000
"""Model stones drawn per panel (a random subset; the heaviest are always drawn last, on top)."""


def short_class(case: mf.Case) -> str:
    """Petrologic class, e.g. 'H5' from 'H5 ordinary chondrite'; the group name where there is no type ('ureilite')."""
    material = case.config.get("material", "")
    words = (material if isinstance(material, str) else material.get("class", "")).split()
    if not words:
        return ""
    return words[0] if any(character.isdigit() for character in words[0]) else words[-1]


def format_percent(value: float) -> str:
    """A percentage with one decimal below 10 %, so that small shares do not read as zero."""
    return f"{value:.1f} %" if value < 10.0 else f"{value:.0f} %"


def draw_relief(axes, terrain, frame: mf.TrackFrame, along_limits, cross_limits) -> None:
    """Light shaded relief of the ground under the panel, resampled on the track frame."""
    along = np.linspace(*along_limits, 300)
    cross = np.linspace(*cross_limits, int(300 * PANEL_ASPECT))
    lat, lon = frame.to_lat_lon(*np.meshgrid(along, cross))
    heights = terrain.heights_at(lat, lon)
    shade = LightSource(azdeg=315.0, altdeg=40.0).hillshade(
        heights, vert_exag=3.0, dx=1000.0 * (along[1] - along[0]), dy=1000.0 * (cross[1] - cross[0])
    )
    axes.imshow(shade, extent=(*along_limits, *cross_limits), origin="lower", cmap="Greys_r", vmin=-1.2, vmax=1.15,
                alpha=0.35, aspect="auto", interpolation="bilinear", zorder=0, rasterized=True)  # fmt: skip


def draw_fall(axes, fall: str, rng: np.random.Generator) -> object:
    """One strewn-field panel in the track frame; returns the model scatter for the colour bar."""
    theme = LIGHT
    case = mf.load_case(fall)
    observation = case.observation
    frame = mf.TrackFrame.from_observation(observation)
    saved = np.load(RESULTS_DIR / fall / "results.npz")
    summary = json.loads((RESULTS_DIR / fall / "summary.json").read_text(encoding="utf-8"))

    along, cross = frame.to_track(saved["impact_lat_deg"], saved["impact_lon_deg"])
    mass = saved["impact_mass_kg"].astype(float)
    if len(mass) > MAX_POINTS:
        keep = rng.choice(len(mass), MAX_POINTS, replace=False)
        along, cross, mass = along[keep], cross[keep], mass[keep]
    order = np.argsort(mass)
    found_mass = np.array([m.mass_kg for m in case.recoveries])
    found_along, found_cross = frame.to_track(
        np.array([m.lat_deg for m in case.recoveries]), np.array([m.lon_deg for m in case.recoveries])
    )

    # Limits: the central 99 % of the model stones, every find and the end of the luminous trajectory.
    along_all = np.concatenate([np.percentile(along, [0.5, 99.5]), found_along, [0.0]])
    cross_all = np.concatenate([np.percentile(cross, [0.5, 99.5]), found_cross, [0.0]])
    along_middle, cross_middle = 0.5 * (along_all.min() + along_all.max()), 0.5 * (cross_all.min() + cross_all.max())
    half_along = 0.56 * max(np.ptp(along_all), np.ptp(cross_all) / PANEL_ASPECT, 2.0)
    along_limits = (along_middle - half_along, along_middle + half_along)
    cross_limits = (cross_middle - PANEL_ASPECT * half_along, cross_middle + PANEL_ASPECT * half_along)

    if case.terrain is not None:
        draw_relief(axes, case.terrain, frame, along_limits, cross_limits)
    track_along, track_cross = frame.to_track(
        np.array([observation.start_lat_deg, observation.end_lat_deg]),
        np.array([observation.start_lon_deg, observation.end_lon_deg]),
    )
    axes.plot(track_along, track_cross, color=theme.ink, linewidth=1.5, zorder=2)
    axes.annotate("", xy=(0.0, 0.0), xytext=(-0.06 * np.ptp(along_limits), 0.0),
                  arrowprops={"arrowstyle": "-|>", "color": theme.ink, "linewidth": 1.5, "shrinkA": 0, "shrinkB": 0},
                  zorder=2)  # fmt: skip
    points = axes.scatter(along[order], cross[order], c=mass[order], cmap=theme.mass_colormap(),
                          norm=mass_norm(np.array([1e-3, 10.0])), s=3.0, linewidths=0.0, alpha=0.8, zorder=3,
                          rasterized=True)  # fmt: skip
    axes.scatter(found_along, found_cross, s=0.6 * recovery_marker_size(found_mass), marker="D", color=theme.observed,
                 edgecolors=theme.surface, linewidths=0.7, zorder=4)  # fmt: skip
    axes.set_xlim(*along_limits)
    axes.set_ylim(*cross_limits)
    axes.set_aspect("equal")
    axes.tick_params(labelsize=7.0)
    axes.grid(False)

    finds = summary.get("finds", {})
    hit = 100 * finds.get("mean_hit_fraction", 0.0)
    count = finds.get("n_compared", 0)
    found = f"{count} find{'' if count == 1 else 's'} of 1 g or more"
    source = "full flight" if summary["mode"] == "full flight" else "published release points"
    axes.set_title(f"{case.title} · {short_class(case)}", fontsize=9.5, loc="left", pad=25.0)
    if fall in AFTER_FREEZE:
        axes.set_title("after the freeze", fontsize=8.0, loc="right", pad=25.0, color=theme.observed,
                       fontweight="bold")  # fmt: skip
    axes.text(0.0, 1.03, f"{found}; {format_percent(hit)} of runs put a model stone within 250 m of a find\n"
                         f"Model from the {source}. Finds: {case.config.get('short_reference', '')}",
              transform=axes.transAxes, ha="left", va="bottom", fontsize=7.0, color=theme.ink_secondary, linespacing=1.3)
    return points


def falls_figure(path: Path) -> None:
    rng = np.random.default_rng(1)
    theme = LIGHT
    with theme_context(theme):
        columns = 3
        rows = -(-len(FALLS) // columns)
        figure = new_figure(14.0, 11.6, layout=None)
        grid = figure.add_gridspec(rows + 1, columns, height_ratios=[1.0] * rows + [0.22], left=0.045, right=0.99,
                                   top=0.875, bottom=0.03, wspace=0.13, hspace=0.42)  # fmt: skip
        figure.text(0.045, 0.985, "Meteorite falls: model strewn fields against the meteorites found", va="top",
                    fontsize=13.0, fontweight="bold", color=theme.ink)  # fmt: skip
        figure.text(0.045, 0.962, "1000 Monte Carlo falls each with ERA5 winds and the real terrain. Blue: model "
                    "stones (colour: mass). Orange: recovered meteorites.\nThe falls marked 'after the freeze' were run "
                    "on the frozen model, without tuning. Axes in km from the point below the end of the luminous "
                    "trajectory (black arrow);\nthe meteoroid flies to the right.", va="top", fontsize=9.0,
                    color=theme.ink_secondary, linespacing=1.4)  # fmt: skip
        points = None
        for index, fall in enumerate(FALLS):
            row, column = divmod(index, columns)
            axes = figure.add_subplot(grid[row, column])
            points = draw_fall(axes, fall, rng)
            if row == rows - 1:
                axes.set_xlabel("km along the track", fontsize=7.5)
            if column == 0:
                axes.set_ylabel("km across the track", fontsize=7.5)
        key = figure.add_subplot(grid[rows, :])
        key.set_axis_off()
        handles = [
            Line2D([], [], color=theme.ink, linewidth=1.5, label="Luminous trajectory, seen from above"),
            *[Line2D([], [], linestyle="", marker="D", markersize=np.sqrt(0.6 * recovery_marker_size(m)),
                     color=theme.observed, markeredgecolor=theme.surface, label=f"Meteorite found, {format_mass(m)}")
              for m in (1e-3, 1e-2, 1e-1, 1.0)],  # fmt: skip
        ]
        key.legend(handles=handles, loc="center left", bbox_to_anchor=(0.0, 0.45), fontsize=8.0, ncol=3)
        bar_axes = key.inset_axes((0.5, 0.62, 0.28, 0.16))
        bar = figure.colorbar(points, cax=bar_axes, orientation="horizontal")
        bar.set_label("Model stone mass", fontsize=8.0)
        bar.ax.xaxis.set_major_formatter(mass_axis_formatter())
        bar.outline.set_visible(False)
        key.text(0.82, 0.78, "Data: results/<fall>/ of this repository;\nsources of every input in docs/sources.md",
                 transform=key.transAxes, fontsize=7.0, color=theme.ink_secondary, va="top")  # fmt: skip
        figure.savefig(path, dpi=150)
        plt.close(figure)
    print(f"{path.relative_to(RESULTS_DIR.parent)}  {path.stat().st_size / 1e6:.2f} MB")


def approach_gif(fall: str, path: Path, width_px: int = 480) -> None:
    """The fall's approach animation, resized for the README (all frames kept, one shared palette: about 2 MB)."""
    source = Image.open(RESULTS_DIR / fall / "figures" / "approach.gif")
    frames, durations = [], []
    for index in range(source.n_frames):
        source.seek(index)
        frames.append(source.convert("RGB").resize((width_px, width_px), Image.LANCZOS))
        durations.append(source.info.get("duration", 100))
    durations[-1] = 3000  # hold the strewn field before the loop starts again
    samples = [frames[int(f * (len(frames) - 1))] for f in (0.0, 0.5, 0.75, 1.0)]  # space, Earth, fall, field
    mosaic = Image.new("RGB", (width_px * len(samples), width_px))
    for k, frame in enumerate(samples):
        mosaic.paste(frame, (k * width_px, 0))
    palette = mosaic.quantize(colors=96, method=Image.Quantize.MEDIANCUT)
    frames = [frame.quantize(palette=palette, dither=Image.Dither.NONE) for frame in frames]
    frames[0].save(path, save_all=True, append_images=frames[1:], duration=durations, loop=0, optimize=True)
    print(f"{path.relative_to(RESULTS_DIR.parent)}  {path.stat().st_size / 1e6:.2f} MB")


ORBIT_ELEMENTS = (("a", "a_au", "a"), ("e", "e", "e"), ("i", "i_deg", "i"), ("argp", "argp_deg", "ω"))
"""Elements compared with the published orbit: key in case.json and in the clone summary, key of the orbit, symbol."""


def orbit_offsets(case: mf.Case, summary: dict) -> tuple[float, str, float]:
    """Largest offset of a, e, i, ω from the published orbit, the element, and the offset of the node Ω [deg].

    The offset is in combined sigmas: the spread of the model's orbit clones and the published one-sigma, added in
    quadrature, as in docs/status.md.
    """
    reference = case.config.get("reference_orbit") or {}
    worst, symbol = 0.0, ""
    for key, summary_key, name in ORBIT_ELEMENTS:
        if key in reference:
            sigma = float(np.hypot(summary["orbit_clones"][key]["std"], reference[key][1]))
            sigmas = abs(summary["orbit"][summary_key] - reference[key][0]) / sigma
            if sigmas > worst:
                worst, symbol = sigmas, name
    raan = (summary["orbit"]["raan_deg"] - reference["raan"][0] + 180.0) % 360.0 - 180.0 if "raan" in reference else np.nan
    return worst, symbol, raan


def results_index(path: Path) -> None:
    """The gallery page of the results: a table of the numbers and each fall's strewn field."""
    rows, sections = [], []
    for fall in FALLS:
        case = mf.load_case(fall)
        summary = json.loads((RESULTS_DIR / fall / "summary.json").read_text(encoding="utf-8"))
        finds, field = summary.get("finds", {}), summary["strewn_field"]
        hit = 100 * finds.get("mean_hit_fraction", 0.0)
        worst, symbol, raan = orbit_offsets(case, summary)
        reference = case.config.get("short_reference", "")
        rows.append(
            f"| [{case.title}](#{fall.replace('_', '-')}) | {short_class(case)} | "
            f"{'after the freeze' if fall in AFTER_FREEZE else 'development'} | {summary['mode']} | "
            f"{finds.get('n_compared', 0)} | {format_percent(hit)} | a, e, i, ω within {max(worst, 0.1):.1f}σ; "
            f"Ω {raan:+.3f}° | {reference} |"
        )
        figures = RESULTS_DIR / fall / "figures"
        links = " · ".join(
            f"[{label}]({fall}/figures/{name})" for label, name in (
                ("atmospheric flight", "atmospheric_trajectory.png"), ("orbit", "heliocentric_orbit.png"),
                ("source region", "source_region.png"), ("orbit uncertainty", "orbit_uncertainty.png"),
                ("animation", "approach.gif"),
            ) if (figures / name).exists()
        )  # fmt: skip
        anchor = fall.replace('_', '-')
        sections.append(
            [
                f'### {case.title} <a id="{anchor}"></a>',
                '',
                case.config.get('description', '').strip(),
                '',
                *([f"Added after the model freeze and run without tuning: [docs/{fall.rsplit('_', 1)[0]}.md]"
                   f"(../docs/{fall.rsplit('_', 1)[0]}.md).", ''] if fall in AFTER_FREEZE else []),
                f'**[Report]({fall}/report.md)** · {links}',
                '',
                f"- Model: {summary['configuration']}.",
                f"- On the ground per run: {field['ground_fragments_per_run']:.0f} stones of 1 g or more, "
                f"{field['ground_mass_per_run_kg']:.1f} kg in all.",
                f"- Finds of 1 g or more: {finds.get('n_compared', 0)}; runs with a model stone within 250 m of a find: "
                f"{format_percent(hit)} on average.",
                f"- Orbit: {summary['orbit']['neo_group']}, a = {summary['orbit']['a_au']:.3f} AU, "
                f"e = {summary['orbit']['e']:.3f}, i = {summary['orbit']['i_deg']:.2f}°; largest offset from "
                f"{reference} in a, e, i, ω: {max(worst, 0.1):.1f}σ (largest in {symbol}).",
                '',
                f'![Strewn field of {case.title}: model stones against the finds]({fall}/figures/strewn_field.png)',
                '',
            ]
        )
    text = f"""# Results of the Falls

Written by `scripts/readme_figures.py` from `results/<fall>/summary.json`; each folder is the output of
`python scripts/analyse.py <fall>` (1000 Monte Carlo falls, 10 000 orbit clones, ERA5 winds, terrain). The
inputs of each fall and their sources are in [data/](../data/README.md) and [docs/sources.md](../docs/sources.md);
how to read the numbers, and the known gaps, in [docs/status.md](../docs/status.md).

![The strewn fields against the meteorites found](../docs/figures/readme_falls.png)

| Fall | Meteorite | Set | Strewn field from | Finds | Runs with a stone at a find | Orbit against the published one | Reference |
|---|---|---|---|---|---|---|---|
{chr(10).join(rows)}

"Development" falls were used while the model was built; the falls "after the freeze" were added once it was
frozen (tag `freeze-2026-12`), with no input chosen by looking at where the meteorites lie.
"Runs with a stone at a find" is the share of the 1000 runs that put a model stone of any mass within 250 m of a
find of 1 g or more, averaged over the finds. It replaces the count of finds covered in some run: with the wind
error drawn per run (#4) the runs together reach every find of the development falls and 70–100 % of the others,
so that count hardly separates a good field from a bad one.
The orbit column gives the largest offset of a, e, i and ω from the published orbit, in sigmas of the model's orbit
clones and the published orbit added in quadrature, and the offset of the node Ω,
which the published orbits know to 0.003° or better ([status.md](../docs/status.md)). Almahata Sitta's trajectory
is the asteroid's telescopic path, so its orbit clones hardly spread: offsets of 0.002 AU in a and 0.2° in ω
read as 34σ ([docs/almahata_sitta.md](../docs/almahata_sitta.md#orbit)).

Each folder holds `report.md` (the report), `figures/`, `results.npz` (every stone of every run, the inputs
drawn per run, the orbit clones) and `summary.json` (the key numbers).

## The Falls

{chr(10).join(line for section in sections for line in section)}
## Fireball Screen

[`screening/`](screening/) holds the screen of the CNEOS fireballs for possible meteorite falls
([docs/screening.md](../docs/screening.md)).
"""
    path.write_text(text, encoding="utf-8")
    print(f"{path.relative_to(RESULTS_DIR.parent)}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--animation-fall", default="hamburg_2018", help="fall of the README animation")
    args = parser.parse_args()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    falls_figure(FIGURES_DIR / "readme_falls.png")
    approach_gif(args.animation_fall, FIGURES_DIR / "readme_approach.gif")
    results_index(RESULTS_DIR / "README.md")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
