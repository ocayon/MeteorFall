"""The four falls shared with Moscati et al. (2026), scored on their metric (issue #66).

Moscati et al. (2026, Icarus, arXiv:2609.01722) check their strewn fields on Saint-Pierre-le-Viger (2023 CX1),
Almahata Sitta (2008 TC3), Motopi Pan (2018 LA) and Winchcombe with two numbers:

* the share of finds inside highest-density contours (80, 95, 99, 99.9 %) of a kernel density estimate of all
  impact points of all runs, not weighted by mass. The paper gives neither the kernel nor the bandwidth; its
  interactive map of 2023 CX1 says "100 m resolution" and starts its mass bins at 1 g;
* the median distance between the finds and the impact points of one run, the run that matches the finds best.

This study computes both from ``results/<fall>/results.npz`` (the frozen model; nothing is re-run):

* the contours for a Gaussian kernel with Scott's bandwidth per track axis and with fixed 100, 250 and 500 m, and
  the **area** of each contour, which the paper does not give: a wider field holds more finds;
* the median distance from the finds to the nearest model stone of a run, for the best run, the representative
  run of the report (chosen without the finds) and the spread over all runs;
* the distance from the median position of the finds to that of all stones (their "offset from the centre").

With ``--moscati-html`` (their file ``strewn_field_interactive_2023CX1.html`` from
github.com/anna-moscati/strewn-fields-html), the 50, 80 and 95 % contours of their 2023 CX1 map are read, their
areas measured and the finds tested against them. The figure goes to ``docs/figures/moscati_metric.png`` and the
numbers to stdout (Markdown).

    python scripts/studies/moscati_metric.py [--moscati-html PATH]
"""

import argparse
import json
from pathlib import Path
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path as PolygonPath
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

import meteorfall as mf
from meteorfall.strewn_field import TrackFrame

ROOT = Path(__file__).resolve().parents[2]
FIGURE = ROOT / "docs" / "figures" / "moscati_metric.png"
FALLS = {
    "saint_pierre_le_viger_2023": "Saint-Pierre-le-Viger (2023 CX1)",
    "almahata_sitta_2008": "Almahata Sitta (2008 TC3)",
    "motopi_pan_2018": "Motopi Pan (2018 LA)",
    "winchcombe_2021": "Winchcombe (2021)",
}
LEVELS = (0.5, 0.8, 0.95, 0.99, 0.999)
BANDWIDTHS = ("scott", 0.1, 0.25, 0.5)  # km, or Scott's rule per axis
CELL_KM = 0.02
MIN_STONE_KG = 1e-3

# What Moscati et al. (2026) report for these falls (Sects. 5.1-5.4), for the table.
REPORTED = {
    "saint_pierre_le_viger_2023": "92 of 93 within 95 %, all within 99 %; best run 151 m",
    "almahata_sitta_2008": "94.7 % within 95 %, all within 99 %; best run 138 m",
    "motopi_pan_2018": "all but one of 33 within 80 %; finds 1.67 km from the centre",
    "winchcombe_2021": "78 % (all but two) within 99.9 %",
}
MOSCATI_COLOURS = {"white": 0.5, "yellow": 0.8, "red": 0.95}
CONTOUR_COLOURS = {0.5: "#2b6cb0", 0.8: "#38a169", 0.95: "#dd6b20", 0.99: "#c53030"}


def bandwidth_label(bandwidth) -> str:
    return "Scott" if bandwidth == "scott" else f"{bandwidth * 1000:.0f} m"


class DensityMap:
    """Gaussian kernel density of points on a regular grid in track coordinates (km)."""

    def __init__(self, along: np.ndarray, cross: np.ndarray, bandwidth):
        if bandwidth == "scott":
            factor = len(along) ** (-1.0 / 6.0)  # Scott's rule in two dimensions
            self.sigma = (np.std(along) * factor, np.std(cross) * factor)
        else:
            self.sigma = (bandwidth, bandwidth)
        pad = 5.0 * max(self.sigma) + 1.0
        self.a0, self.c0 = along.min() - pad, cross.min() - pad
        n_a = int(np.ceil((along.max() + pad - self.a0) / CELL_KM))
        n_c = int(np.ceil((cross.max() + pad - self.c0) / CELL_KM))
        counts, _, _ = np.histogram2d(
            along, cross, bins=(n_a, n_c),
            range=((self.a0, self.a0 + n_a * CELL_KM), (self.c0, self.c0 + n_c * CELL_KM)),
        )
        density = gaussian_filter(counts, (self.sigma[0] / CELL_KM, self.sigma[1] / CELL_KM), mode="constant")
        self.density = density / (density.sum() * CELL_KM**2)  # per km²
        ordered = np.sort(self.density.ravel())[::-1]
        self._ordered = ordered
        self._cumulative = np.cumsum(ordered) * CELL_KM**2

    def threshold(self, level: float) -> float:
        """Density above which the highest-density region holds ``level`` of the probability."""
        return float(self._ordered[min(np.searchsorted(self._cumulative, level), len(self._ordered) - 1)])

    def area_km2(self, level: float) -> float:
        return float((self.density >= self.threshold(level)).sum() * CELL_KM**2)

    def at(self, along: np.ndarray, cross: np.ndarray) -> np.ndarray:
        rows = (np.asarray(along) - self.a0) / CELL_KM - 0.5
        cols = (np.asarray(cross) - self.c0) / CELL_KM - 0.5
        return map_coordinates(self.density, [rows, cols], order=1, mode="constant", cval=0.0)

    def inside(self, along: np.ndarray, cross: np.ndarray, level: float) -> np.ndarray:
        return self.at(along, cross) >= self.threshold(level)

    def grid(self) -> tuple[np.ndarray, np.ndarray]:
        n_a, n_c = self.density.shape
        return self.a0 + (np.arange(n_a) + 0.5) * CELL_KM, self.c0 + (np.arange(n_c) + 0.5) * CELL_KM


def run_offsets(stone_along, stone_cross, stone_run, find_along, find_cross) -> np.ndarray:
    """Per run: median over the finds of the distance to the nearest stone of that run [km]."""
    runs = np.unique(stone_run)
    medians = np.full(int(runs.max()) + 1, np.nan)
    finds = np.column_stack([find_along, find_cross])
    for run in runs:
        keep = stone_run == run
        stones = np.column_stack([stone_along[keep], stone_cross[keep]])
        nearest = np.sqrt(((finds[:, None, :] - stones[None, :, :]) ** 2).sum(-1)).min(axis=1)
        medians[run] = np.median(nearest)
    return medians


def moscati_contours(path: Path) -> dict[float, list[tuple[np.ndarray, np.ndarray]]]:
    """The impact-density contours of Moscati et al.'s 2023 CX1 map, as (lat, lon) arrays per level."""
    text = path.read_text(encoding="utf-8")
    contours: dict[float, list] = {}
    for points, options in re.findall(r"L\.polyline\(\s*(\[\[.*?\]\])\s*,\s*(\{.*?\})\s*\)", text, re.S):
        options = json.loads(options)
        if options.get("className") != "contour-impacts":
            continue
        latlon = np.array(json.loads(points), dtype=float)
        contours.setdefault(MOSCATI_COLOURS[options["color"]], []).append((latlon[:, 0], latlon[:, 1]))
    return contours


def polygon_area_km2(along: np.ndarray, cross: np.ndarray) -> float:
    return 0.5 * abs(np.dot(along, np.roll(cross, -1)) - np.dot(cross, np.roll(along, -1)))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--moscati-html", type=Path, help="Their strewn_field_interactive_2023CX1.html")
    args = parser.parse_args()

    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5))
    contour_rows, offset_rows, moscati_rows = [], [], []
    for ax, (name, title) in zip(axes.ravel(), FALLS.items()):
        case = mf.load_case(name)
        frame = TrackFrame.from_observation(case.observation)
        data = np.load(ROOT / "results" / name / "results.npz")
        keep = data["impact_mass_kg"] >= MIN_STONE_KG
        along, cross = frame.to_track(data["impact_lat_deg"][keep], data["impact_lon_deg"][keep])
        run = data["impact_run"][keep]
        finds = case.recoveries
        find_along, find_cross = frame.to_track(np.array([f.lat_deg for f in finds]), np.array([f.lon_deg for f in finds]))

        maps = {bw: DensityMap(along, cross, bw) for bw in BANDWIDTHS}
        for bw, density in maps.items():
            cells = []
            for level in LEVELS:
                share = density.inside(find_along, find_cross, level).mean()
                cells.append(f"{100 * share:.0f} % / {density.area_km2(level):.1f}")
            contour_rows.append(f"| {title} | {len(finds)} | {bandwidth_label(bw)} | " + " | ".join(cells) + " |")

        offsets = run_offsets(along, cross, run, find_along, find_cross)
        best = int(np.nanargmin(offsets))
        representative = int(data["representative_run"])
        p5, p50, p95 = np.nanpercentile(offsets, [5, 50, 95])
        scott = maps["scott"]
        centre = np.hypot(np.median(find_along) - np.median(along), np.median(find_cross) - np.median(cross))
        offset_rows.append(
            f"| {title} | {1000 * offsets[best]:.0f} m (run {best}) | {1000 * offsets[representative]:.0f} m | "
            f"{1000 * p50:.0f} m ({1000 * p5:.0f}–{1000 * p95:.0f}) | {centre:.2f} km | {REPORTED[name]} |"
        )

        # Figure: stones, Scott contours, finds coloured by the 95 % contour.
        a_grid, c_grid = scott.grid()
        ax.hexbin(along, cross, gridsize=110, bins="log", cmap="Greys", mincnt=1, linewidths=0, alpha=0.45)
        for level, colour in CONTOUR_COLOURS.items():
            ax.contour(a_grid, c_grid, scott.density.T, levels=[scott.threshold(level)], colors=[colour], linewidths=1.2)
            ax.plot([], [], c=colour, lw=1.2, label=f"MeteorFall {100 * level:g} %")
        inside95 = scott.inside(find_along, find_cross, 0.95)
        ax.scatter(find_along[inside95], find_cross[inside95], s=14, c="#ff6a1f", edgecolor="k", linewidth=0.4,
                   zorder=5, label="find inside 95 %")
        ax.scatter(find_along[~inside95], find_cross[~inside95], s=22, marker="x", c="#6b46c1", zorder=6,
                   label="find outside 95 %")

        if name == "saint_pierre_le_viger_2023" and args.moscati_html:
            for level, pieces in sorted(moscati_contours(args.moscati_html).items()):
                area, inside = 0.0, np.zeros(len(finds), bool)
                for k, (lat, lon) in enumerate(pieces):
                    pa, pc = frame.to_track(lat, lon)
                    area += polygon_area_km2(pa, pc)
                    inside |= PolygonPath(np.column_stack([pa, pc])).contains_points(np.column_stack([find_along, find_cross]))
                    ax.plot(pa, pc, ls="--", lw=1.0, c="#805ad5", label="Moscati et al. 50/80/95 %" if (level == 0.95 and k == 0) else None)
                mine = scott.area_km2(level)
                moscati_rows.append(f"| {100 * level:.0f} % | {100 * inside.mean():.0f} % / {area:.1f} | "
                                    f"{100 * scott.inside(find_along, find_cross, level).mean():.0f} % / {mine:.1f} |")

        ax.set_title(f"{title}: {inside95.sum()} of {len(finds)} finds inside 95 %, area {scott.area_km2(0.95):.1f} km²",
                     fontsize=10.5)
        ax.set_xlabel("along track [km]")
        ax.set_ylabel("cross track [km]")
        # Frame the 99 % region and the finds; the cross-track axis is stretched for long, narrow fields.
        region = scott.density >= scott.threshold(0.99)
        rows, cols = np.nonzero(region)
        a_lo, a_hi = min(a_grid[rows].min(), find_along.min()), max(a_grid[rows].max(), find_along.max())
        c_lo, c_hi = min(c_grid[cols].min(), find_cross.min()), max(c_grid[cols].max(), find_cross.max())
        pad_a, pad_c = 0.05 * (a_hi - a_lo), 0.15 * (c_hi - c_lo) + 0.3
        ax.set_xlim(a_lo - pad_a, a_hi + pad_a)
        ax.set_ylim(c_lo - pad_c, c_hi + pad_c)
        stretch = ((a_hi - a_lo) / (c_hi - c_lo)) / 2.2
        if stretch > 1.5:
            ax.set_ylabel(f"cross track [km], stretched ×{stretch:.0f}")
        else:
            ax.set_aspect("equal", adjustable="box")
        ax.legend(fontsize=7.5, loc="best", ncol=2)
    fig.suptitle("MeteorFall on the metric of Moscati et al. (2026): highest-density contours 50/80/95/99 % "
                 "(Scott bandwidth), all stones ≥ 1 g of 1000 runs", fontsize=11.5)
    fig.tight_layout()
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURE, dpi=130)

    print("## Finds inside the contours / contour area [km²]\n")
    print("| Fall | Finds | Bandwidth | " + " | ".join(f"{100 * l:g} %" for l in LEVELS) + " |")
    print("|---|---|---|" + "---|" * len(LEVELS))
    print("\n".join(contour_rows))
    print("\n## Median distance from the finds to the nearest stone of one run\n")
    print("| Fall | Best run (chosen with the finds) | Representative run (chosen without) | All runs, median (5–95 %) "
          "| Median of the finds to median of the stones | Moscati et al. report |")
    print("|---|---|---|---|---|---|")
    print("\n".join(offset_rows))
    if moscati_rows:
        print("\n## Saint-Pierre-le-Viger: their contours against ours (finds inside / area [km²])\n")
        print("| Contour | Moscati et al. | MeteorFall (Scott) |")
        print("|---|---|---|")
        print("\n".join(moscati_rows))
    print(f"\nFigure: {FIGURE.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
