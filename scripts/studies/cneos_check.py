"""How far is the automatic CNEOS case from the real strewn field? Košice and Novo Mesto, against their finds.

The fireball screen (``scripts/screen_fireballs.py --cases``) writes a case from the CNEOS record alone
(``meteorfall.screening.case_config``). This runs that case for the two known falls with both a CNEOS record with a
velocity and a find list, and compares it with the finds and with our model on the published trajectory
(``results/<fall>/results.npz``, from ``scripts/analyse.py``). The finds are used only for the comparison.

The cases are written to a temporary folder. They use the ERA5 hour and the terrain of the published case
(``data/<fall>/``), so nothing is downloaded but the two CNEOS records.

Scores:

- **within 250 m**: the finds with a model stone within 250 m in some run, as in the reports.
- **same mass**: where the model puts stones of each found mass (within 0.1 decades, at least 10 stones), minus
  where it was found, along and across the published track; the median over the finds.
- **sizes**: the mass on the ground per run, its largest stone, and the number of stones per run above each mass.

Writes ``docs/figures/cneos_check.png`` and prints a markdown table.

    python scripts/studies/cneos_check.py
    python scripts/studies/cneos_check.py --runs 50
"""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile
import time

import numpy as np

import meteorfall as mf
from meteorfall.analysis import AnalysisOptions, run_analysis
from meteorfall.case import RESULTS_DIR, Case
from meteorfall.plotting.style import LIGHT, new_figure, theme_context
from meteorfall.screening import case_config, fetch_cneos
from meteorfall.strewn_field import TrackFrame

FALLS = {
    "kosice_2010": ("Košice 2010", "cneos_20100228_222450"),
    "novo_mesto_2020": ("Novo Mesto 2020", "cneos_20200228_093034"),
}
"""Falls with a CNEOS record with a velocity and a find list: (title, CNEOS label)."""

CNEOS_COLOR = "#00b894"
"""Categorical slot 3 of the reference palette, for the automatic case."""

FIGURE = Path(__file__).resolve().parents[2] / "docs" / "figures" / "cneos_check.png"
MIN_MASS_KG = 1e-3
MASS_BINS = np.arange(-3.0, 2.01, 0.5)  # log10 mass [kg] for the line of where each mass lands


@dataclass(frozen=True)
class Stones:
    """The ground stones of a Monte Carlo, in the published track frame."""

    label: str
    along_km: np.ndarray
    cross_km: np.ndarray
    mass_kg: np.ndarray
    run: np.ndarray
    runs: int
    covered: float  # finds with a stone within 250 m in some run
    hit: float  # mean fraction of runs with a stone within 250 m of a find

    def per_run(self, values: np.ndarray) -> np.ndarray:
        return np.bincount(self.run, values, self.runs)

    @property
    def ground_mass_kg(self) -> np.ndarray:
        return self.per_run(self.mass_kg)

    @property
    def largest_kg(self) -> np.ndarray:
        largest = np.zeros(self.runs)
        np.maximum.at(largest, self.run, self.mass_kg)
        return largest


class ScratchCase(Case):
    """A case whose folder is not under ``data/``."""

    folder: Path = Path()

    @property
    def data_dir(self) -> Path:
        return self.folder


def automatic_case(fall: str, label: str, folder: Path) -> Case:
    """The screen's case for a fall, from its CNEOS record, with the published case's ERA5 hour, terrain and finds."""
    day = f"{label[6:10]}-{label[10:12]}-{label[12:14]}"
    fireball = next(f for f in fetch_cneos(day, day + "T23:59:59") if f.label == label)
    config = case_config(fireball)
    config["recoveries"] = "recovered_meteorites.csv"  # for the comparison only
    folder.mkdir(parents=True)
    (folder / "case.json").write_text(json.dumps(config, indent=1, ensure_ascii=False), encoding="utf-8")
    for path in (mf.load_case(fall).data_dir).iterdir():
        if path.name.startswith(("era5_", "terrain", "recovered_meteorites")):
            shutil.copy(path, folder / path.name)
    case = ScratchCase(label, config)
    object.__setattr__(case, "folder", folder)
    return case


def same_mass_offset(stones: Stones, finds_along, finds_cross, finds_mass) -> tuple[float, float]:
    """Median over the finds of where the model puts stones of the found mass, minus the find [km]."""
    keep = stones.mass_kg >= MIN_MASS_KG
    log_mass = np.log10(stones.mass_kg[keep])
    along, cross = stones.along_km[keep], stones.cross_km[keep]
    offsets = []
    for a, c, m in zip(finds_along, finds_cross, finds_mass):
        similar = np.abs(log_mass - math.log10(m)) < 0.1
        if similar.sum() >= 10:
            offsets.append((np.median(along[similar]) - a, np.median(cross[similar]) - c))
    return tuple(np.median(offsets, axis=0)) if offsets else (math.nan, math.nan)


def mass_line(stones: Stones) -> np.ndarray:
    """Median position of the stones of each half-decade of mass (with at least 20 stones): along, cross, mass."""
    rows = []
    log_mass = np.log10(np.maximum(stones.mass_kg, 1e-12))
    for low, high in zip(MASS_BINS[:-1], MASS_BINS[1:]):
        inside = (log_mass >= low) & (log_mass < high)
        if inside.sum() >= 20:
            rows.append((np.median(stones.along_km[inside]), np.median(stones.cross_km[inside]), 10 ** ((low + high) / 2)))
    return np.array(rows).reshape(-1, 3)


def marker_size(mass_kg) -> np.ndarray:
    return 12.0 + 40.0 * (np.log10(mass_kg) + 3.0)


def plot(rows: list, path: Path) -> None:
    """Map of the stones and the finds, and the stones per run above each mass, one row per fall."""
    grid = np.logspace(-3, 2.5, 120)
    with theme_context(LIGHT):
        figure = new_figure(12.5, 10.0)
        axes = figure.subplots(len(rows), 2, gridspec_kw={"width_ratios": [1.35, 1.0]})
        for row, (title, finds, models) in enumerate(rows):
            f_along, f_cross, f_mass = finds
            ax = axes[row, 0]
            rng = np.random.default_rng(0)
            for stones, color in zip(models, (LIGHT.model, CNEOS_COLOR)):
                keep = np.flatnonzero(stones.mass_kg >= MIN_MASS_KG)
                keep = rng.choice(keep, min(keep.size, 6000), replace=False)
                ax.scatter(stones.along_km[keep], stones.cross_km[keep], s=2, color=color, alpha=0.12, linewidths=0,
                           rasterized=True)  # fmt: skip
                line = mass_line(stones)
                ax.plot(line[:, 0], line[:, 1], color=color, lw=2, zorder=3)
                ax.scatter(line[:, 0], line[:, 1], s=marker_size(line[:, 2]), color=color, edgecolors="white",
                           linewidths=1.5, zorder=4, label=f"{stones.label} ({stones.runs} runs): stones, and where each mass lands")  # fmt: skip
            ax.scatter(f_along, f_cross, s=marker_size(f_mass), facecolors="none", edgecolors=LIGHT.observed,
                       linewidths=1.5, zorder=5, label=f"finds ({len(f_mass)}), size by mass")  # fmt: skip
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_xlabel("along the published track [km]  (direction of flight →)")
            ax.set_ylabel("across the track [km]")
            ax.set_title(title, loc="left", fontweight="bold")
            ax.grid(True)
            if row == 0:
                ax.legend(loc="lower left", fontsize=8, frameon=False)

            ax = axes[row, 1]
            for stones, color in zip(models, (LIGHT.model, CNEOS_COLOR)):
                counts = np.zeros((stones.runs, grid.size))
                for i in range(stones.runs):
                    counts[i] = (stones.mass_kg[stones.run == i][:, None] >= grid[None, :]).sum(axis=0)
                low, mid, high = np.percentile(counts, [16, 50, 84], axis=0)
                ax.fill_between(grid, np.maximum(low, 0.8), np.maximum(high, 0.8), color=color, alpha=0.18, linewidth=0)
                ax.plot(grid, np.where(mid > 0, mid, np.nan), color=color, lw=2,
                        label=f"{stones.label}: median run, 16–84 % of runs")  # fmt: skip
            found = (f_mass[:, None] >= grid[None, :]).sum(axis=0)
            ax.step(grid, np.where(found > 0, found, np.nan), where="post", color=LIGHT.observed, lw=2,
                    label="finds (a lower bound: not all are found)")  # fmt: skip
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_ylim(0.8, None)
            ax.set_xlabel("stone mass [kg]")
            ax.set_ylabel("stones heavier than this, per run")
            ax.set_title("Sizes on the ground", loc="left", fontweight="bold")
            ax.grid(True, which="major")
            if row == 0:
                ax.legend(loc="upper right", fontsize=8, frameon=False)
        path.parent.mkdir(parents=True, exist_ok=True)
        figure.savefig(path, dpi=150)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=int, default=200, help="Monte Carlo runs of each automatic case (default 200)")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed (default 2020)")
    args = parser.parse_args()

    rows, table = [], []
    with tempfile.TemporaryDirectory() as scratch:
        for fall, (title, label) in FALLS.items():
            published = mf.load_case(fall)
            frame = TrackFrame.from_observation(published.observation)
            finds = [f for f in published.recoveries if f.mass_kg >= MIN_MASS_KG]
            f_along, f_cross = frame.to_track(np.array([f.lat_deg for f in finds]), np.array([f.lon_deg for f in finds]))
            f_mass = np.array([f.mass_kg for f in finds])

            saved = np.load(RESULTS_DIR / fall / "results.npz")
            summary = json.loads((RESULTS_DIR / fall / "summary.json").read_text(encoding="utf-8"))["finds"]
            along, cross = frame.to_track(saved["impact_lat_deg"].astype(float), saved["impact_lon_deg"])
            run = saved["impact_run"]
            model = Stones("our model, published trajectory", along, cross, saved["impact_mass_kg"].astype(float), run,
                           int(run.max()) + 1, summary["covered_fraction"], summary["mean_hit_fraction"])  # fmt: skip

            start = time.perf_counter()
            case = automatic_case(fall, label, Path(scratch) / label)
            analysis = run_analysis(case, AnalysisOptions(runs=args.runs, clones=100, seed=args.seed, fetch=False,
                                                          animation=False), log=lambda _: None)  # fmt: skip
            points = np.concatenate([r.impact_points for r in analysis.results])
            along, cross = frame.to_track(points[:, 0], points[:, 1])
            automatic = Stones("automatic CNEOS case", along, cross, np.concatenate([r.impact_masses for r in analysis.results]),
                               np.concatenate([np.full(len(r.impact_masses), i) for i, r in enumerate(analysis.results)]),
                               args.runs, analysis.score.covered_fraction, analysis.score.mean_hit_fraction)  # fmt: skip
            print(f"{title}: {args.runs} automatic runs in {time.perf_counter() - start:.0f} s")
            rows.append((title, (f_along, f_cross, f_mass), (model, automatic)))
            for stones in (model, automatic):
                offset = same_mass_offset(stones, f_along, f_cross, f_mass)
                ground, largest = stones.ground_mass_kg, stones.largest_kg
                table.append([title, stones.label, f"{100 * stones.covered:.0f} %", f"{100 * stones.hit:.0f} %",
                              f"{offset[0]:+.1f}", f"{offset[1]:+.1f}",
                              f"{np.median(ground):.0f} ({np.percentile(ground, 16):.0f}–{np.percentile(ground, 84):.0f})",
                              f"{np.median(largest):.1f}"])  # fmt: skip
            table.append([title, f"finds ({len(f_mass)})", "", "", "", "", f"{f_mass.sum():.1f}", f"{f_mass.max():.2f}"])

    plot(rows, FIGURE)
    header = ["Fall", "Model", "Finds with a stone within 250 m", "Runs per find", "Same mass: along [km]",
              "Same mass: across [km]", "Mass on the ground per run [kg] (16–84 %)", "Largest stone [kg]"]  # fmt: skip
    print("\n| " + " | ".join(header) + " |\n|" + "---|" * len(header))
    for cells in table:
        print("| " + " | ".join(cells) + " |")
    print(f"\n-> {FIGURE.relative_to(FIGURE.parents[2])}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
