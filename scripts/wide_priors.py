"""How far does a trajectory alone get? Strewn fields from wide priors, against the finds.

A new fireball comes with its trajectory and errors, and at best a rough (photometric) mass: no fragmentation
events, no strength. This test takes the falls with a published fragmentation model and finds (Hamburg, Košice,
Žďár nad Sázavou), throws the fragmentation knowledge away, and asks whether a Monte Carlo over wide ranges of the
unknowns still covers the finds:

1. **published**: the case's own meteoroid model and Monte Carlo (``scripts/analyse.py``).
2. **wide**: what a camera network gives. The trajectory and its errors, ERA5 winds and the terrain as in the case;
   a meteoroid with the generic stony defaults (density, ablation, sphere drag), the thesis cascade instead of the
   published events, the entry mass drawn log-uniformly within a factor of 10 of the published one, and the
   strength drawn log-uniformly in 0.1-10 MPa.
3. **wide, end height**: the runs of 2 whose model stops glowing within ``--tolerance`` of the observed end height.
   This is the first observation that narrows the priors, and it is in every trajectory solution.

Scores: the finds with a model stone within 250 m in some run, the mean fraction of runs that put a stone at a
find, and the median along-track position of the model stones in the mass range of the finds against that of the
finds themselves.

    python scripts/wide_priors.py
    python scripts/wide_priors.py --falls hamburg_2018 --runs 300
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import math
import os
import sys
import time

import numpy as np

import meteorfall as mf
from meteorfall.case import GENERIC_DEFAULTS
from meteorfall.diagnostics import luminous_end
from meteorfall.dynamics import FragmentDynamics
from meteorfall.strewn_field import MassRange, compare_finds

FALLS = ("hamburg_2018", "kosice_2010", "zdar_nad_sazavou_2014")
MASS_FACTOR = (0.1, 10.0)
STRENGTH_PA = (1e5, 1e7)


def wide_meteoroid(published: mf.MeteoroidProperties) -> mf.MeteoroidProperties:
    """Generic stony meteoroid of the published mass, no events; strength at the log-centre of its range."""
    density = GENERIC_DEFAULTS["bulk_density_kg_m3"]
    sphere_k = 0.58 * 1.209 * density ** (-2.0 / 3.0)  # Ceplecha's Gamma(4) A for a sphere
    return mf.MeteoroidProperties(
        mass_kg=published.mass_kg,
        shape_density_coefficient=sphere_k,
        ablation_coefficient=GENERIC_DEFAULTS["ablation_coefficient"],
        bulk_density_kg_m3=density,
        strength_pa=math.sqrt(STRENGTH_PA[0] * STRENGTH_PA[1]),
        strength_scaling_exponent=0.25,
    )


def end_heights(results, properties, atmosphere, winds, case) -> np.ndarray:
    """Model luminous end height of each run [m] (NaN when no fragment of 5 g reaches the ground), in parallel."""
    init = (properties, atmosphere, winds, case.observation.ground_height_m, case.terrain)
    workers = max(1, (os.cpu_count() or 2) - 1)
    with ProcessPoolExecutor(workers, initializer=_init_end, initargs=init) as pool:
        return np.array(list(pool.map(_end_height, results, chunksize=8)))


_END: dict = {}


def _init_end(properties, atmosphere, winds, ground_height_m, terrain) -> None:
    _END.update(properties=properties, atmosphere=atmosphere, winds=winds, ground=ground_height_m, terrain=terrain)


def _end_height(run) -> float:
    """Luminous end of one run, re-flying its ground fragments with the run's drawn mass and strength."""
    properties = _END["properties"]
    drawn = replace(properties, mass_kg=properties.mass_kg * run.inputs.get("mass_factor", 1.0),
                    strength_pa=properties.strength_pa * run.inputs.get("strength_factor", 1.0))  # fmt: skip
    wind = _END["winds"][run.inputs.get("wind_index", 0)]
    dynamics = FragmentDynamics(drawn, _END["atmosphere"], wind, _END["ground"], terrain=_END["terrain"])
    return luminous_end(run, dynamics).height_m


def score(results, case, frame, mass_range) -> dict:
    """Coverage of the finds and the along-track position of the stones in their mass range."""
    if not results:
        return {"runs": 0}
    finds = [f for f in case.recoveries if mass_range.contains(np.array([f.mass_kg]))[0]]
    comparisons = compare_finds(results, finds, frame)
    found = mf.FindScore.from_comparisons(comparisons)
    points = np.concatenate([r.impact_points for r in results])
    masses = np.concatenate([r.impact_masses for r in results])
    keep = mass_range.contains(masses)
    along, _ = frame.to_track(points[keep, 0], points[keep, 1]) if keep.any() else (np.array([np.nan]), None)
    find_along, _ = frame.to_track(np.array([f.lat_deg for f in finds]), np.array([f.lon_deg for f in finds]))
    with_stones = np.mean([mass_range.contains(r.impact_masses).any() for r in results])
    return {
        "runs": len(results),
        "with_stones": float(with_stones),
        "covered": found.covered_fraction,
        "hit": found.mean_hit_fraction,
        "model_along": float(np.median(along)),
        "model_along_p10_p90": tuple(np.nanpercentile(along, [10, 90])),
        "finds_along": float(np.median(find_along)),
        "n_finds": len(finds),
    }


def row(label: str, s: dict) -> str:
    if not s.get("runs"):
        return f"| {label} | 0 | - | - | - | - | - |"
    p10, p90 = s["model_along_p10_p90"]
    return (f"| {label} | {s['runs']} | {100 * s['with_stones']:.0f} % | {100 * s['covered']:.0f} % | "
            f"{100 * s['hit']:.1f} % | {s['model_along']:+.2f} ({p10:+.1f} to {p90:+.1f}) | {s['finds_along']:+.2f} |")  # fmt: skip


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--falls", nargs="+", default=FALLS)
    parser.add_argument("--runs", type=int, default=1000)
    parser.add_argument("--tolerance", type=float, default=3.0, help="end-height tolerance [km] (default 3)")
    parser.add_argument("--seed", type=int, default=2020)
    args = parser.parse_args()

    for name in args.falls:
        start = time.perf_counter()
        case = mf.load_case(name)
        observation = case.observation
        atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
        winds = case.winds("era5")
        frame = mf.TrackFrame.from_observation(observation)
        mass_range = MassRange(1e-3, max(0.11, max(f.mass_kg for f in case.recoveries)))
        uncertainty = case.fall_uncertainty(winds)

        published = case.meteoroid()
        runs = mf.run_monte_carlo(observation, published, atmosphere, winds[0], args.runs, seed=args.seed,
                                  uncertainty=uncertainty, terrain=case.terrain)  # fmt: skip
        wide = wide_meteoroid(published)
        wide_uncertainty = replace(uncertainty, event_pressure_factor=None, event_height_offset_m=None,
                                   mass_factor=MASS_FACTOR, strength_factor=(STRENGTH_PA[0] / wide.strength_pa,
                                                                             STRENGTH_PA[1] / wide.strength_pa))  # fmt: skip
        wide_runs = mf.run_monte_carlo(observation, wide, atmosphere, winds[0], args.runs, seed=args.seed,
                                       uncertainty=wide_uncertainty, terrain=case.terrain)  # fmt: skip
        ends = end_heights(wide_runs, wide, atmosphere, winds, case)
        observed_end = observation.end_height_m
        consistent = [r for r, h in zip(wide_runs, ends, strict=True) if abs(h - observed_end) <= args.tolerance * 1e3]

        print(f"\n## {case.title}: {len(case.recoveries)} finds, observed end {observed_end / 1e3:.1f} km, "
              f"published mass {published.mass_kg:g} kg ({time.perf_counter() - start:.0f} s)\n")
        print("| Model | Runs | Runs with stones in the finds' mass range | Finds covered (250 m) | Runs at a find (mean) "
              "| Model stones along track, median (10-90 %) [km] | Finds along track, median [km] |")
        print("|---|---|---|---|---|---|---|")
        print(row("published", score(runs, case, frame, mass_range)))
        print(row("wide", score(wide_runs, case, frame, mass_range)))
        print(row(f"wide, end within {args.tolerance:g} km", score(consistent, case, frame, mass_range)))
        finite = np.isfinite(ends)
        print(f"\nWide runs: model end height {np.nanpercentile(ends, 10) / 1e3:.1f}-{np.nanpercentile(ends, 90) / 1e3:.1f} km "
              f"(10-90 %) where stones of 5 g land ({100 * finite.mean():.0f} % of runs); "
              f"kept {len(consistent)} of {len(wide_runs)}.")  # fmt: skip
        if consistent:
            kept_mass = np.array([r.inputs["mass_factor"] for r in consistent])
            kept_strength = np.array([r.inputs["strength_factor"] for r in consistent]) * wide.strength_pa
            print(f"Kept runs: mass factor {np.percentile(kept_mass, 10):.2g}-{np.percentile(kept_mass, 90):.2g} "
                  f"(drawn {MASS_FACTOR[0]:g}-{MASS_FACTOR[1]:g}), strength {np.percentile(kept_strength, 10) / 1e6:.2g}-"
                  f"{np.percentile(kept_strength, 90) / 1e6:.2g} MPa (drawn 0.1-10).")  # fmt: skip


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    main()
