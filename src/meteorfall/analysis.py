"""Analyse a meteorite fall end to end: strewn field, orbit, origin, figures and report.

:func:`run_analysis` runs the model for a fall in ``data/<fall>/``:

* **Strewn field.** With a meteoroid model: the full flight with its
  fragmentation events. With only a published release point: the dark flight
  of stones from it. Each Monte Carlo run draws the inputs the case file lists.
* **Orbit.** The Ceplecha (1987) reduction, with clones drawn from the
  trajectory errors, and the source-region labels.

:func:`make_figures`, :func:`save_results` and :func:`render_report` turn the
result into the files of ``results/<fall>/``. ``scripts/analyse.py`` is the
command line.
"""

from dataclasses import dataclass, field
from datetime import datetime, timezone
import json
import math
from pathlib import Path
from string import Template
import subprocess

import numpy as np

from . import __version__
from .atmosphere import AtmosphereTable
from .case import Case, check_inputs
from .cases import MeteoroidProperties
from .diagnostics import Breakup, LuminousEnd, breakup_table, luminous_end
from .dynamics import FragmentDynamics
from .frames import EarthEphemeris
from .kepler import KeplerianElements
from .orbit import GeocentricRadiant, OrbitSamples, geocentric_radiant, orbit_from_entry, orbit_monte_carlo
from .simulation import FallResult, MassBudget, run_monte_carlo
from .source_region import JUPITER_RESONANCES_AU, SourceRegionSummary, neo_group, tisserand_jupiter
from .wind import perturbed_wind
from .strewn_field import (
    FindComparison,
    FindScore,
    MassAndPosition,
    MassRange,
    MonteCarloSummary,
    TrackFrame,
    compare_finds,
    mass_and_position,
    representative_run,
)

TEMPLATE_PATH = Path(__file__).parent / "templates" / "report.md"
"""The report template: Markdown with ``${...}`` placeholders, filled by :func:`render_report`."""

FIGURES = {
    "strewn_field": "strewn_field.png",
    "atmospheric_trajectory": "atmospheric_trajectory.png",
    "heliocentric_orbit": "heliocentric_orbit.png",
    "source_region": "source_region.png",
    "orbit_uncertainty": "orbit_uncertainty.png",
    "approach": "approach.gif",
}
"""The fixed set of figures of a report, in ``results/<fall>/figures/``."""


@dataclass(frozen=True)
class AnalysisOptions:
    """Settings of an analysis.

    Attributes:
        runs (int): Monte Carlo falls.
        clones (int): Orbit clones.
        wind (str): "era5" (default), "gfs" or "sounding".
        wind_error (bool): Draw the error of the wind in each run (the case's
            ``monte_carlo.wind_error``, issue #4); False takes the wind as it is.
        meteoroid (str | None): Meteoroid variant of the case (default: the first).
        flat (bool): Flat ground instead of the terrain.
        seed (int): Root random seed.
        fetch (bool): Download missing ERA5 and terrain data (only when there is a strewn field to compute).
        animation (bool): Make the approach animation.
        quick (bool): 4 runs, at most 1000 clones and a short animation, for a check.
    """

    runs: int = 1000
    clones: int = 10000
    wind: str = "era5"
    wind_error: bool = True
    meteoroid: str | None = None
    flat: bool = False
    seed: int = 2020
    fetch: bool = True
    animation: bool = True
    quick: bool = False


@dataclass
class Analysis:
    """Everything an analysis computed, for the figures, the saved results and the report."""

    case: Case
    options: AnalysisOptions
    mode: str  # "full flight", "dark flight from release" or "orbit only"
    absent_inputs: list[str]
    configuration: str
    figure_note: str
    atmosphere: AtmosphereTable
    winds: tuple
    terrain: object
    frame: TrackFrame
    mass_range: MassRange
    radiant: GeocentricRadiant
    elements: KeplerianElements
    clones: OrbitSamples | None
    source: SourceRegionSummary
    properties: MeteoroidProperties | None = None
    results: list[FallResult] = field(default_factory=list)
    representative: int | None = None
    breakups: list[Breakup] = field(default_factory=list)
    luminous: LuminousEnd | None = None
    budget: MassBudget | None = None
    field_summary: MonteCarloSummary | None = None
    comparisons: list[FindComparison] = field(default_factory=list)
    score: FindScore | None = None
    mass_position: MassAndPosition | None = None
    scores_by_wind: dict = field(default_factory=dict)
    sensitivity: dict = field(default_factory=dict)
    seconds: dict = field(default_factory=dict)


# Running ---------------------------------------------------------------------------------


def _dynamics(analysis: "Analysis", run: FallResult) -> FragmentDynamics:
    """Dynamics of one run (its wind with its error, the terrain) for re-integrating its fragments."""
    from .release import wind_site

    wind = analysis.winds[run.inputs.get("wind_index", 0)]
    if analysis.mode == "full flight":
        site = (analysis.case.observation.end_lat_deg, analysis.case.observation.end_lon_deg)
    else:
        site = wind_site(analysis.case.release_points)
    wind = perturbed_wind(wind, run.inputs, *site)  # as the Monte Carlo drew it; unchanged without a wind error
    if analysis.properties is not None:
        properties = analysis.properties
    else:
        stones = analysis.case.release_points[0].stones  # the reference K of the stones (drag factors are per stone)
        properties = MeteoroidProperties(1.0, stones.shape_density_coefficient, stones.ablation_coefficient,
                                         stones.bulk_density_kg_m3, math.inf, 0.25)  # fmt: skip
    return FragmentDynamics(properties, analysis.atmosphere, wind, analysis.case.observation.ground_height_m,
                            terrain=analysis.terrain)  # fmt: skip


def _median_along(result: FallResult, frame: TrackFrame, mass_range: MassRange) -> float:
    keep = mass_range.contains(result.impact_masses)
    if not keep.any():
        return float("nan")
    along, _ = frame.to_track(result.impact_points[keep, 0], result.impact_points[keep, 1])
    return float(np.median(along))


def run_analysis(case: Case, options: AnalysisOptions = AnalysisOptions(), log=print) -> Analysis:
    """Run the strewn field and the orbit of a fall.

    Args:
        case (Case): The fall.
        options (AnalysisOptions): Settings.
        log (callable): Progress messages.

    Returns:
        Analysis: The results.
    """
    import time

    from .case import ensure_inputs
    from .release import release_monte_carlo

    absent = check_inputs(case)
    strewn_field = bool(case.meteoroid_variants) or case.dark_flight_release is not None  # else the orbit only
    if options.fetch and strewn_field:
        ensure_inputs(case, wind=options.wind == "era5", log=log)
    observation = case.observation
    n_runs = 4 if options.quick else options.runs
    atmosphere = AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    winds = case.winds(options.wind) if strewn_field else ()
    terrain = None if options.flat or not strewn_field else case.terrain
    frame = TrackFrame.from_observation(observation)
    largest_find = max((f.mass_kg for f in case.recoveries), default=0.0) if "recoveries" in case.config else 0.0
    mass_range = MassRange(1e-3, max(0.11, largest_find))
    ground = "terrain" if terrain is not None else f"flat ground at {observation.ground_height_m:.0f} m"
    short_ground = "terrain" if terrain is not None else "flat ground"
    seconds = {}

    if case.meteoroid_variants:
        mode = "full flight"
        variant = options.meteoroid or case.meteoroid_variants[0]
        properties = case.meteoroid(variant)
        configuration = f"meteoroid '{variant}', {options.wind.upper()} wind, {ground}, {n_runs} runs with sampled inputs"
        figure_note = f"{variant}, {options.wind.upper()}, {short_ground}, sampled inputs"
    elif case.dark_flight_release is not None:
        mode = "dark flight from release"
        properties = None
        points = case.release_points
        n_stones = sum(p.stones.stones_per_run for p in points)
        where = "the published release point" if len(points) == 1 else f"{len(points)} published release points"
        configuration = (f"{n_stones} stones per run from {where}, "
                         f"{options.wind.upper()} wind, {ground}, {n_runs} runs")  # fmt: skip
        figure_note = f"stones from {where.replace('the published ', '').replace('published ', '')}, {options.wind.upper()}, {short_ground}"
    else:
        mode, properties, configuration = "orbit only", None, "orbit only (no meteoroid model or release point)"
        figure_note = ""
    log(f"{case.title}: {mode}; {configuration}")

    # Orbit
    start = time.perf_counter()
    ephemeris = EarthEphemeris.default()
    radiant = geocentric_radiant(observation)
    elements = orbit_from_entry(observation, ephemeris)
    clones = None
    if case.trajectory_uncertainty is not None:
        clones = orbit_monte_carlo(observation, case.trajectory_uncertainty, ephemeris,
                                   n_samples=min(options.clones, 1000) if options.quick else options.clones, seed=options.seed)  # fmt: skip
        source = clones.source_region()
    else:
        source = SourceRegionSummary.from_elements(
            [elements.semi_major_axis_km / 1.495978707e8], [elements.eccentricity], [elements.inclination_rad]
        )
    seconds["orbit"] = time.perf_counter() - start

    analysis = Analysis(case, options, mode, absent, configuration, figure_note, atmosphere, winds, terrain, frame, mass_range,
                        radiant, elements, clones, source, properties, seconds=seconds)  # fmt: skip
    if mode == "orbit only":
        return analysis

    # Strewn field
    start = time.perf_counter()
    if mode == "full flight":
        results = run_monte_carlo(observation, properties, atmosphere, winds[0], n_runs=n_runs, seed=options.seed,
                                  uncertainty=case.fall_uncertainty(winds, options.wind_error), terrain=terrain)  # fmt: skip
    else:
        results = release_monte_carlo(case.release_points, atmosphere, winds, n_runs, seed=options.seed, terrain=terrain,
                                      wind_error=case.wind_error if options.wind_error else None)  # fmt: skip
    seconds["monte_carlo"] = time.perf_counter() - start
    analysis.results = results
    analysis.representative = representative_run(results, frame, mass_range)
    run = results[analysis.representative]
    if mode == "full flight":
        analysis.breakups = breakup_table(run, atmosphere)
        analysis.luminous = luminous_end(run)
        analysis.budget = run.mass_budget()
    analysis.field_summary = MonteCarloSummary.from_results(results, frame, mass_range)
    if "recoveries" in case.config:
        analysis.comparisons = compare_finds(results, case.recoveries, frame)
        analysis.score = FindScore.from_comparisons(analysis.comparisons)
        analysis.mass_position = mass_and_position(results, case.recoveries, frame)
        if len(winds) > 1:
            for index, epoch in enumerate(case.wind_times_utc):
                group = [r for r in results if r.inputs.get("wind_index") == index]
                if group:
                    analysis.scores_by_wind[f"{epoch:%H:%M} UTC"] = (
                        len(group), FindScore.from_comparisons(compare_finds(group, case.recoveries, frame))
                    )
    medians = np.array([_median_along(r, frame, mass_range) for r in results])
    valid = np.isfinite(medians)
    for name in sorted({key for r in results for key in r.inputs}):
        values = np.array([r.inputs[name] for r in results], dtype=float)
        if valid.sum() > 2 and np.ptp(values[valid]) > 0:
            analysis.sensitivity[name] = float(np.corrcoef(values[valid], medians[valid])[0, 1])
    analysis.sensitivity["run-to-run spread of the median along-track position [km]"] = float(np.std(medians[valid]))
    return analysis


# Figures ------------------------------------------------------------------------------------


def make_figures(analysis: Analysis, figures_dir: Path, log=print) -> dict[str, Path]:
    """Draw the fixed set of figures of the report.

    Args:
        analysis (Analysis): The results.
        figures_dir (Path): Output folder.
        log (callable): Progress messages.

    Returns:
        dict[str, Path]: Path of each figure drawn, by name (see :data:`FIGURES`).
    """
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import animation
    import matplotlib.pyplot as plt

    from .constants import AU_KM
    from .ephemeris import PLANETS, PlanetEphemeris
    from .plotting import (
        ApproachAnimator,
        OrbitSolution,
        Storyboard,
        build_approach_scene,
        plot_atmospheric_trajectory,
        plot_heliocentric_orbit,
        plot_orbit_samples,
        plot_source_region,
        plot_strewn_field,
        reintegrate_fragments,
    )

    case = analysis.case
    observation = case.observation
    source = case.config.get("short_reference", "published")
    figures_dir.mkdir(parents=True, exist_ok=True)
    paths = {}

    def save(figure, name):
        path = figures_dir / FIGURES[name]
        figure.savefig(path, dpi=200)
        plt.close(figure)
        paths[name] = path

    orbits = [OrbitSolution("Model", analysis.elements)]
    reference = case.reference_orbit
    if reference is not None:
        orbits.append(
            OrbitSolution(
                label=source,
                elements=KeplerianElements(reference["a"][0] * AU_KM, reference["e"][0], math.radians(reference["i"][0]),
                                           math.radians(reference["raan"][0]), math.radians(reference["argp"][0]),
                                           math.nan),  # fmt: skip
                sigma_a_au=reference["a"][1],
                sigma_e=reference["e"][1],
                sigma_i_deg=reference["i"][1],
            )
        )
    planets = PlanetEphemeris.default()
    epoch = observation.epoch_utc
    tracks = {name: planets.orbit_track(name, epoch) for name in PLANETS}
    positions = {name: planets.heliocentric_ecliptic(name, [epoch])[0] for name in PLANETS}
    save(plot_heliocentric_orbit(orbits, tracks, positions, epoch), "heliocentric_orbit")
    save(plot_source_region(orbits, samples=analysis.clones), "source_region")
    if analysis.clones is not None:
        save(plot_orbit_samples(analysis.clones, orbits), "orbit_uncertainty")
    if not analysis.results:
        return paths

    run = analysis.results[analysis.representative]
    fragment_paths = reintegrate_fragments(run, _dynamics(analysis, run))
    recoveries = case.recoveries if "recoveries" in case.config else []
    min_mass = 1e-3 if analysis.mode == "full flight" else None  # release mode follows every stone to the ground
    save(plot_strewn_field(analysis.results, recoveries, observation, analysis.frame, min_mass, f"Recovered, {source}",
                           note=analysis.figure_note, terrain=analysis.terrain), "strewn_field")  # fmt: skip
    note = f"Run {analysis.representative} of {len(analysis.results)}, the one closest to the median field."
    if analysis.mode == "dark flight from release":
        heights = sorted({f"{p.release.height_m / 1e3:.1f}" for p in case.release_points})
        note += f" Stones released at {', '.join(heights)} km; time from the release."
    save(plot_atmospheric_trajectory(fragment_paths, observation, analysis.frame, f"Observed, {source}", note=note),
         "atmospheric_trajectory")  # fmt: skip

    if analysis.options.animation:
        log("Drawing the animation")
        quick = analysis.options.quick
        storyboard = (Storyboard(heliocentric_frames=8, zoom_frames=6, geocentric_frames=6, descent_frames=6,
                                 fall_frames=8, field_frames=6, hold_frames=2) if quick else Storyboard())  # fmt: skip
        scene = build_approach_scene(
            observation, analysis.elements, planets, fragment_paths,
            np.concatenate([r.impact_points for r in analysis.results]),
            np.concatenate([r.impact_masses for r in analysis.results]), len(analysis.results), recoveries,
            storyboard, planets.name, title=case.config.get("animation_title"), site=case.config.get("site", "the fall site"),
        )  # fmt: skip
        animator = ApproachAnimator(scene)
        path = figures_dir / FIGURES["approach"]
        animator.animation().save(path, writer=animation.PillowWriter(fps=scene.storyboard.fps), dpi=100)
        plt.close(animator.figure)
        paths["approach"] = path
    return paths


# Saved results ------------------------------------------------------------------------------


def _summary(analysis: Analysis) -> dict:
    """Key numbers of the analysis, for summary.json and the report."""
    a_au = analysis.elements.semi_major_axis_km / 1.495978707e8
    e = analysis.elements.eccentricity
    i_deg = math.degrees(analysis.elements.inclination_rad)
    summary = {
        "fall": analysis.case.name,
        "title": analysis.case.title,
        "mode": analysis.mode,
        "configuration": analysis.configuration,
        "orbit": {
            "a_au": a_au,
            "e": e,
            "i_deg": i_deg,
            "raan_deg": math.degrees(analysis.elements.raan_rad) % 360.0,
            "argp_deg": math.degrees(analysis.elements.argument_of_periapsis_rad) % 360.0,
            "q_au": a_au * (1 - e),
            "aphelion_au": a_au * (1 + e),
            "tisserand_jupiter": tisserand_jupiter(a_au, e, math.radians(i_deg)),
            "neo_group": str(neo_group(a_au, e)[0]),
            "geocentric_speed_km_s": analysis.radiant.geocentric_speed_m_s / 1e3,
            "geocentric_radiant_ra_dec_deg": list(analysis.radiant.geocentric_ra_dec_deg),
        },
        "source_region": {
            "neo_groups": analysis.source.group_fractions,
            "belt_zones_of_present_a": analysis.source.zone_fractions,
            "tisserand_median": analysis.source.tisserand_median,
            "tisserand_std": analysis.source.tisserand_std,
            "fraction_tisserand_below_3": analysis.source.fraction_comet_like,
        },
    }
    if analysis.clones is not None:
        summary["orbit_clones"] = {name: {"median": m, "std": s} for name, (m, s) in analysis.clones.statistics().items()}
    if analysis.field_summary is not None:
        field_stats = analysis.field_summary.field
        summary["strewn_field"] = {
            "runs": analysis.field_summary.n_runs,
            "ground_fragments_per_run": analysis.field_summary.ground_fragments_per_run,
            "ground_mass_per_run_kg": analysis.field_summary.ground_mass_per_run_kg,
            "largest_fragment_kg": analysis.field_summary.largest_fragment_kg,
            "mass_range_kg": [analysis.mass_range.low_kg, analysis.mass_range.high_kg],
            "median_along_km": field_stats.median_along_km,
            "mean_cross_km": field_stats.mean_cross_km,
            "cross_spread_km": field_stats.spread_cross_km,
            "along_km_per_decade": field_stats.along_km_per_decade,
            "representative_run": analysis.representative,
            "sensitivity": analysis.sensitivity,
        }
    if analysis.luminous is not None:
        summary["luminous_end_km"] = analysis.luminous.height_m / 1e3
    if analysis.score is not None:
        summary["finds"] = {
            "n_compared": analysis.score.n_finds,
            "covered_fraction": analysis.score.covered_fraction,
            "mean_hit_fraction": analysis.score.mean_hit_fraction,
            "median_log10_mass_ratio": analysis.score.median_log_mass_ratio,
            **({"found_median_mass_kg": analysis.mass_position.found_median_mass_kg,
                "model_median_mass_kg": analysis.mass_position.model_median_mass_kg,
                "along_offset_of_found_masses_km": analysis.mass_position.along_offset_km,
                "cross_offset_of_found_masses_km": analysis.mass_position.cross_offset_km}
               if analysis.mass_position is not None else {}),
        }
    return summary


def save_results(analysis: Analysis, out_dir: Path) -> dict[str, Path]:
    """Save the full results compactly: ``results.npz`` (arrays) and ``summary.json`` (key numbers).

    ``results.npz`` holds every ground stone of every run (latitude, longitude,
    mass, run index), the inputs drawn for each run, the representative run,
    and the elements of the orbit clones.
    """
    arrays = {}
    if analysis.results:
        points = [r.impact_points for r in analysis.results]
        masses = [r.impact_masses for r in analysis.results]
        arrays["impact_lat_deg"] = np.concatenate([p[:, 0] for p in points]).astype(np.float32)
        arrays["impact_lon_deg"] = np.concatenate([p[:, 1] for p in points]).astype(np.float64)
        arrays["impact_mass_kg"] = np.concatenate(masses).astype(np.float32)
        arrays["impact_run"] = np.concatenate([np.full(len(m), k, dtype=np.int32) for k, m in enumerate(masses)])
        arrays["representative_run"] = np.array(analysis.representative)
        for name in sorted({key for r in analysis.results for key in r.inputs}):
            arrays[f"run_{name}"] = np.array([r.inputs.get(name, np.nan) for r in analysis.results], dtype=float)
    if analysis.clones is not None:
        for name, values in (("a_au", analysis.clones.a_au), ("e", analysis.clones.eccentricity),
                             ("i_deg", analysis.clones.inclination_deg), ("raan_deg", analysis.clones.raan_deg),
                             ("argp_deg", analysis.clones.argp_deg)):  # fmt: skip
            arrays[f"orbit_clone_{name}"] = np.asarray(values, dtype=np.float64)
    paths = {"results": out_dir / "results.npz", "summary": out_dir / "summary.json"}
    np.savez_compressed(paths["results"], **arrays)
    paths["summary"].write_text(json.dumps(_summary(analysis), indent=2, default=float) + "\n", encoding="utf-8")
    return paths


# Report ---------------------------------------------------------------------------------------


def _table(header: list[str], rows: list[list]) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def _figure(paths: dict, name: str, caption: str) -> str:
    return f"![{caption}](figures/{FIGURES[name]})\n\n*{caption}*" if name in paths else ""


def _commit() -> str:
    try:
        output = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=10,
                                cwd=Path(__file__).parent)  # fmt: skip
        return output.stdout.strip() or "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


GROUP_MEANING = {
    "Apollo": "crosses the Earth's orbit from outside",
    "Aten": "crosses the Earth's orbit from inside",
    "Atira": "inside the Earth's orbit",
    "Amor": "approaches the Earth's orbit from outside",
    "not NEO": "not a near-Earth orbit",
}

INPUT_LABELS = {
    "slope_offset_deg": "radiant elevation",
    "azimuth_offset_deg": "radiant azimuth",
    "speed_offset_m_s": "entry speed",
    "wind_index": "wind time",
    "wind_speed_factor": "wind speed factor",
    "wind_direction_offset_deg": "wind direction",
    "wind_east_offset_m_s": "east wind offset",
    "wind_north_offset_m_s": "north wind offset",
    "event_height_offset_m": "heights of the fragmentation events",
    "event_pressure_factor": "pressures of the fragmentation events",
    "release_lat_offset_deg": "release latitude",
    "release_lon_offset_deg": "release longitude",
    "release_height_offset_m": "release height",
    "release_speed_offset_m_s": "release speed",
    "release_azimuth_offset_deg": "release azimuth",
    "release_elevation_offset_deg": "release elevation",
}


ZONE_LABELS = {
    "inner": "inner belt zone (nu6 to 3:1)",
    "middle": "middle belt zone (3:1 to 5:2)",
    "outer": "outer belt zone (5:2 to 2:1)",
    "inside nu6": "region inside the belt's inner edge (nu6, a < 2.1 AU)",
    "beyond 2:1": "region beyond the 2:1 resonance (a > 3.28 AU)",
}


def _lat_lon(lat: float, lon: float) -> str:
    return f"{abs(lat):.4f} deg {'N' if lat >= 0 else 'S'}, {abs(lon):.4f} deg {'E' if lon >= 0 else 'W'}"


def _fmt_mass(kg: float) -> str:
    if not np.isfinite(kg):
        return "-"
    return f"{kg * 1e3:.3g} g" if kg < 1.0 else f"{kg:.3g} kg"


def render_report(analysis: Analysis, figures: dict[str, Path]) -> str:
    """Fill the report template (:data:`TEMPLATE_PATH`) with the results."""
    case = analysis.case
    observation = case.observation
    summary = _summary(analysis)
    orbit = summary["orbit"]
    material = case.material
    recoveries = case.recoveries if "recoveries" in case.config else []
    source_label = case.config.get("short_reference", "published")

    # Summary bullets
    bullets = [
        f"**Orbit:** {orbit['neo_group']} ({GROUP_MEANING.get(orbit['neo_group'], '')}), a = {orbit['a_au']:.3f} AU, e = {orbit['e']:.3f}, "
        f"i = {orbit['i_deg']:.2f} deg; Tisserand parameter T_J = {analysis.source.tisserand_median:.3f}"
        + (f" +- {analysis.source.tisserand_std:.3f} ({100 * analysis.source.fraction_comet_like:.0f} % of the clones below 3)."
           if analysis.clones is not None else "."),
        "**Origin:** the present semi-major axis lies in the "
        + ", or the ".join(f"{ZONE_LABELS.get(zone, zone)} ({100 * f:.0f} % of the clones)"
                           for zone, f in sorted(analysis.source.zone_fractions.items(), key=lambda kv: -kv[1]))
        + "; a hint, not a source (section 6).",
    ]  # fmt: skip
    if analysis.field_summary is not None:
        stats = analysis.field_summary.field
        bullets.append(
            (f"**Strewn field:** {analysis.field_summary.ground_fragments_per_run:.0f} stones and "
             f"{analysis.field_summary.ground_mass_per_run_kg:.2f} kg on the ground per run, largest "
             f"{_fmt_mass(analysis.field_summary.largest_fragment_kg)}; " if analysis.mode == "full flight" else
             f"**Strewn field:** {analysis.field_summary.ground_fragments_per_run:.0f} stones released per run, sampled "
             "over the published mass ranges; ")
            + f"stones of {_fmt_mass(analysis.mass_range.low_kg)}-"
            f"{_fmt_mass(analysis.mass_range.high_kg)} centred {stats.median_along_km:+.2f} km along and "
            f"{stats.mean_cross_km:+.2f} km across the track from the end point."
        )
    if analysis.score is not None:
        bullets.append(
            f"**Finds:** {analysis.score.n_finds} finds of 1 g or more; {100 * analysis.score.covered_fraction:.0f} % have "
            f"model stones within 250 m in some run ({100 * analysis.score.mean_hit_fraction:.0f} % of runs on average); "
            f"where they were found, the model's stones are {10 ** -analysis.score.median_log_mass_ratio:.2g} times "
            "the found mass (median)."
            if np.isfinite(analysis.score.median_log_mass_ratio) else
            f"**Finds:** {analysis.score.n_finds} finds of 1 g or more; no model stone lands within 250 m of any."
        )  # fmt: skip
    if analysis.luminous is not None and np.isfinite(analysis.luminous.height_m):
        bullets.append(
            f"**Luminous end:** model fragments glow down to {analysis.luminous.height_m / 1e3:.1f} km "
            f"(observed: {observation.end_height_m / 1e3:.2f} km)."
        )
    if material.get("class"):
        bullets.append(f"**Material:** {material['class']}.")

    # 1. Fireball
    slope, azimuth = observation.radiant_slope_azimuth_deg
    unc = case.trajectory_uncertainty
    ra_app, dec_app = analysis.radiant.apparent_ra_dec_deg
    ra_geo, dec_geo = analysis.radiant.geocentric_ra_dec_deg
    fireball = _table(
        ["Quantity", "Value", "1 sigma"],
        [
            ["Start (lat, lon, height)", f"{_lat_lon(observation.start_lat_deg, observation.start_lon_deg)}, "
                                         f"{observation.start_height_m / 1e3:.2f} km", ""],
            ["End (lat, lon, height)", f"{_lat_lon(observation.end_lat_deg, observation.end_lon_deg)}, "
                                       f"{observation.end_height_m / 1e3:.2f} km", ""],
            ["Entry speed (Earth-fixed)", f"{observation.entry_speed_m_s / 1e3:.2f} km/s",
             f"{unc.speed_m_s / 1e3:.3f} km/s" if unc else "-"],
            ["Radiant elevation, azimuth (at the end point)", f"{slope:.2f} deg, {azimuth:.2f} deg",
             f"{unc.slope_deg:g} deg, {unc.azimuth_deg:g} deg" if unc else "-"],
            ["Apparent radiant (RA, Dec)", f"{ra_app:.2f} deg, {dec_app:.2f} deg", ""],
            ["Geocentric radiant (RA, Dec)", f"{ra_geo:.2f} deg, {dec_geo:.2f} deg", ""],
            ["Geocentric speed v_g", f"{analysis.radiant.geocentric_speed_m_s / 1e3:.3f} km/s", ""],
            ["Zenith attraction", f"{analysis.radiant.zenith_attraction_deg:.2f} deg", ""],
        ],
    )  # fmt: skip

    # 2. Flight
    if analysis.mode == "full flight":
        main = [b for b in analysis.breakups if b.main_body]
        rows = [[f"{b.height_m / 1e3:.1f} km", f"{b.dynamic_pressure_pa / 1e6:.2f} MPa", f"{b.speed_m_s / 1e3:.1f} km/s",
                 _fmt_mass(b.mass_kg), _fmt_mass(b.dust_kg)] for b in main]  # fmt: skip
        events = [e for e in analysis.properties.events]
        others = len(analysis.breakups) - len(main)
        flight = (
            "Fragmentation of the main body in the representative run"
            + (f" ({others} further breakups of shed fragments):\n\n" if others else ":\n\n")
            + _table(["Height", "Dynamic pressure", "Speed", "Mass before", "Released as dust"], rows)
            + "\n\n"
        ) if events else f"Thesis cascade of binary breakups: {len(analysis.breakups)} breakups in the representative run.\n\n"
        if analysis.luminous is not None:
            flight += (f"The fragments glow (faster than 3 km/s) down to {analysis.luminous.height_m / 1e3:.1f} km; "
                       f"the observed luminous trajectory ends at {observation.end_height_m / 1e3:.2f} km. ")  # fmt: skip
        if analysis.budget is not None:
            b = analysis.budget
            flight += (f"Mass budget of the run: {b.initial:.1f} kg at entry, {b.ground:.2f} kg on the ground, "
                       f"{b.vapour:.1f} kg ablated, {b.dust:.1f} kg released as dust.")  # fmt: skip
    elif analysis.mode == "dark flight from release":
        rows = [[p.label, _lat_lon(p.release.lat_deg, p.release.lon_deg), f"{p.release.height_m / 1e3:.1f} km",
                 f"{p.release.speed_m_s / 1e3:.1f} km/s", p.stones.stones_per_run,
                 f"{_fmt_mass(p.stones.mass_range_kg[0])}-{_fmt_mass(p.stones.mass_range_kg[1])}",
                 f"{p.stones.drag_factor_range[0]:g}-{p.stones.drag_factor_range[1]:g}"]
                for p in case.release_points]  # fmt: skip
        flight = ("No fragmentation model: stones are released where the published analysis says they left the luminous "
                  "flight, each point perturbed within its errors, with masses drawn log-uniform in the range and a "
                  "drag factor each (times the stones' own K, a sphere's unless the case gives another):\n\n"
                  + _table(["Release", "Position", "Height", "Speed", "Stones per run", "Masses", "Drag factor"], rows))  # fmt: skip
    else:
        flight = "Not computed: the case has no meteoroid model and no release point."

    # 3. Field
    if analysis.field_summary is not None:
        stats = analysis.field_summary.field
        found = None
        if recoveries:
            from .strewn_field import recovered_statistics

            found = recovered_statistics(recoveries, analysis.frame, analysis.mass_range)
        rows = [
            ["Stones on the ground per run", f"{analysis.field_summary.ground_fragments_per_run:.1f}", f"{len(recoveries)} found"],
            ["Mass on the ground per run", f"{analysis.field_summary.ground_mass_per_run_kg:.2f} kg"
             + (" (stones sampled over a mass range: not a mass budget)" if analysis.mode == "dark flight from release" else ""),
             f"{sum(f.mass_kg for f in recoveries):.3f} kg found"],
            ["Largest stone (median over runs)", _fmt_mass(analysis.field_summary.largest_fragment_kg),
             _fmt_mass(max((f.mass_kg for f in recoveries), default=float("nan")))],
            ["Median along-track position", f"{stats.median_along_km:+.2f} km", f"{found.median_along_km:+.2f} km" if found else "-"],
            ["Mean cross-track position", f"{stats.mean_cross_km:+.2f} km", f"{found.mean_cross_km:+.2f} km" if found else "-"],
            ["Cross-track spread", f"{stats.spread_cross_km:.2f} km", f"{found.spread_cross_km:.2f} km" if found else "-"],
            ["Along-track shift per decade of mass", f"{stats.along_km_per_decade:.2f} km", f"{found.along_km_per_decade:.2f} km" if found else "-"],
        ]  # fmt: skip
        field_text = (f"Configuration: {analysis.configuration}. Positions in the track frame: origin below the end of the "
                      f"luminous trajectory, along-track positive in the direction of flight (azimuth "
                      f"{analysis.frame.azimuth_deg:.0f} deg), cross-track positive to the left. Statistics of stones of "
                      f"{_fmt_mass(analysis.mass_range.low_kg)} to {_fmt_mass(analysis.mass_range.high_kg)}.\n\n")  # fmt: skip
        field_text += _table(["", "Model", "Finds"], rows)
        field_text += "\n\nWhat moves the field (correlation of each run's drawn input with its median along-track position):\n\n"
        field_text += "\n".join(f"- {INPUT_LABELS.get(name, name)}: {value:+.2f}" if "spread" not in name else f"- {name}: {value:.2f}"
                                for name, value in analysis.sensitivity.items())  # fmt: skip
    else:
        field_text = "Not computed: the case has no meteoroid model and no release point."

    # 4. Finds
    if analysis.comparisons:
        rows = [[c.meteorite.found_on.isoformat() if c.meteorite.found_on else "not published", _fmt_mass(c.meteorite.mass_kg), f"{c.along_km:+.2f}", f"{c.cross_km:+.2f}",
                 f"{100 * c.hit_fraction:.0f} %", _fmt_mass(c.model_mass_kg),
                 f"{c.log_mass_ratio:+.2f}" if np.isfinite(c.log_mass_ratio) else "-"]
                for c in sorted(analysis.comparisons, key=lambda c: c.along_km)]  # fmt: skip
        finds = ("The finds are not a complete sample: searches cover some places and not others, and small stones are "
                 "rarely found. Each find is therefore compared with the model stones that land within 250 m of it: does "
                 "the model put stones there, and of what mass? A model stone where nothing was found is no evidence "
                 "against the model.\n\n")  # fmt: skip
        finds += _table(["Found on", "Mass", "Along [km]", "Cross [km]", "Runs with a stone within 250 m",
                         "Model mass there (median)", "log10(found / model)"], rows)  # fmt: skip
        mp = analysis.mass_position
        if mp is not None:
            finds += (
                "\n\n**Masses and positions, separated.** The model mass at a find mixes two things: the field is sorted "
                "by mass, so a field that is shifted puts heavier or lighter stones where the finds are.\n\n"
                + _table(["", "Model", "Finds"], [
                    ["Median mass of the stones of 1 g or more", _fmt_mass(mp.model_median_mass_kg), _fmt_mass(mp.found_median_mass_kg)],
                    ["Where the model puts stones of each found mass, minus where it was found (median)",
                     f"{mp.along_offset_km:+.2f} km along, {mp.cross_offset_km:+.2f} km across", "-"],
                ])
            )  # fmt: skip
        skipped = len(recoveries) - len(analysis.comparisons)
        if skipped:
            finds += f"\n\n{skipped} finds lighter than 1 g are not compared (the model follows stones of 1 g and more)."
        if analysis.scores_by_wind:
            finds += "\n\nBy wind time:\n\n" + _table(
                ["Wind", "Runs", "Finds covered", "Runs with a stone at a find", "Median log10(found / model)"],
                [[label, n, f"{100 * s.covered_fraction:.0f} %", f"{100 * s.mean_hit_fraction:.0f} %",
                  f"{s.median_log_mass_ratio:+.2f}"] for label, (n, s) in analysis.scores_by_wind.items()],
            )  # fmt: skip
    elif recoveries:
        finds = f"{len(recoveries)} finds; no strewn field was computed to compare with."
    else:
        finds = "No recovered meteorites are listed for this fall."

    # 5. Orbit
    reference = case.reference_orbit or {}
    names = [("a", "a [AU]", 4), ("e", "e", 4), ("i", "i [deg]", 3), ("raan", "Omega [deg]", 3), ("argp", "omega [deg]", 3),
             ("q", "q [AU]", 4), ("Q", "Q [AU]", 3), ("T_J", "T_J", 3)]  # fmt: skip
    nominal = {"a": orbit["a_au"], "e": orbit["e"], "i": orbit["i_deg"], "raan": orbit["raan_deg"], "argp": orbit["argp_deg"],
               "q": orbit["q_au"], "Q": orbit["aphelion_au"], "T_J": orbit["tisserand_jupiter"]}  # fmt: skip
    clone_stats = analysis.clones.statistics() if analysis.clones is not None else {}
    rows = []
    for key, label, digits in names:
        row = [label, f"{nominal[key]:.{digits}f}"]
        row.append(f"{clone_stats[key][0]:.{digits}f} +- {clone_stats[key][1]:.{digits}f}" if key in clone_stats else "-")
        row.append(f"{reference[key][0]:g} +- {reference[key][1]:g}" if key in reference else "-")
        rows.append(row)
    orbit_text = ("Heliocentric elements (J2000 ecliptic) before the encounter, from the Ceplecha (1987) reduction with the "
                  "meteoroid at the Earth's position; clones drawn from the trajectory errors.\n\n")  # fmt: skip
    orbit_text += _table(["Element", "Model", "Clones (median +- sd)", source_label], rows)

    # 6. Origin
    distances = sorted(((abs(orbit["a_au"] - a), name, orbit["a_au"] - a) for name, a in JUPITER_RESONANCES_AU.items()))[:2]
    origin = "\n".join([
        f"- **Near-Earth object group:** " + ", ".join(f"{g} {100 * f:.0f} %" for g, f in analysis.source.group_fractions.items()) + ".",
        f"- **Tisserand parameter with respect to Jupiter:** {analysis.source.tisserand_median:.3f}"
        + (f" +- {analysis.source.tisserand_std:.3f}; {100 * analysis.source.fraction_comet_like:.0f} % of the clones below 3 "
           "(the Jupiter-family-comet side)." if analysis.clones is not None else "."),
        "- **Belt zone of the present semi-major axis:** " + ", ".join(
            f"{ZONE_LABELS.get(zone, zone)} {100 * f:.0f} %" for zone, f in sorted(analysis.source.zone_fractions.items(), key=lambda kv: -kv[1])) + ".",
        "- **Nearest Jupiter resonances:** " + "; ".join(f"{name} at {d:+.3f} AU" for _, name, d in distances) + ".",
        "",
        "The belt zone of the present orbit is a hint, not an origin: after a body leaves the belt through a resonance, "
        "close encounters with the terrestrial planets change its semi-major axis. Escape-route probabilities need a "
        "near-Earth-object population model, which is not yet part of this analysis; the meteorite class is a prior "
        "the dynamics do not know (a stony meteorite on an orbit with T_J < 3 is still asteroidal). See docs/origin.md.",
    ])  # fmt: skip

    # 7. Material
    keys = {"class": "Class", "cosmic_ray_exposure_age_myr": "Cosmic-ray exposure age [Myr]", "bulk_density_kg_m3":
            "Bulk density [kg/m3]", "notes": "Notes", "source": "Source"}  # fmt: skip
    material_text = _table(["", ""], [[keys.get(k, k), v] for k, v in material.items()]) if material else \
        "No material information is given for this fall (case.json: material)."
    used = case.defaults_used() if analysis.mode != "orbit only" else []
    if used:
        names = {"bulk_density_kg_m3": "Bulk density", "ablation_coefficient": "Ablation coefficient",
                 "strength_pa": "Strength (main fragmentation)"}  # fmt: skip
        units = {"bulk_density_kg_m3": lambda v: f"{v:.0f} kg/m3", "ablation_coefficient": lambda v: f"{v:.2g} s2/m2",
                 "strength_pa": lambda v: f"{v / 1e6:.2g} MPa"}  # fmt: skip
        material_text += ("\n\nNot given in case.json, so taken by default (see docs/materials.md):\n\n"
                          + _table(["Property", "Value", "From"],
                                   [[names[k], units[k](v), origin] for k, v, origin in used]))  # fmt: skip

    # 9. Inputs
    rows = [["Trajectory", case.config["observation"].get("source", "-")]]
    if unc is not None:
        rows.append(["Trajectory errors", case.config["trajectory_uncertainty"].get("source", "-")])
    if analysis.mode == "full flight":
        rows.append(["Meteoroid and fragmentation", case.config["meteoroid"][options_variant(analysis)].get("source", "-")])
    if analysis.mode == "dark flight from release":
        for entry in case._release_entries():
            rows.append([f"Release: {entry.get('label', '-')}", entry.get("source", "-")])
    if "monte_carlo" in case.config:
        rows.append(["Monte Carlo ranges", case.config["monte_carlo"].get("source", "-")])
    if analysis.winds:
        times = ", ".join(f"{t:%Y-%m-%d %H:%M} UTC" for t in case.wind_times_utc)
        rows.append([f"Wind ({analysis.options.wind.upper()})", f"{len(analysis.winds)} scenario(s): {times}"])
        error = case.wind_error if analysis.options.wind_error else None
        rows.append(["Wind error", (error.source or "-") if error is not None else "not drawn"])
    if analysis.terrain is not None:
        rows.append(["Terrain", analysis.terrain.source])
    if recoveries:
        rows.append(["Finds", f"{len(recoveries)} in {case.config['recoveries']}"])
    if reference:
        rows.append(["Reference orbit", case.config["reference_orbit"].get("source", "-")])
    inputs = _table(["Input", "Source"], rows)
    if analysis.absent_inputs:
        inputs += "\n\nNot given (each would add to the analysis):\n\n" + "\n".join(f"- {n}" for n in analysis.absent_inputs)
    inputs += "\n\nReferences:\n\n" + "\n".join(f"- {r}" for r in case.config.get("references", []))
    if analysis.mode == "orbit only":
        inputs += f"\n\nAttributions: see data/{case.name}/README.md for the data of this fall."
    else:
        inputs += ("\n\nAttributions: ERA5 contains modified Copernicus Climate Change Service information (CC-BY 4.0); terrain from "
                   "the AWS Terrain Tiles (USGS 3DEP, EU-DEM, SRTM and others; see docs/terrain.md); see data/"
                   f"{case.name}/README.md for the data of this fall.")  # fmt: skip

    method = (
        "- **Flight:** single-body drag and ablation equations in the Earth-fixed frame (NRLMSISE-00 density, wind), "
        "integrated with a compiled Dormand-Prince 5(4) solver; drag coefficient as a function of Mach number below Mach 4 "
        "(Ceplecha 1987).\n"
        "- **Fragmentation:** the events observed in the light curve, at their heights (dust released, fragments shed "
        "with a power-law mass distribution), or the thesis cascade; without a model, stones from the published release "
        "points.\n"
        "- **Monte Carlo:** each run draws the trajectory within its errors, a wind scenario with one error for its whole "
        "profile, the event heights and the shape (drag) of each fragment; stones land on the terrain.\n"
        "- **Orbit:** Ceplecha (1987) analytic reduction (rotation, gravity, zenith attraction), Earth from JPL DE440s.\n"
        "- **Limits:** where the fragments leave the luminous flight matters more than their shape or material (Novo "
        "Mesto); fragments thrown sideways at a breakup are not modelled; the size of the wind's error is "
        "assumed from the literature, not taken from an ensemble; the analytic orbit is least accurate for slow, low-inclination meteoroids (its node); the finds are an "
        "incomplete sample. See docs/review.md, docs/novo_mesto.md and docs/origin.md."
    )
    footer = (f"Generated by MeteorFall {__version__} (commit {_commit()}) on "
              f"{datetime.now(timezone.utc):%Y-%m-%d %H:%M} UTC: `python scripts/analyse.py {case.name}` "
              f"({len(analysis.results)} runs, {len(analysis.clones.a_au) if analysis.clones is not None else 0} orbit clones, "
              f"seed {analysis.options.seed}). Full results: `results.npz` (every stone of every run) and `summary.json` "
              f"(key numbers) in this folder.")  # fmt: skip

    values = {
        "title": case.title,
        "description": case.config.get("description", ""),
        "epoch": f"{observation.epoch_utc:%Y-%m-%d %H:%M:%S}",
        "location": f"{_lat_lon(observation.end_lat_deg, observation.end_lon_deg)}, "
                    f"{observation.end_height_m / 1e3:.2f} km ({case.config.get('site', '-')})",
        "material_class": material.get("class", "not given"),
        "recovered": (f"{len(recoveries)} stones, {sum(f.mass_kg for f in recoveries):.3f} kg" if recoveries else "none listed"),
        "analysis": f"{analysis.mode}; {analysis.configuration}",
        "summary": "\n".join(f"- {b}" for b in bullets),
        "fireball": fireball,
        "figure_flight": _figure(figures, "atmospheric_trajectory", "Height against along-track distance and time of the fragments of a representative run."),
        "flight": flight,
        "figure_field": _figure(figures, "strewn_field", "Model stones of all runs on the terrain, and the recovered meteorites; mass against along-track position below."),
        "field": field_text,
        "finds": finds,
        "figure_orbit": _figure(figures, "heliocentric_orbit", "The orbit before the encounter among the planets."),
        "orbit": orbit_text,
        "figure_orbit_uncertainty": _figure(figures, "orbit_uncertainty", "Orbit clones drawn from the trajectory errors, with T_J = 3 and the nearest resonances."),
        "figure_source_region": _figure(figures, "source_region", "The orbit among the asteroid belt, its escape routes and the near-Earth-object groups."),
        "origin": origin,
        "material": material_text,
        "figure_animation": _figure(figures, "approach", "From the Solar System to the strewn field (one representative run, all runs on the ground)."),
        "inputs": inputs,
        "method": method,
        "footer": footer,
    }  # fmt: skip
    return Template(TEMPLATE_PATH.read_text(encoding="utf-8")).substitute(values)


def options_variant(analysis: Analysis) -> str:
    """Name of the meteoroid variant used."""
    return analysis.options.meteoroid or analysis.case.meteoroid_variants[0]
