"""Make the figures and the approach animation of a meteorite fall in data/<fall>/.

Runs a Monte Carlo set of falls, computes the orbit, and writes into
``results/<fall>/figures/`` (see docs/plotting.md):

    strewn_field.png            model ground fragments and recovered meteorites
    atmospheric_trajectory.png  fragment tree of one run, height against distance and time
    heliocentric_orbit.png      orbit among the planets, top and side view
    source_region.png           (a, e) and (a, i) with resonances and NEO boundaries
    orbit_uncertainty.png       close-up of the orbit clones drawn from the trajectory errors
    approach.gif                animation from the Solar System down to the strewn field
    approach.mp4                the same, if ffmpeg is installed
    approach_<stage>.png        one still per animation stage

The default configuration is the best current model of the fall: the first
meteoroid variant of its ``case.json`` (for Hamburg, the observed flares at
their heights), ERA5 winds, the sampled inputs of ``Case.fall_uncertainty``
and the terrain. The atmospheric-flight figure and the falling fragments of
the animation show one representative run (``mf.representative_run``: the run
whose median along-track position of 1-110 g stones is closest to the median of
all runs); the strewn field shows all runs.

    python scripts/make_figures.py hamburg_2018 --runs 1000
    python scripts/make_figures.py hamburg_2018 --meteoroid thesis --wind gfs --flat --runs 33
    python scripts/make_figures.py hamburg_2018 --quick
"""

import argparse
import math
from pathlib import Path
import time

from matplotlib import animation
import numpy as np

import meteorfall as mf
from meteorfall.constants import AU_KM
from meteorfall.ephemeris import PLANETS, PlanetEphemeris
from meteorfall.plotting import (
    ApproachAnimator,
    OrbitSolution,
    Stage,
    Storyboard,
    build_approach_scene,
    plot_atmospheric_trajectory,
    plot_heliocentric_orbit,
    plot_orbit_samples,
    plot_source_region,
    plot_strewn_field,
    reintegrate_fragments,
)

QUICK_STORYBOARD = Storyboard(
    heliocentric_frames=8, zoom_frames=6, geocentric_frames=6, descent_frames=6, fall_frames=8, field_frames=6,
    hold_frames=2,
)  # fmt: skip
STATIC_DPI = 200
ANIMATION_DPI = 100


def reference_orbit(case: mf.Case) -> OrbitSolution | None:
    """The published orbit of the fall, if its case.json has one (true anomaly unknown: shape only)."""
    reference = case.reference_orbit
    if reference is None:
        return None
    return OrbitSolution(
        label=case.config.get("short_reference", "Published"),
        elements=mf.KeplerianElements(
            semi_major_axis_km=reference["a"][0] * AU_KM,
            eccentricity=reference["e"][0],
            inclination_rad=math.radians(reference["i"][0]),
            raan_rad=math.radians(reference["raan"][0]),
            argument_of_periapsis_rad=math.radians(reference["argp"][0]),
            true_anomaly_rad=math.nan,
        ),
        sigma_a_au=reference["a"][1],
        sigma_e=reference["e"][1],
        sigma_i_deg=reference["i"][1],
    )


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fall", nargs="?", default="hamburg_2018", choices=mf.list_cases(), help="folder under data/")
    parser.add_argument("--runs", type=int, default=1000, help="number of Monte Carlo falls (default 1000)")
    parser.add_argument("--meteoroid", default=None, help="meteoroid variant of case.json (default: the first)")
    parser.add_argument("--wind", choices=("era5", "gfs", "sounding"), default="era5", help="wind source (default era5)")
    parser.add_argument("--flat", action="store_true", help="flat ground instead of the terrain")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed (default 2020)")
    parser.add_argument("--quick", action="store_true", help="2 runs and a short animation, for a fast check")
    parser.add_argument("--no-animation", action="store_true", help="skip the animation")
    return parser.parse_args()


def save(figure, path: Path, dpi: int = STATIC_DPI) -> Path:
    figure.savefig(path, dpi=dpi)
    return path


def make_animation(scene, output_dir: Path, quick: bool) -> list[Path]:
    """Write the GIF, the MP4 if ffmpeg is available, and one still per stage."""
    animator = ApproachAnimator(scene)
    paths = []
    for stage in Stage:
        frames = [k for k, s in enumerate(scene.stages) if s is stage]
        animator.draw_frame(frames[len(frames) // 2] if stage is not Stage.FIELD else frames[-1])
        paths.append(save(animator.figure, output_dir / f"approach_{stage.value}.png", ANIMATION_DPI))
    fps = scene.storyboard.fps
    gif = output_dir / "approach.gif"
    animator.animation().save(gif, writer=animation.PillowWriter(fps=fps), dpi=ANIMATION_DPI)
    paths.append(gif)
    if animation.writers.is_available("ffmpeg") and not quick:
        mp4 = output_dir / "approach.mp4"
        animator.animation().save(mp4, writer=animation.FFMpegWriter(fps=fps, bitrate=2400), dpi=ANIMATION_DPI)
        paths.append(mp4)
    return paths


def main() -> None:
    args = parse_arguments()
    case = mf.load_case(args.fall)
    n_runs = 2 if args.quick else args.runs
    output_dir = case.results_dir / "figures"
    output_dir.mkdir(parents=True, exist_ok=True)
    source = case.config.get("short_reference", "published")

    observation = case.observation
    variant = args.meteoroid or case.meteoroid_variants[0]
    properties = case.meteoroid(variant)
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    winds = case.winds(args.wind)
    sampled = bool(properties.events)  # the thesis cascade keeps its fixed inputs
    uncertainty = case.fall_uncertainty(winds) if sampled else None
    terrain = None if args.flat else case.terrain
    frame = mf.TrackFrame.from_observation(observation)
    recoveries = case.recoveries
    ground = "terrain" if terrain is not None else "flat ground"
    configuration = f"{variant} meteoroid, {args.wind.upper()} wind, {ground}" + (", sampled inputs" if sampled else "")

    start = time.perf_counter()
    results = mf.run_monte_carlo(
        observation, properties, atmosphere, winds[0], n_runs=n_runs, seed=args.seed, uncertainty=uncertainty,
        terrain=terrain,
    )  # fmt: skip
    print(f"Monte Carlo ({configuration}): {n_runs} runs in {time.perf_counter() - start:.0f} s")
    chosen = mf.representative_run(results, frame)
    run = results[chosen]
    wind = winds[run.inputs.get("wind_index", 0)]
    run_observation = observation.with_offsets(
        run.inputs.get("slope_offset_deg", 0.0), run.inputs.get("azimuth_offset_deg", 0.0), run.inputs.get("speed_offset_m_s", 0.0)
    )
    dynamics = mf.FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m, terrain=terrain)
    fragment_paths = reintegrate_fragments(run, dynamics)
    model_min_mass = dynamics.settings.min_fragment_mass_kg
    run_note = f"Run {chosen} of {n_runs}, the one closest to the median field; {configuration}."
    print(run_note)

    ephemeris = PlanetEphemeris.default()
    earth_ephemeris = mf.EarthEphemeris.default()
    model_orbit = OrbitSolution("Model", mf.orbit_from_entry(observation, earth_ephemeris))
    published = reference_orbit(case)
    orbits = [model_orbit] + ([published] if published is not None else [])
    clones = mf.orbit_monte_carlo(observation, case.trajectory_uncertainty, earth_ephemeris,
                                  n_samples=2000 if args.quick else 10000, seed=args.seed)  # fmt: skip
    epoch = observation.epoch_utc
    tracks = {name: ephemeris.orbit_track(name, epoch) for name in PLANETS}
    positions = {name: ephemeris.heliocentric_ecliptic(name, [epoch])[0] for name in PLANETS}

    outputs = [
        save(plot_strewn_field(results, recoveries, observation, frame, model_min_mass, f"Recovered, {source}",
                               note=configuration), output_dir / "strewn_field.png"),  # fmt: skip
        save(plot_atmospheric_trajectory(fragment_paths, run_observation, frame, f"Observed, {source}", note=run_note),
             output_dir / "atmospheric_trajectory.png"),  # fmt: skip
        save(plot_heliocentric_orbit(orbits, tracks, positions, epoch), output_dir / "heliocentric_orbit.png"),
        save(plot_source_region(orbits, samples=clones), output_dir / "source_region.png"),
        save(plot_orbit_samples(clones, orbits), output_dir / "orbit_uncertainty.png"),
    ]

    if not args.no_animation:
        start = time.perf_counter()
        impact_points = np.concatenate([result.impact_points for result in results])
        impact_masses = np.concatenate([result.impact_masses for result in results])
        scene = build_approach_scene(
            observation, model_orbit.elements, ephemeris, fragment_paths, impact_points, impact_masses, n_runs,
            recoveries, QUICK_STORYBOARD if args.quick else Storyboard(), ephemeris.name,
            title=case.config.get("animation_title"), site=case.config.get("site", "the fall site"),
        )  # fmt: skip
        outputs += make_animation(scene, output_dir, args.quick)
        print(f"Animation: {scene.n_frames} frames in {time.perf_counter() - start:.0f} s; two-body orbit shifted "
              f"by {scene.anchor_offset_km:,.0f} km to meet the luminous trajectory")  # fmt: skip

    root = mf.case.RESULTS_DIR.parent
    for path in outputs:
        print(f"{path.relative_to(root)}  {path.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
