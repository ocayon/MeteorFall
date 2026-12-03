"""Make the figures and the approach animation of the Hamburg (2018) fall.

Runs a Monte Carlo set of falls, computes the orbit, and writes into
``results/figures/`` (see docs/plotting.md):

    strewn_field.png            model ground fragments and recovered meteorites
    atmospheric_trajectory.png  fragment tree of one run, height against distance and time
    heliocentric_orbit.png      orbit among the planets, top and side view
    source_region.png           (a, e) and (a, i) with resonances and NEO boundaries
    orbit_uncertainty.png       close-up of the orbit clones drawn from the trajectory errors
    approach.gif                animation from the Solar System down to the strewn field
    approach.mp4                the same, if ffmpeg is installed
    approach_<stage>.png        one still per animation stage

    python scripts/make_figures.py --runs 33
    python scripts/make_figures.py --quick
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

OUTPUT_DIR = Path(__file__).resolve().parents[1] / "results" / "figures"
SOURCE = "Brown et al. (2019)"

def reference_orbit() -> OrbitSolution:
    """Brown et al. (2019), Table 3. The true anomaly is not published; the figures use only the orbit shape."""
    reference = mf.hamburg_2018_reference_orbit()
    return OrbitSolution(
        label=SOURCE,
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

QUICK_STORYBOARD = Storyboard(
    heliocentric_frames=8, zoom_frames=6, geocentric_frames=6, descent_frames=6, fall_frames=8, field_frames=6,
    hold_frames=2,
)  # fmt: skip
STATIC_DPI = 200
ANIMATION_DPI = 100


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=int, default=33, help="number of Monte Carlo falls (default 33)")
    parser.add_argument("--seed", type=int, default=2020, help="root random seed (default 2020)")
    parser.add_argument("--quick", action="store_true", help="2 runs and a short animation, for a fast check")
    parser.add_argument("--no-animation", action="store_true", help="skip the animation")
    return parser.parse_args()


def save(figure, name: str, dpi: int = STATIC_DPI) -> Path:
    path = OUTPUT_DIR / name
    figure.savefig(path, dpi=dpi)
    return path


def make_animation(scene, quick: bool) -> list[Path]:
    """Write the GIF, the MP4 if ffmpeg is available, and one still per stage."""
    animator = ApproachAnimator(scene)
    paths = []
    for stage in Stage:
        frames = [k for k, s in enumerate(scene.stages) if s is stage]
        animator.draw_frame(frames[len(frames) // 2] if stage is not Stage.FIELD else frames[-1])
        paths.append(save(animator.figure, f"approach_{stage.value}.png", ANIMATION_DPI))
    fps = scene.storyboard.fps
    gif = OUTPUT_DIR / "approach.gif"
    animator.animation().save(gif, writer=animation.PillowWriter(fps=fps), dpi=ANIMATION_DPI)
    paths.append(gif)
    if animation.writers.is_available("ffmpeg") and not quick:
        mp4 = OUTPUT_DIR / "approach.mp4"
        animator.animation().save(mp4, writer=animation.FFMpegWriter(fps=fps, bitrate=2400), dpi=ANIMATION_DPI)
        paths.append(mp4)
    return paths


def main() -> None:
    args = parse_arguments()
    n_runs = 2 if args.quick else args.runs
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    observation = mf.hamburg_2018()
    properties = mf.hamburg_2018_thesis_baseline()
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    gfs = mf.GfsWindSubset.load(mf.hamburg_2018_data_dir() / "gfs_wind_subset_20180117.npz")
    wind = mf.profile_from_gfs(gfs, observation.end_lat_deg, observation.end_lon_deg)
    frame = mf.TrackFrame.from_observation(observation)
    recoveries = mf.hamburg_2018_recoveries()

    start = time.perf_counter()
    results = mf.run_monte_carlo(observation, properties, atmosphere, wind, n_runs=n_runs, seed=args.seed)
    print(f"Monte Carlo: {n_runs} runs in {time.perf_counter() - start:.0f} s")
    dynamics = mf.FragmentDynamics(properties, atmosphere, wind, observation.ground_height_m)
    fragment_paths = reintegrate_fragments(results[0], dynamics)
    model_min_mass = dynamics.settings.min_fragment_mass_kg

    ephemeris = PlanetEphemeris.default()
    earth_ephemeris = mf.EarthEphemeris.default()
    model_orbit = OrbitSolution("Model", mf.orbit_from_entry(observation, earth_ephemeris))
    orbits = [model_orbit, reference_orbit()]
    clones = mf.orbit_monte_carlo(observation, mf.hamburg_2018_uncertainty(), earth_ephemeris,
                                  n_samples=2000 if args.quick else 10000, seed=args.seed)  # fmt: skip
    epoch = observation.epoch_utc
    tracks = {name: ephemeris.orbit_track(name, epoch) for name in PLANETS}
    positions = {name: ephemeris.heliocentric_ecliptic(name, [epoch])[0] for name in PLANETS}

    outputs = [
        save(plot_strewn_field(results, recoveries, observation, frame, model_min_mass, f"Recovered, {SOURCE}"),
             "strewn_field.png"),  # fmt: skip
        save(plot_atmospheric_trajectory(fragment_paths, observation, frame, f"Observed, {SOURCE}"),
             "atmospheric_trajectory.png"),  # fmt: skip
        save(plot_heliocentric_orbit(orbits, tracks, positions, epoch), "heliocentric_orbit.png"),
        save(plot_source_region(orbits, samples=clones), "source_region.png"),
        save(plot_orbit_samples(clones, orbits), "orbit_uncertainty.png"),
    ]

    if not args.no_animation:
        start = time.perf_counter()
        impact_points = np.concatenate([result.impact_points for result in results])
        impact_masses = np.concatenate([result.impact_masses for result in results])
        scene = build_approach_scene(
            observation, model_orbit.elements, ephemeris, fragment_paths, impact_points, impact_masses, n_runs,
            recoveries, QUICK_STORYBOARD if args.quick else Storyboard(), ephemeris.name,
        )  # fmt: skip
        outputs += make_animation(scene, args.quick)
        print(f"Animation: {scene.n_frames} frames in {time.perf_counter() - start:.0f} s; two-body orbit shifted "
              f"by {scene.anchor_offset_km:,.0f} km to meet the luminous trajectory")  # fmt: skip

    for path in outputs:
        print(f"{path.relative_to(OUTPUT_DIR.parents[1])}  {path.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
