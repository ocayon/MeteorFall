"""Saint-Pierre-le-Viger (2023 CX1): stones released from the published release points or from the fitted flight.

The case releases stones from the two release points of the published dark flights (Egal 2025): the main flare
(27.7 km, 12.5 km/s, 1-500 g) and the end of the luminous flight (19.4 km, 3.5 km/s, 10 g-10 kg). Here the same
two populations are released, with the same errors, winds and seeds, from the fitted flight instead:

* **main flare**: the state of the fitted main body at its largest fitted release;
* **end of the luminous flight**: the state of the fitted main body where it slows to the published speed there.

The fitted flight is the meteoroid of ``saint_pierre_light_curve_fit.py`` (its mass and releases, saved in
``results/saint_pierre_le_viger_2023/light_curve_fit.json``) flown on the case's trajectory and ERA5 wind. Only
the release states differ between the two Monte Carlo sets, so the comparison with the 100 finds tests where the
light curve puts the stones' release. The figure goes to ``docs/figures/saint_pierre_strewn_field_fit.png``.

    python scripts/studies/saint_pierre_strewn_field.py [--runs 300]
"""

import argparse
from dataclasses import replace
from datetime import timedelta
import json
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import meteorfall as mf
from meteorfall.case import Case
from meteorfall.cases import DarkFlightRelease
from meteorfall.geodesy import ecef_to_enu_vector, ecef_to_lla, geodetic_height
from meteorfall.lightcurve_fit import FIT_SETTINGS, dust_releases
from meteorfall.release import release_monte_carlo
from meteorfall.strewn_field import FindScore, TrackFrame, compare_finds, mass_and_position

CASE = "saint_pierre_le_viger_2023"
ROOT = Path(__file__).resolve().parents[2]
FIT_FILE = ROOT / "results" / CASE / "light_curve_fit.json"
FIGURE = ROOT / "docs" / "figures" / "saint_pierre_strewn_field_fit.png"


def fitted_meteoroid() -> mf.MeteoroidProperties:
    fit = json.loads(FIT_FILE.read_text(encoding="utf-8"))
    events = dust_releases(fit["release_heights_m"], fit["release_fractions"])
    return mf.MeteoroidProperties(fit["mass_kg"], fit["shape_density_coefficient"], fit["ablation_coefficient"],
                                  fit["bulk_density_kg_m3"], math.inf, 0.25, events=events)  # fmt: skip


def release_from_state(name: str, epoch, time_s: float, state: np.ndarray, ground_m: float) -> DarkFlightRelease:
    """A release point at an ECEF state [x, y, z, vx, vy, vz, ...] reached ``time_s`` after ``epoch``."""
    lat, lon, height = ecef_to_lla(*state[:3])
    east, north, up = ecef_to_enu_vector(-np.asarray(state[3:6]), lat, lon)  # towards the radiant
    speed = float(np.linalg.norm(state[3:6]))
    return DarkFlightRelease(name, epoch + timedelta(seconds=float(time_s)), lat, lon, height, speed,
                             math.degrees(math.atan2(east, north)) % 360.0, math.degrees(math.asin(up / speed)),
                             ground_m)  # fmt: skip


def main_body_records(result: mf.FallResult) -> list:
    return [r for r in result.records if r.fragment_id == "1" or set(r.fragment_id[1:].replace("][", "]|[").split("|")) == {"[0]"}]


def fitted_releases(case: Case, atmosphere: mf.AtmosphereTable) -> dict[str, DarkFlightRelease]:
    """The fitted main body at its largest release and where it slows to the published end-release speed."""
    observation = case.observation
    meteoroid = fitted_meteoroid()
    result = mf.simulate_fall(observation, meteoroid, atmosphere, case.winds("era5")[0], mf.NumpyRandomSource(0),
                              FIT_SETTINGS)  # fmt: skip
    chain = main_body_records(result)
    published = {p.label: p.release for p in case.release_points}
    flare_label = next(label for label in published if "flare" in label)
    end_label = next(label for label in published if "end" in label)

    fractions = np.array([e.dust_fraction[0] for e in meteoroid.events])
    heights = np.array([e.height_m for e in meteoroid.events])
    masses = meteoroid.mass_kg * np.cumprod(np.concatenate([[1.0], 1.0 - fractions[:-1]])) * fractions
    flare_height = heights[int(np.argmax(masses))]
    broke = min((r for r in chain if r.outcome is mf.Outcome.BREAKUP),
                key=lambda r: abs(geodetic_height(*r.end_state[:3]) - flare_height))  # fmt: skip
    flare = release_from_state(flare_label, observation.epoch_utc, broke.end_time_s, broke.end_state,
                               published[flare_label].ground_height_m)  # fmt: skip

    target = published[end_label].speed_m_s
    last = chain[-1]
    times = np.linspace(last.start_time_s, last.luminous_until_s, 4001)
    states = last.track.states(times)
    speeds = np.linalg.norm(states[3:6], axis=0)
    k = int(np.argmax(speeds <= target)) if (speeds <= target).any() else len(times) - 1
    end = release_from_state(end_label, observation.epoch_utc, times[k], states[:, k], published[end_label].ground_height_m)
    return {flare_label: flare, end_label: end}


def describe(release: DarkFlightRelease) -> str:
    return (f"{release.height_m / 1e3:6.2f} km, {release.lat_deg:.5f} N {release.lon_deg:.5f} E, "
            f"{release.speed_m_s / 1e3:5.2f} km/s, radiant {release.radiant_azimuth_deg:7.3f} / "
            f"{release.radiant_elevation_deg:6.3f} deg")  # fmt: skip


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--runs", type=int, default=300)
    parser.add_argument("--seed", type=int, default=2020)
    args = parser.parse_args()

    case = mf.load_case(CASE)
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    winds = case.winds("era5")
    frame = TrackFrame.from_observation(observation)
    fitted = fitted_releases(case, atmosphere)
    published_points = case.release_points
    fitted_points = [replace(p, release=replace(fitted[p.label], name=p.release.name)) for p in published_points]
    for p, q in zip(published_points, fitted_points):
        print(f"{p.label}:\n  published {describe(p.release)}\n  fitted    {describe(q.release)}")

    sets = {}
    for name, points in (("published release points", published_points), ("fitted flight", fitted_points)):
        results = release_monte_carlo(points, atmosphere, winds, args.runs, seed=args.seed, terrain=case.terrain,
                                      wind_error=case.wind_error)  # fmt: skip
        comparisons = compare_finds(results, case.recoveries, frame)
        score = FindScore.from_comparisons(comparisons)
        position = mass_and_position(results, case.recoveries, frame)
        sets[name] = (results, score, position)
        print(f"\n{name} ({args.runs} runs): finds with a model stone within 250 m {score.covered_fraction:.0%}, "
              f"mean hit fraction {score.mean_hit_fraction:.2f}, median log10(found/model) "
              f"{score.median_log_mass_ratio:+.2f}; stones of the found masses: along {position.along_offset_km:+.2f} km, "
              f"cross {position.cross_offset_km:+.2f} km from the finds")  # fmt: skip

    finds_along, finds_cross = frame.to_track(np.array([f.lat_deg for f in case.recoveries]),
                                              np.array([f.lon_deg for f in case.recoveries]))  # fmt: skip
    find_mass = np.array([f.mass_kg for f in case.recoveries])
    order = np.argsort(find_mass)  # heavier finds drawn on top
    finds_along, finds_cross, find_mass = finds_along[order], finds_cross[order], find_mass[order]
    figure, axes = plt.subplots(1, 2, figsize=(12.0, 5.0), layout="constrained", sharex=True, sharey=True)
    for axis, (name, (results, score, position)) in zip(axes, sets.items()):
        points = np.concatenate([r.impact_points for r in results])
        masses = np.concatenate([r.impact_masses for r in results])
        keep = masses >= 1e-3
        along, cross = frame.to_track(points[keep, 0], points[keep, 1])
        shown = axis.scatter(along, cross, c=np.log10(masses[keep] * 1e3), s=1, alpha=0.25, cmap="viridis",
                             vmin=0.0, vmax=3.5, rasterized=True)  # fmt: skip
        axis.scatter(finds_along, finds_cross, c=np.log10(find_mass * 1e3), s=22, cmap="viridis", vmin=0.0, vmax=3.5,
                     edgecolor="#e8590c", linewidth=1.0, zorder=3)  # fmt: skip
        axis.set_title(f"{name}: {score.covered_fraction:.0%} of finds covered, mass ratio "
                       f"{10 ** score.median_log_mass_ratio:.1f}x", loc="left", fontsize=10)  # fmt: skip
        axis.set_xlabel("Along track [km]")
        axis.grid(alpha=0.3)
    axes[0].set_ylabel("Cross track [km]")
    axes[0].set_xlim(np.percentile(finds_along, 0) - 4.0, np.percentile(finds_along, 100) + 4.0)
    axes[0].set_ylim(np.min(finds_cross) - 1.5, np.max(finds_cross) + 1.5)
    figure.colorbar(shown, ax=axes, label="log10 mass [g] (finds: orange edge)")
    figure.suptitle("Saint-Pierre-le-Viger (2023 CX1): stones from the published release points and from the "
                    "flight fitted to the light curve", x=0.01, ha="left", fontweight="bold")  # fmt: skip
    figure.savefig(FIGURE, dpi=150)
    print(f"figure: {FIGURE}")


if __name__ == "__main__":
    main()
