"""Saint-Pierre-le-Viger (2023 CX1): fit where the meteoroid released its mass to the observed light curve.

The light curve of the data record (Egal 2025, CC BY 4.0; ``light_curve.csv``: five video cameras and three
radiometers) is fitted with ``meteorfall.lightcurve_fit``, as for Novo Mesto
(``novo_mesto_light_curve_fit.py``): dust released on a 1 km grid, then the heights of the noticeable releases,
with flying grains. The meteoroid's other properties are those of Egal et al. (2025, Sect. 4.4): Gamma A = 0.7,
density 3300 kg/m^3, sigma = 0.003 s^2/km^2 before the flare. The paper gives no fragmentation solution, only the
flares (29.4 and 28.1 km), the mass before the flare (630 kg) and the entry mass (650 +- 160 kg), which the fit is
compared with.

Only the points below 60 km are fitted. Above it the observed meteor is 4-5 mag fainter than any single body that
makes the main flare: its light grows by 10.5 mag from 90 to 50 km, against the 6 mag of the air density. The
meteoroid is still heating up there, or its luminous efficiency is lower in thin air; neither is in the model, and
releases of mass cannot make the curve fainter. The points above 60 km are drawn but not fitted. Paris-Botzaris
camera 20 saturates at about -12 mag below 38 km; those points are left out. The heights of the
record come from its velocity fit on the trajectory of Table 3 and are taken as above the WGS84 ellipsoid.

The fitted releases are saved to ``results/saint_pierre_le_viger_2023/light_curve_fit.json`` for the strewn field
(``saint_pierre_strewn_field.py``), and the figure goes to ``docs/figures/saint_pierre_light_curve_fit.png``.

    python scripts/studies/saint_pierre_light_curve_fit.py
"""

import csv
import json
import math
from pathlib import Path
import sys
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import meteorfall as mf
from meteorfall.lightcurve_fit import FAINT_MAGNITUDE, LightCurveModel, ReleaseFit, fit_releases

CASE = "saint_pierre_le_viger_2023"
ROOT = Path(__file__).resolve().parents[2]
FIGURE = ROOT / "docs" / "figures" / "saint_pierre_light_curve_fit.png"
FIT_FILE = ROOT / "results" / CASE / "light_curve_fit.json"
DENSITY = 3300.0
GAMMA_A = 0.7
SIGMA = 3e-9
MASS_GUESS_KG = 650.0
SATURATED = ("301", "camera 20", 38.0)  # station, instrument, saturated below this height [km]
SHOWN_FRACTION = 0.01
TOP_M = 60e3
"""Highest point fitted [m] (see above)."""


def observed_light_curve() -> dict[str, np.ndarray]:
    """Every unsaturated point: station label, height [m] and absolute magnitude."""
    path = mf.load_case(CASE).data_dir / "light_curve.csv"
    with path.open(encoding="utf-8") as file:
        rows = list(csv.DictReader(line for line in file if not line.startswith("#")))
    keep = [r for r in rows if not (r["station"] == SATURATED[0] and r["instrument"] == SATURATED[1]
                                    and float(r["height_km"]) < SATURATED[2])]  # fmt: skip
    return {
        "label": np.array([f"{r['place']} ({r['instrument'].split()[0]})" for r in keep]),
        "height_m": np.array([float(r["height_km"]) * 1e3 for r in keep]),
        "magnitude": np.array([float(r["abs_mag"]) for r in keep]),
    }


def meteoroid(mass_kg: float = MASS_GUESS_KG) -> mf.MeteoroidProperties:
    """The meteoroid of Egal et al. (2025), without events."""
    return mf.MeteoroidProperties(mass_kg, GAMMA_A * DENSITY ** (-2.0 / 3.0), SIGMA, DENSITY, math.inf, 0.25)


def light_curve_model() -> LightCurveModel:
    case = mf.load_case(CASE)
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    return LightCurveModel(observation, meteoroid(), atmosphere, case.winds("era5")[0])


def releases_table(name: str, fit: ReleaseFit, seconds: float) -> None:
    print(f"\n{name}: entry mass {fit.mass_kg:.0f} kg, rms {fit.rms_mag:.2f} mag, mean |residual| "
          f"{np.mean(np.abs(fit.residuals)):.2f} mag ({fit.n_flights} flights, {seconds:.0f} s; {fit.message})")  # fmt: skip
    print(f"  {'height [km]':>11} {'fraction':>9} {'released [kg]':>14}")
    for height, fraction, mass in zip(fit.release_heights_m, fit.release_fractions, fit.released_mass_kg):
        if fraction >= SHOWN_FRACTION:
            print(f"  {height / 1e3:11.2f} {fraction:9.3f} {mass:14.1f}")


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    model = light_curve_model()
    observed = observed_light_curve()
    fitted_points = observed["height_m"] <= TOP_M
    heights, magnitudes = observed["height_m"][fitted_points], observed["magnitude"][fitted_points]
    print(f"{len(heights)} points from {heights.max() / 1e3:.1f} to {heights.min() / 1e3:.1f} km fitted "
          f"({np.sum(~fitted_points)} above {TOP_M / 1e3:.0f} km not)")

    start = time.perf_counter()
    grid_fit, fit = fit_releases(model, heights, magnitudes, mass_guess_kg=MASS_GUESS_KG)
    seconds = time.perf_counter() - start
    releases_table("grid (1 km)", grid_fit, seconds)
    releases_table("events", fit, seconds)
    released = fit.released_mass_kg
    for top in (60e3, 40e3, 31e3):
        print(f"entry mass released above {top / 1e3:.0f} km: {released[fit.release_heights_m >= top].sum() / fit.mass_kg:.3f}")
    single = model.magnitudes(model.meteoroid_with(fit.mass_kg, ()), np.array([90e3, 70e3]))
    print(f"fitted entry mass without releases at 90 / 70 km: {single[0]:.1f} / {single[1]:.1f} mag "
          "(observed about 0 / -3.5)")
    print(f"main body left below 25 km: {fit.mass_kg - released[fit.release_heights_m >= 25e3].sum():.1f} kg "
          "(ablation between releases not included)")

    FIT_FILE.parent.mkdir(parents=True, exist_ok=True)
    FIT_FILE.write_text(json.dumps({
        "source": "scripts/studies/saint_pierre_light_curve_fit.py: releases fitted to the light curve of the data record",
        "mass_kg": fit.mass_kg,
        "shape_density_coefficient": model.meteoroid.shape_density_coefficient,
        "ablation_coefficient": SIGMA,
        "bulk_density_kg_m3": DENSITY,
        "release_heights_m": fit.release_heights_m.tolist(),
        "release_fractions": fit.release_fractions.tolist(),
        "rms_mag": fit.rms_mag,
    }, indent=1), encoding="utf-8")  # fmt: skip
    print(f"fit: {FIT_FILE}")

    # Figure: (a) the light curve by instrument, (b) where the mass was released
    figure, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.8), layout="constrained",
                                         gridspec_kw={"width_ratios": [1.6, 1.0]})  # fmt: skip
    for label in dict.fromkeys(observed["label"]):
        shown = (observed["label"] == label) & fitted_points
        left.scatter(observed["height_m"][shown] / 1e3, observed["magnitude"][shown], s=5, label=label, zorder=3)
    left.scatter(observed["height_m"][~fitted_points] / 1e3, observed["magnitude"][~fitted_points], s=5,
                 color="#ced4da", label=f"Not fitted (above {TOP_M / 1e3:.0f} km)", zorder=2)  # fmt: skip
    curve_heights = np.arange(model.observation.start_height_m, 18e3, -100.0)
    curve = model.magnitudes(model.meteoroid_with(fit.mass_kg, fit.events), curve_heights)
    bright = curve < FAINT_MAGNITUDE
    left.plot(curve_heights[bright] / 1e3, curve[bright], color="#1c1c1c", linewidth=1.6,
              label=f"MeteorFall, fitted (rms {fit.rms_mag:.2f} mag)")  # fmt: skip
    for flare_km in (29.4, 28.1):
        left.axvline(flare_km, color="#868e96", linewidth=0.8, linestyle=":")
    left.set_xlim(102.0, 20.0)
    left.set_ylim(2.0, -19.0)
    left.set_xlabel("Height [km]")
    left.set_ylabel("Absolute magnitude")
    left.set_title("(a) Light curve (dotted: the paper's flares)", loc="left", fontweight="bold")
    left.legend(frameon=False, loc="upper left", fontsize=7.5, markerscale=2)

    grid = np.linspace(102e3, 20e3, 821)
    above = np.array([released[fit.release_heights_m >= h].sum() for h in grid]) / fit.mass_kg
    right.plot(grid / 1e3, above, color="#1c7ed6", linewidth=1.8, label=f"MeteorFall fit ({fit.mass_kg:.0f} kg)")
    right.axhline(1.0 - 630.0 / 650.0, color="#868e96", linewidth=1.0, linestyle="--",
                  label="Paper: 650 kg at entry, 630 kg before the flare")  # fmt: skip
    right.set_xlim(102.0, 20.0)
    right.set_ylim(0.0, 1.02)
    right.set_xlabel("Height [km]")
    right.set_ylabel("Fraction of the entry mass released above")
    right.set_title("(b) Where the mass was released", loc="left", fontweight="bold")
    right.legend(frameon=False, loc="upper left", fontsize=8.5)
    for axes in (left, right):
        axes.grid(alpha=0.3)
    figure.suptitle("Saint-Pierre-le-Viger (2023 CX1): releases fitted to the light curve", x=0.01, ha="left",
                    fontweight="bold")  # fmt: skip
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIGURE, dpi=150)
    print(f"figure: {FIGURE}")


if __name__ == "__main__":
    main()
