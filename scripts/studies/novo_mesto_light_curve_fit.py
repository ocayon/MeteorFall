"""Novo Mesto (2020): fit where the meteoroid released its mass to the observed light curve, against MetSim.

The authors' nominal MetSim solution (Vida et al., data record, CC BY 4.0) has ten fragmentation events. Here
``meteorfall.lightcurve_fit`` fits the entry mass and the dust released along the trajectory to the observed light
curve alone, with the meteoroid's other properties as in MetSim (density 3400 kg/m^3, Gamma A = 0.8,
sigma = 0.005 s^2/km^2) and the luminous efficiency of Borovička et al. (2020); the grains of the released dust
fly and slow down (``grains="flight"``):

1. **synthetic**: the light curve that MeteorFall computes for MetSim's events with its eroding fragments (issue #2),
   at the heights of the observed points. The fit releases dust, so this tests whether dust releases can stand for
   eroding fragments, and how well they give MetSim's events back.
2. **observed**: the video light curve scaled to Sesvete (``light_curve_station_scaled.csv``).

Prints the fitted entry mass and releases against MetSim's, and draws
``docs/figures/novo_mesto_light_curve_fit.png``.

    python scripts/studies/novo_mesto_light_curve_fit.py
"""

from dataclasses import replace
from pathlib import Path
import sys
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import meteorfall as mf
from meteorfall.diagnostics import luminous_end
from meteorfall.lightcurve_fit import FAINT_MAGNITUDE, LightCurveModel, ReleaseFit, fit_releases, released_masses

from novo_mesto_light_curve import metsim_light_curve, metsim_meteoroid, observed_light_curve

FIGURE = Path(__file__).resolve().parents[2] / "docs" / "figures" / "novo_mesto_light_curve_fit.png"
SHOWN_FRACTION = 0.01  # releases printed: at least this fraction of the main body


def metsim_as_dust(meteoroid: mf.MeteoroidProperties) -> mf.MeteoroidProperties:
    """MetSim's events with everything they release turned into dust (what the fit can represent)."""
    events = tuple(replace(e, dust_fraction=(e.dust_fraction[0] + e.fragment_fraction[0],) * 2,
                           fragment_fraction=(0.0, 0.0), n_fragments=0) for e in meteoroid.events)  # fmt: skip
    return replace(meteoroid, events=events)


def releases_table(name: str, fit: ReleaseFit, seconds: float) -> None:
    print(f"\n{name}: entry mass {fit.mass_kg:.0f} kg, rms {fit.rms_mag:.2f} mag, mean |residual| "
          f"{np.mean(np.abs(fit.residuals)):.2f} mag ({fit.n_flights} flights, {seconds:.0f} s; {fit.message})")  # fmt: skip
    print(f"  {'height [km]':>11} {'fraction':>9} {'released [kg]':>14}")
    for height, fraction, mass in zip(fit.release_heights_m, fit.release_fractions, fit.released_mass_kg):
        if fraction >= SHOWN_FRACTION:
            print(f"  {height / 1e3:11.2f} {fraction:9.3f} {mass:14.1f}")


def released_above(heights_m: np.ndarray, release_heights_m: np.ndarray, released_kg: np.ndarray, mass_kg: float):
    """Fraction of the entry mass released above each height (ablation not included)."""
    return np.array([released_kg[release_heights_m >= h].sum() for h in heights_m]) / mass_kg


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    case = mf.load_case("novo_mesto_2020")
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    metsim = metsim_meteoroid()
    dust = metsim_as_dust(metsim)
    model = LightCurveModel(observation, replace(metsim, events=()), atmosphere, case.winds("era5")[0])
    observed_h, observed_m = observed_light_curve()
    observed_h = observed_h * 1e3

    print("MetSim's events (fraction of the main body released), entry mass 2100 kg:")
    for event in dust.events:
        print(f"  {event.height_m / 1e3:11.2f} {event.dust_fraction[0]:9.3f}")
    synthetic = model.magnitudes(metsim_meteoroid(eroding=True), observed_h)
    metsim_rms = float(np.sqrt(np.mean((synthetic - observed_m) ** 2)))
    print(f"MetSim's events flown by MeteorFall (eroding fragments) against the observed curve: rms {metsim_rms:.2f} mag")

    fits = {}
    for name, magnitudes in (("synthetic", synthetic), ("observed", observed_m)):
        start = time.perf_counter()
        grid_fit, event_fit = fit_releases(model, observed_h, magnitudes, mass_guess_kg=1000.0)
        seconds = time.perf_counter() - start
        releases_table(f"{name}, grid (1 km)", grid_fit, seconds)
        releases_table(f"{name}, events", event_fit, seconds)
        fits[name] = event_fit

    fit = fits["observed"]
    fitted = model.meteoroid_with(fit.mass_kg, fit.events)
    result = mf.simulate_fall(observation, fitted, atmosphere, model.wind, mf.NumpyRandomSource(0), model.settings)
    end = luminous_end(result, min_mass_kg=0.0)
    surviving = result.impact_masses
    print(f"\nFitted model: below 3 km/s at {end.height_m / 1e3:.1f} km (cameras lost it at "
          f"{observation.end_height_m / 1e3:.1f} km); {len(surviving)} body on the ground, {surviving.sum():.1f} kg")  # fmt: skip
    below = np.arange(observation.end_height_m - 250.0, observation.end_height_m - 5000.0, -250.0)
    print(f"Brightest model magnitude in the 5 km below the observed end: {model.magnitudes(fitted, below).min():.2f} "
          f"(faintest observed point {observed_m.max():.2f})")  # fmt: skip

    # Figure: (a) the light curves, (b) where the mass was released
    curve = model_curve(model, fitted)
    metsim_h, metsim_m = metsim_light_curve()
    figure, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.8), layout="constrained",
                                         gridspec_kw={"width_ratios": [1.6, 1.0]})  # fmt: skip
    left.scatter(observed_h / 1e3, observed_m, s=8, color="#e8590c", label="Observed (video, scaled to Sesvete)",
                 zorder=3)  # fmt: skip
    left.plot(metsim_h, metsim_m, color="#868e96", linewidth=1.5, linestyle="--",
              label="MetSim, the authors' nominal solution (10 events)")  # fmt: skip
    left.plot(curve[0] / 1e3, curve[1], color="#1c7ed6", linewidth=1.8,
              label=f"MeteorFall, fitted to the light curve (rms {fit.rms_mag:.2f} mag)")  # fmt: skip
    left.set_xlim(75.0, 15.0)
    left.set_ylim(-8.0, -22.0)
    left.set_xlabel("Height [km]")
    left.set_ylabel("Absolute magnitude")
    left.set_title("(a) Light curve", loc="left", fontweight="bold")
    left.legend(frameon=False, loc="upper left", fontsize=8.5)

    heights = np.linspace(75e3, 15e3, 601)
    metsim_released = released_masses(metsim.mass_kg, [e.dust_fraction[0] for e in dust.events])
    metsim_heights = np.array([e.height_m for e in dust.events])
    right.plot(heights / 1e3, released_above(heights, metsim_heights, metsim_released, metsim.mass_kg),
               color="#868e96", linewidth=1.5, linestyle="--", label=f"MetSim ({metsim.mass_kg:.0f} kg)")  # fmt: skip
    right.plot(heights / 1e3, released_above(heights, fit.release_heights_m, fit.released_mass_kg, fit.mass_kg),
               color="#1c7ed6", linewidth=1.8, label=f"MeteorFall fit ({fit.mass_kg:.0f} kg)")  # fmt: skip
    right.set_xlim(75.0, 15.0)
    right.set_ylim(0.0, 1.02)
    right.set_xlabel("Height [km]")
    right.set_ylabel("Fraction of the entry mass released above")
    right.set_title("(b) Where the mass was released", loc="left", fontweight="bold")
    right.legend(frameon=False, loc="upper left", fontsize=8.5)
    for axes in (left, right):
        axes.grid(alpha=0.3)
    figure.suptitle("Novo Mesto (2020): releases fitted to the light curve", x=0.01, ha="left", fontweight="bold")
    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(FIGURE, dpi=150)
    print(f"figure: {FIGURE}")


def model_curve(model: LightCurveModel, meteoroid: mf.MeteoroidProperties) -> tuple[np.ndarray, np.ndarray]:
    """Height [m] and magnitude of the model light curve, sampled every 100 m."""
    heights = np.arange(model.observation.start_height_m, 15e3, -100.0)
    magnitudes = model.magnitudes(meteoroid, heights)
    shown = magnitudes < FAINT_MAGNITUDE
    return heights[shown], magnitudes[shown]


if __name__ == "__main__":
    main()
