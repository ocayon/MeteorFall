"""Novo Mesto (2020): MeteorFall's light curve against the observed one and MetSim's.

The meteoroid is flown with the authors' nominal MetSim fragmentation solution (Vida et al., data record,
CC BY 4.0): 2100 kg at 72 km, density 3400 kg/m^3, Gamma A = 0.8, sigma = 0.005 s^2/km^2, and the ten
fragmentation events of ``metsim_fragmentation_events.csv`` anchored at their heights. MetSim's eroding
fragments ("EF") become dust; its fragments ("F") are shed as fragments. The light curve of
``meteorfall.lightcurve`` is compared, against height, for two luminous efficiencies, with

* the observed light curve (``light_curve_station_scaled.csv``: video stations scaled to Sesvete), and
* MetSim's light curve of the same solution (``metsim_light_curve.csv``).

This tests the luminous efficiency and the conversion of mass loss into light, not the fragmentation: the
events are the authors'. The figure goes to ``docs/figures/novo_mesto_light_curve.png``.

Then the eroding fragments (issue #2): MetSim's "EF" events flown as eroding fragments, with MetSim's erosion and
ablation coefficients (``metsim_fragmentation_entries.txt``), against the same events taken as dust released at
once, each with the grains' light as a short flare or with the grains flying (``meteorfall.grains``). The
figure goes to ``docs/figures/novo_mesto_light_curve_erosion.png``.

The heights of the data record (events, observed and MetSim curves) are above the EGM96 geoid, like WMPL's;
the case and the model are above the WGS84 ellipsoid, so the geoid height N of the site is added to them.

    python scripts/studies/novo_mesto_light_curve.py
"""

import csv
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import meteorfall as mf
from meteorfall.dynamics import FragmentDynamics, IntegrationSettings
from meteorfall.fragmentation import FragmentationEvent
from meteorfall.lightcurve import model_light_curve

DATA = mf.load_case("novo_mesto_2020").data_dir
GEOID_M = mf.load_case("novo_mesto_2020").terrain.geoid_height_m
"""EGM96 geoid height N at the end point [m]: data-record heights (above the geoid) + N = heights above the ellipsoid."""
FIGURE = Path(__file__).resolve().parents[2] / "docs" / "figures" / "novo_mesto_light_curve.png"
EROSION_FIGURE = FIGURE.with_name("novo_mesto_light_curve_erosion.png")
EXPOSURE_S = 1.0 / 30.0
"""Video frame: the erosion comparison averages the model over it, as the fit does."""


def read_table(path: Path) -> list[list[str]]:
    with path.open(encoding="utf-8") as file:
        return [row for row in csv.reader(file) if row and not row[0].startswith("#")]


def observed_light_curve() -> tuple[np.ndarray, np.ndarray]:
    """Height [km] and absolute magnitude of every station point."""
    rows = [row for row in read_table(DATA / "light_curve_station_scaled.csv") if len(row) >= 3 and row[0].strip()]
    values = np.array([[float(r[1]), float(r[2])] for r in rows])
    return values[:, 0] + GEOID_M / 1e3, values[:, 1]


def metsim_light_curve() -> tuple[np.ndarray, np.ndarray]:
    rows = read_table(DATA / "metsim_light_curve.csv")[1:]
    values = np.array([[float(r[1]), float(r[2])] for r in rows])
    keep = (values[:, 0] < 80.0) & (values[:, 1] < 0.0)
    return values[keep, 0] + GEOID_M / 1e3, values[keep, 1]


def metsim_entries() -> list[dict]:
    """MetSim's fragmentation entries (``metsim_fragmentation_entries.txt``): type, height [km], number, mass [%],
    ablation and erosion coefficients [s^2/km^2] (None where the entry leaves them unchanged)."""
    entries = []
    for line in (DATA / "metsim_fragmentation_entries.txt").read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = [f.strip() for f in line.split("#")[0].split(",")]
        number = lambda text: float(text) if text else None  # noqa: E731
        entries.append({"type": fields[0], "height_km": float(fields[1]), "number": int(fields[2]),
                        "mass_percent": float(fields[3]), "sigma": number(fields[4]), "erosion": number(fields[6])})  # fmt: skip
    return entries


def metsim_meteoroid(eroding: bool = False) -> mf.MeteoroidProperties:
    """The MetSim nominal solution as a MeteorFall meteoroid with height-anchored events.

    Args:
        eroding (bool): Fly MetSim's eroding fragments ("EF") as eroding fragments, with MetSim's erosion and
            ablation coefficients (issue #2). False: they release their mass as dust at once.
    """
    rows = list(csv.DictReader((DATA / "metsim_fragmentation_events.csv").open(encoding="utf-8")))
    entries = metsim_entries()
    events = []
    for row, entry in zip(rows, entries, strict=True):
        fraction = float(row["released_fraction"])
        height = float(row["height_m"]) + GEOID_M
        assert abs(entry["height_km"] * 1e3 - float(row["height_m"])) < 1.0 and entry["type"] == row["mode"]
        if row["mode"] == "EF" and eroding:
            sigma = None if entry["sigma"] is None else entry["sigma"] * 1e-6
            event = FragmentationEvent(math.inf, (0.0, 0.0), (0.0, 0.0), 0, height_m=height,
                                       eroding_fraction=(fraction, fraction), n_eroding=entry["number"],
                                       erosion_coefficient=entry["erosion"] * 1e-6,
                                       eroding_ablation_coefficient=sigma)  # fmt: skip
        elif row["mode"] == "EF":  # eroding fragment taken as dust: its grains ablate quickly
            event = FragmentationEvent(math.inf, (fraction, fraction), (0.0, 0.0), 0, height_m=height)
        else:  # "F": discrete fragments
            event = FragmentationEvent(math.inf, (0.0, 0.0), (fraction, fraction), int(row["number"]), mass_index=2.0,
                                       height_m=height)  # fmt: skip
        events.append(event)
    mass = float(rows[0]["parent_mass_before_kg"])
    density = 3400.0
    return mf.MeteoroidProperties(mass, 0.8 * density ** (-2.0 / 3.0), 5e-9, density, math.inf, 0.25, events=tuple(events))


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")
    case = mf.load_case("novo_mesto_2020")
    observation = case.observation
    atmosphere = mf.AtmosphereTable.nrlmsise00(observation.end_lat_deg, observation.end_lon_deg, observation.epoch_utc)
    wind = case.winds("era5")[0]
    meteoroid = metsim_meteoroid()
    settings = IntegrationSettings(record_tracks=True)
    result = mf.simulate_fall(observation, meteoroid, atmosphere, wind, mf.NumpyRandomSource(1), settings)
    dynamics = FragmentDynamics(meteoroid, atmosphere, wind, observation.ground_height_m, settings)
    observed_h, observed_m = observed_light_curve()
    metsim_h, metsim_m = metsim_light_curve()

    print("Novo Mesto light curve: MeteorFall (MetSim events) against observed and MetSim")
    print(f"{'efficiency':>21} {'flare s':>8} | {'peak (mag @ km)':>16} | {'mean |obs-model| 20-50 km':>26}")
    curves = {}
    for efficiency in ("borovicka2020", "ceplecha_revelle2005"):
        for flare_s in (0.05, 0.1, 0.2):
            lc = model_light_curve(result, dynamics, atmosphere, dust_flare_s=flare_s, efficiency=efficiency)
            order = np.argsort(lc.height_m)
            finite = np.isfinite(lc.magnitude[order])
            model_at_obs = np.interp(observed_h * 1e3, lc.height_m[order][finite], lc.magnitude[order][finite])
            band = (observed_h > 20.0) & (observed_h < 50.0)
            residual = float(np.mean(np.abs(observed_m[band] - model_at_obs[band])))
            h, m = lc.peak
            print(f"{efficiency:>21} {flare_s:8.2f} | {m:7.2f} @ {h / 1e3:5.1f} km | {residual:26.2f}")
            curves[(efficiency, flare_s)] = lc
    peak = int(np.argmin(observed_m))
    print(f"observed peak {observed_m[peak]:.2f} mag at {observed_h[peak]:.1f} km; "
          f"MetSim {metsim_m.min():.2f} mag at {metsim_h[np.argmin(metsim_m)]:.1f} km")

    FIGURE.parent.mkdir(parents=True, exist_ok=True)
    figure, axes = plt.subplots(figsize=(7.5, 5.0), layout="constrained")
    axes.scatter(observed_h, observed_m, s=8, color="#e8590c", label="Observed (video, scaled to Sesvete)", zorder=3)
    axes.plot(metsim_h, metsim_m, color="#868e96", linewidth=1.5, label="MetSim, nominal solution of the authors")
    for (efficiency, color, label) in (("borovicka2020", "#1c7ed6", "Borovička et al. 2020"),
                                       ("ceplecha_revelle2005", "#74c0fc", "Ceplecha & ReVelle 2005")):  # fmt: skip
        lc = curves[(efficiency, 0.05)]
        shown = np.isfinite(lc.magnitude)
        axes.plot(lc.height_m[shown] / 1e3, lc.magnitude[shown], color=color, linewidth=1.8,
                  label=f"MeteorFall, same events, efficiency of {label}")  # fmt: skip
    axes.set_xlim(80.0, 15.0)
    axes.set_ylim(-8.0, -22.0)
    axes.set_xlabel("Height [km]")
    axes.set_ylabel("Absolute magnitude")
    axes.set_title("Novo Mesto (2020): light curve", loc="left", fontweight="bold")
    axes.grid(alpha=0.3)
    axes.legend(frameon=False, loc="upper left", fontsize=8.5)
    figure.savefig(FIGURE, dpi=150)
    print(f"figure: {FIGURE}")
    erosion_comparison(observation, atmosphere, wind, observed_h, observed_m, metsim_h, metsim_m)


def mean_deviation(curve, heights_km: np.ndarray, magnitudes: np.ndarray, band: tuple[float, float]) -> float:
    """Mean |reference - model| [mag] at the reference points inside a height band [km]."""
    order = np.argsort(curve.height_m)
    finite = np.isfinite(curve.magnitude[order])
    model = np.interp(heights_km * 1e3, curve.height_m[order][finite], curve.magnitude[order][finite])
    inside = (heights_km > band[0]) & (heights_km < band[1])
    return float(np.mean(np.abs(magnitudes[inside] - model[inside])))


def erosion_comparison(observation, atmosphere, wind, observed_h, observed_m, metsim_h, metsim_m) -> None:
    """MetSim's eroding fragments as dust at once or eroding, grains as flares or flying (issue #2)."""
    settings = IntegrationSettings(record_tracks=True)
    variants = {}
    for eroding in (False, True):
        meteoroid = metsim_meteoroid(eroding)
        result = mf.simulate_fall(observation, meteoroid, atmosphere, wind, mf.NumpyRandomSource(1), settings)
        dynamics = FragmentDynamics(meteoroid, atmosphere, wind, observation.ground_height_m, settings)
        for grains in ("flare", "flight"):
            variants[(eroding, grains)] = model_light_curve(result, dynamics, atmosphere, exposure_s=EXPOSURE_S,
                                                            grains=grains)  # fmt: skip
    labels = {(False, "flare"): "dust at once, flare 0.05 s", (False, "flight"): "dust at once, grains fly",
              (True, "flare"): "eroding, flare 0.05 s", (True, "flight"): "eroding, grains fly"}  # fmt: skip
    print("\nEroding fragments (issue #2): mean |reference - model| [mag], model averaged over a 1/30 s frame")
    print(f"{'MetSim EF events as':>28} | {'obs 40-72 km':>12} {'obs 20-40 km':>12} | {'MetSim 40-72':>12} "
          f"{'MetSim 20-40':>12} | {'peak':>14}")  # fmt: skip
    for key, curve in variants.items():
        h, m = curve.peak
        print(f"{labels[key]:>28} | {mean_deviation(curve, observed_h, observed_m, (40, 72)):12.2f} "
              f"{mean_deviation(curve, observed_h, observed_m, (20, 40)):12.2f} | "
              f"{mean_deviation(curve, metsim_h, metsim_m, (40, 72)):12.2f} "
              f"{mean_deviation(curve, metsim_h, metsim_m, (20, 40)):12.2f} | {m:6.2f} @ {h / 1e3:4.1f} km")  # fmt: skip

    colors = {(False, "flare"): "#74c0fc", (False, "flight"): "#a9e34b", (True, "flare"): "#f59f00",
              (True, "flight"): "#1c7ed6"}  # fmt: skip
    figure, axes = plt.subplots(1, 2, figsize=(12.0, 5.0), layout="constrained", width_ratios=(1.6, 1.0))
    for axis, (left, right) in zip(axes, ((75.0, 15.0), (42.0, 28.0))):
        axis.scatter(observed_h, observed_m, s=8, color="#e8590c", label="Observed (video, scaled to Sesvete)",
                     zorder=3)  # fmt: skip
        axis.plot(metsim_h, metsim_m, color="#868e96", linewidth=2.5, alpha=0.6, label="MetSim, authors' solution")
        for key, curve in variants.items():
            shown = np.isfinite(curve.magnitude)
            axis.plot(curve.height_m[shown] / 1e3, curve.magnitude[shown], color=colors[key],
                      linewidth=1.8 if key == (True, "flight") else 1.2, label=f"MeteorFall: {labels[key]}")  # fmt: skip
        axis.set_xlim(left, right)
        axis.set_ylim(-9.0, -21.5)
        axis.set_xlabel("Height [km]")
        axis.grid(alpha=0.3)
    axes[0].set_ylabel("Absolute magnitude")
    axes[0].set_title("Novo Mesto (2020): MetSim's events, eroding fragments", loc="left", fontweight="bold")
    axes[1].set_title("Main flare", loc="left")
    axes[0].legend(frameon=False, loc="upper left", fontsize=8)
    figure.savefig(EROSION_FIGURE, dpi=150)
    print(f"figure: {EROSION_FIGURE}")


if __name__ == "__main__":
    main()
