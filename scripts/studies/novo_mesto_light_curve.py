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


def metsim_meteoroid() -> mf.MeteoroidProperties:
    """The MetSim nominal solution as a MeteorFall meteoroid with height-anchored events."""
    rows = list(csv.DictReader((DATA / "metsim_fragmentation_events.csv").open(encoding="utf-8")))
    events = []
    for row in rows:
        fraction = float(row["released_fraction"])
        height = float(row["height_m"]) + GEOID_M
        if row["mode"] == "EF":  # eroding fragment: its grains ablate quickly, i.e. dust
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


if __name__ == "__main__":
    main()
