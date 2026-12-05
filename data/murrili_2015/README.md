# Murrili (2015) data

Values transcribed from:

> Sansom, E. K., Bland, P. A., Towner, M. C., et al. (2020). Murrili meteorite's fall and recovery from Kati Thanda. *Meteoritics & Planetary Science* 55, 2157–2168. doi:[10.1111/maps.13566](https://doi.org/10.1111/maps.13566). Preprint [arXiv:2006.07151v2](https://arxiv.org/abs/2006.07151), the version read here.

> Towner, M. C., Jansen-Sturgeon, T., Cupák, M., et al. (2022). Dark-flight estimates of meteorite fall positions: issues and a case study using the Murrili meteorite fall. *Planetary Science Journal* 3, 44. doi:[10.3847/PSJ/ac3df5](https://doi.org/10.3847/PSJ/ac3df5) (CC BY 4.0). Preprint [arXiv:2108.04397v1](https://arxiv.org/abs/2108.04397), the version read here.

Only numbers (facts) are taken from the papers; no text, figures or tables are copied as such, and the PDFs are not part of this folder. Cite the papers when using these data.

This is an out-of-sample fall, added after the model freeze (tag `freeze-2026-12`). No input was chosen by looking at the find. The result is in [docs/murrili.md](../../docs/murrili.md).

## What Came from Where

| File / block | Source | Content |
|---|---|---|
| `recovered_meteorites.csv` | Sansom et al. (2020), Table 2 and Sect. 6 | The only find: 1.68 kg at 29.260890° S, 137.537650° E (WGS84), dug out on 2015-12-31. The text gives the same point to four decimals (29.2609° S, 137.5376° E) |
| `observation` | Sansom et al. (2020), Table 2; Towner et al. (2022), Table 2 | Beginning 84.97 km at 29.29583° S, 137.20841° E, 10:43:45.526 UTC; last observed point 17.96 km at 29.26534° S, 137.47817° E; entry speed 13.68 ± 0.09 km/s. Heights above the WGS84 ellipsoid (Towner et al., Table 2) |
| `trajectory_uncertainty` | Sansom et al. (2020), Table 2 | Formal 1σ: 0.01° in RA and Dec of the radiant (0.01° in elevation, 0.027° in azimuth), 90 m/s |
| `reference_orbit` | Sansom et al. (2020), Table 3 | Pre-encounter elements, J2000, with 1σ formal errors |
| `meteoroid` | Sansom et al. (2020), Sect. 3.2; Towner et al. (2022), Sect. 3.1 | The paper's single-body dynamic model (below) |
| `monte_carlo` | Sansom et al. (2020), Sect. 3.2 | Entry mass 31–42.5 kg |
| `material` | Sansom et al. (2020), Sect. 6 | Class H5 |
| `era5_*.npz`, `terrain.npz` | Fetched by `scripts/analyse.py` | See the last section |

## Choices and Open Questions

- **Trajectory: the chord, not the published radiant.** The paper gives the apparent radiant as RA 337.38°, Dec −29.38° (J2000, from the points above 60 km). This is the direction of the velocity in an inertial frame: the DFN triangulates in one (Sect. 3.1), and the chord between the two published points plus the Earth's rotation gives 337.365°, −29.431°, within 0.02° of the paper's whole-trajectory radiant (337.35°, −29.43°). MeteorFall reads `observation.radiant` as the Earth-fixed apparent radiant, so these values would tilt the path to 66.6° (the paper: 68.5°) and move the start 2 km. A first 4-run test did this; the radiant was then removed. The chord has a slope of 68.4° at the beginning, and at the end point azimuth 82.59°, elevation 68.20°, the end state of Towner et al. (82.60°, zenith angle 21.80°). The entry speed is taken as Earth-fixed; MeteorFall then gets a geocentric speed of 8.244 km/s, the paper 8.245 ± 0.142 km/s.
- **Heights.** Towner et al. give the end height as "Height above WGS84" (17,960 ± 40 m). The beginning height of Sansom et al. is taken on the same datum. No geoid correction (EGM96 N = +7.2 to +7.9 m here).
- **Meteoroid: the published single-body model (variant `dfn_single_body`).** The extended Kalman smoother of Sansom et al. gives m0 = 37.9 ± 2.3 kg and a final mass of 1.9 ± 0.4 kg. It assumed a sphere (A = 1.21), cd = 1 (Γ = 0.5), a density of 3500 kg/m³ and an apparent ablation coefficient of 0.014 s²/km². The case uses these values: K = Γ A ρ^(−2/3) = 0.002625 m² kg^(−2/3), σ = 1.4 × 10⁻⁸ s²/m² (also the H class apparent value), 3500 kg/m³, 38 kg. The Monte Carlo draws 31 kg (the paper's α–β estimate) to 42.5 kg (37.9 + 2σ).
- **No fragmentation.** Towner et al. found the fit "relatively smooth, showing no evidence of major fragmentation", and only one impact splash was seen from the air. MeteorFall has no switch for a body that does not break, so the strength is set out of reach (10¹² Pa) and the thesis cascade never triggers. This is the paper's single-body assumption, not a strength. With the published parameters the body meets up to 5.6 MPa near 21 km (calm air), above the H class main range (0.9–5 MPa); the class default strength (2.1 MPa) would break it.
- **Shape of the stone.** MeteorFall draws a shape (drag factor 1.0–2.0 times a sphere's K) only for fragments born at a breakup. A body that never breaks keeps its luminous K to the ground, here 0.86 times a sphere's K in MeteorFall's units (Γ = 0.5 against Ceplecha's Γ(4) = 0.58). This K is the paper's assumption, made before the find; it is not fitted to it. Towner et al. matched the find best with 0.75 times a sphere's drag, so the closeness of the two values should be kept in mind.
- **The published parameters do not reproduce the published deceleration.** In calm air the model body reaches 17.96 km at 5.9 km/s after 5.75 s (observed 3.28 ± 0.21 km/s after 6.10 s) with 13 kg left. It slows below 3 km/s only at 14.8 km, with 10.8 kg. The classical single-body solution gives the same: m/m0 = exp(−σ(v0² − v²)/2) = 0.29 at 3.28 km/s, about 11 kg. The smoother's 1.9 kg comes from a filter whose mass state is not bound to σ. Nothing was changed for this (see docs/murrili.md).
- **Alternative variant (run outside `analyse.py`).** Decided before any comparison with the find: one stone per run released at the end state of Towner et al., Table 2 (17.96 km, 3.28 ± 0.21 km/s, azimuth 82.60 ± 0.05°, zenith angle 21.80 ± 0.05°, ±50 m in position, ±40 m in height), mass 1.5–2.3 kg (the smoother's terminal mass 1.9 ± 0.4 kg, the DFN's own pre-recovery range), 3500 kg/m³, shapes 1.0–2.0 times a sphere's K, ERA5 with the default wind error. `scripts/analyse.py` runs the full flight whenever a meteoroid is given, so this variant was run with the library on a copy of this case without the `meteoroid` block and with this `dark_flight_release`:

  ```json
  "dark_flight_release": {
    "label": "end of the bright flight", "epoch_utc": "2015-11-27T10:43:51.626",
    "lat_deg": -29.26534, "lon_deg": 137.47817, "height_m": 17960.0, "speed_m_s": 3280.0,
    "radiant_azimuth_deg": 262.6, "radiant_elevation_deg": 68.2, "ground_height_m": -5.1,
    "uncertainty": {"lat_deg": 0.00045, "lon_deg": 0.000515, "height_m": 40.0, "speed_m_s": 210.0,
                    "azimuth_deg": 0.05, "elevation_deg": 0.05},
    "stones": {"bulk_density_kg_m3": 3500.0, "mass_range_kg": [1.5, 2.3], "stones_per_run": 1}
  },
  "monte_carlo": {"fragment_drag_factor_sphere": [1.0, 2.0]}
  ```

- **Wind.** ERA5 at the fall time, with the default wind error. Sansom et al. used a 1 km WRF v3.7.1 run from NCEP FNL, a profile at the end point for 10:45 UTC (Fig. 7). Towner et al. compared WRF runs started at 18, 00 and 06 UTC (Fig. 5), preferred the 00 UTC run, and later re-ran it with WRF v3.9.1, which moved the fall line about 100 m south. The strongest wind exceeded 45 m/s from the west near 13.5–15 km. All profiles are published only as figures, so no sounding is entered and no `--wind sounding` variant is run.
- **Not read.** The Meteoritical Bulletin entry (lpi.usra.edu/meteor, "Murrili") refused the scripted request (HTTP 403) and needs a manual download. It is not needed for the inputs: the paper gives the find to six decimals.

## Finds

One meteorite, 1.68 kg, 13 × 7 × 6 cm, found at 42 cm depth in the lake mud. A 60 cm splash seen from a light aircraft on 2015-12-15 led to it; rain and the lake filling in January 2016 stopped any further search. Its measured density (3470 ± 10 kg/m³, Macke et al. 2016) and shape (sphericity 0.71–0.73, Towner et al.) are not used as inputs.

## ERA5 and Terrain

`era5_wind_subset_20151127T10.npz` and `era5_surface_20151127T10.npz` were fetched by `scripts/analyse.py` (ARCO-ERA5). Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels / on single levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6 and doi:10.24381/cds.adbb2d47), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

`terrain.npz`: ground heights above the WGS84 ellipsoid over 29.364–29.188° S, 137.14–137.62° E (the default box of `scripts/analyse.py`), from the AWS Terrain Tiles plus the EGM96 geoid height (+7.90 m). The lake surface is at −5.1 m. 25 cells far west of the strewn field (137.17–137.25° E) lie below −20 m, down to −160 m; they are tile artefacts and do not touch the stones. Global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution.
