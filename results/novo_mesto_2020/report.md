# Novo Mesto (Slovenia) 2020

L5 chondrite fall of 2020-02-28, 09:30 UTC, south-eastern Slovenia, in daylight. Trajectory from casual videos, three recovered stones. Used here as an independent test of the dark flight.

| | |
|---|---|
| Date and time (UTC) | 2020-02-28 09:30:32 |
| End of the luminous trajectory | 45.8552 deg N, 15.0639 deg E, 17.12 km (Slovenia) |
| Meteorite | L5 ordinary chondrite |
| Recovered | 3 stones, 0.720 kg |
| This analysis | dark flight from release; 43 stones per run from 4 published release points, ERA5 wind, terrain, 1000 runs |

## Summary

- **Orbit:** Apollo (crosses the Earth's orbit from outside), a = 1.462 AU, e = 0.610, i = 8.72 deg; Tisserand parameter T_J = 4.388 +- 0.006 (0 % of the clones below 3).
- **Origin:** the present semi-major axis lies in the region inside the belt's inner edge (nu6, a < 2.1 AU) (100 % of the clones); a hint, not a source (section 6).
- **Strewn field:** 43 stones released per run, sampled over the published mass ranges; stones of 1 g-469 g centred -5.56 km along and -2.05 km across the track from the end point.
- **Finds:** 3 finds of 1 g or more; 100 % have model stones within 250 m in some run (17 % of runs on average); where they were found, the model's stones are 0.22 times the found mass (median).
- **Material:** L5 ordinary chondrite.

## 1. The Fireball

The observed luminous trajectory and the radiant, reduced to the geocentric radiant and speed with the method of Ceplecha (1987).

| Quantity | Value | 1 sigma |
|---|---|---|
| Start (lat, lon, height) | 45.4405 deg N, 15.3237 deg E, 72.62 km |  |
| End (lat, lon, height) | 45.8552 deg N, 15.0639 deg E, 17.12 km |  |
| Entry speed (Earth-fixed) | 22.12 km/s | 0.014 km/s |
| Radiant elevation, azimuth (at the end point) | 47.36 deg, 156.18 deg | 0.029 deg, 0.074 deg |
| Apparent radiant (RA, Dec) | 331.08 deg, 5.43 deg |  |
| Geocentric radiant (RA, Dec) | 331.11 deg, 2.36 deg |  |
| Geocentric speed v_g | 19.014 km/s |  |
| Zenith attraction | 3.21 deg |  |

## 2. Atmospheric Flight

![Height against along-track distance and time of the fragments of a representative run.](figures/atmospheric_trajectory.png)

*Height against along-track distance and time of the fragments of a representative run.*

No fragmentation model: stones are released where the published analysis says they left the luminous flight, each point perturbed within its errors, with masses drawn log-uniform in the range and a drag factor each (times the stones' own K, a sphere's unless the case gives another):

| Release | Position | Height | Speed | Stones per run | Masses | Drag factor |
|---|---|---|---|---|---|---|
| main mass | 45.8644 deg N, 15.0578 deg E | 15.8 km | 3.0 km/s | 40 | 1 g-10 kg | 1-2 |
| fragment 12 | 45.8190 deg N, 15.0872 deg E | 21.9 km | 3.0 km/s | 1 | 166 g-303 g | 1-2 |
| fragment 14 | 45.8235 deg N, 15.0845 deg E | 21.3 km | 3.0 km/s | 1 | 124 g-200 g | 1-2 |
| fragment 16 | 45.8327 deg N, 15.0784 deg E | 20.1 km | 3.0 km/s | 1 | 337 g-661 g | 1-2 |

## 3. Strewn Field

![Model stones of all runs on the terrain, and the recovered meteorites; mass against along-track position below.](figures/strewn_field.png)

*Model stones of all runs on the terrain, and the recovered meteorites; mass against along-track position below.*

Configuration: 43 stones per run from 4 published release points, ERA5 wind, terrain, 1000 runs. Positions in the track frame: origin below the end of the luminous trajectory, along-track positive in the direction of flight (azimuth 336 deg), cross-track positive to the left. Statistics of stones of 1 g to 469 g.

|  | Model | Finds |
|---|---|---|
| Stones on the ground per run | 43.0 | 3 found |
| Mass on the ground per run | 43.11 kg (stones sampled over a mass range: not a mass budget) | 0.720 kg found |
| Largest stone (median over runs) | 8.31 kg | 469 g |
| Median along-track position | -5.56 km | -5.43 km |
| Mean cross-track position | -2.05 km | -2.00 km |
| Cross-track spread | 0.82 km | 0.62 km |
| Along-track shift per decade of mass | 3.58 km | 6.84 km |

What moves the field (correlation of each run's drawn input with its median along-track position):

- release0_azimuth_offset_deg: -0.02
- release0_elevation_offset_deg: +0.02
- release0_height_offset_m: -0.00
- release0_lat_offset_deg: +0.13
- release0_lon_offset_deg: -0.03
- release0_speed_offset_m_s: +0.03
- release1_azimuth_offset_deg: -0.02
- release1_elevation_offset_deg: -0.06
- release1_height_offset_m: +0.03
- release1_lat_offset_deg: -0.00
- release1_lon_offset_deg: +0.04
- release2_azimuth_offset_deg: +0.02
- release2_elevation_offset_deg: -0.06
- release2_height_offset_m: +0.05
- release2_lat_offset_deg: -0.04
- release2_lon_offset_deg: +0.01
- release3_azimuth_offset_deg: -0.03
- release3_elevation_offset_deg: +0.02
- release3_height_offset_m: +0.01
- release3_lat_offset_deg: +0.03
- release3_lon_offset_deg: -0.07
- east wind offset: -0.15
- north wind offset: +0.28
- wind speed factor: -0.56
- run-to-run spread of the median along-track position [km]: 1.13

## 4. Recovered Meteorites

The finds are not a complete sample: searches cover some places and not others, and small stones are rarely found. Each find is therefore compared with the model stones that land within 250 m of it: does the model put stones there, and of what mass? A model stone where nothing was found is no evidence against the model.

| Found on | Mass | Along [km] | Cross [km] | Runs with a stone within 250 m | Model mass there (median) | log10(found / model) |
|---|---|---|---|---|---|---|
| 2020-03-14 | 48 g | -6.52 | -2.85 | 10 % | 10.4 g | +0.67 |
| 2020-03-04 | 203 g | -5.43 | -1.74 | 32 % | 35 g | +0.76 |
| 2020-03-10 | 469 g | +0.87 | -1.41 | 9 % | 1.72 kg | -0.56 |

**Masses and positions, separated.** The model mass at a find mixes two things: the field is sorted by mass, so a field that is shifted puts heavier or lighter stones where the finds are.

|  | Model | Finds |
|---|---|---|
| Median mass of the stones of 1 g or more | 133 g | 203 g |
| Where the model puts stones of each found mass, minus where it was found (median) | +2.19 km along, +0.24 km across | - |

## 5. Orbit

![The orbit before the encounter among the planets.](figures/heliocentric_orbit.png)

*The orbit before the encounter among the planets.*

Heliocentric elements (J2000 ecliptic) before the encounter, from the Ceplecha (1987) reduction with the meteoroid at the Earth's position; clones drawn from the trajectory errors.

| Element | Model | Clones (median +- sd) | Vida et al. (2026) |
|---|---|---|---|
| a [AU] | 1.4622 | 1.4623 +- 0.0029 | 1.4549 +- 0.0035 |
| e | 0.6104 | 0.6104 +- 0.0006 | 0.60948 +- 0.00071 |
| i [deg] | 8.720 | 8.720 +- 0.024 | 8.776 +- 0.021 |
| Omega [deg] | 338.979 | 338.979 +- 0.000 | 338.993 +- 2.3e-05 |
| omega [deg] | 83.067 | 83.068 +- 0.109 | 82.76 +- 0.11 |
| q [AU] | 0.5697 | 0.5697 +- 0.0006 | 0.56817 +- 0.00047 |
| Q [AU] | 2.355 | 2.355 +- 0.005 | 2.3417 +- 0.0067 |
| T_J | 4.388 | 4.388 +- 0.007 | - |

![Orbit clones drawn from the trajectory errors, with T_J = 3 and the nearest resonances.](figures/orbit_uncertainty.png)

*Orbit clones drawn from the trajectory errors, with T_J = 3 and the nearest resonances.*

## 6. Origin

![The orbit among the asteroid belt, its escape routes and the near-Earth-object groups.](figures/source_region.png)

*The orbit among the asteroid belt, its escape routes and the near-Earth-object groups.*

- **Near-Earth object group:** Apollo 100 %.
- **Tisserand parameter with respect to Jupiter:** 4.388 +- 0.006; 0 % of the clones below 3 (the Jupiter-family-comet side).
- **Belt zone of the present semi-major axis:** region inside the belt's inner edge (nu6, a < 2.1 AU) 100 %.
- **Nearest Jupiter resonances:** 4:1 at -0.603 AU; 3:1 at -1.039 AU.

The belt zone of the present orbit is a hint, not an origin: after a body leaves the belt through a resonance, close encounters with the terrestrial planets change its semi-major axis. Escape-route probabilities need a near-Earth-object population model, which is not yet part of this analysis; the meteorite class is a prior the dynamics do not know (a stony meteorite on an orbit with T_J < 3 is still asteroidal). See docs/origin.md.

## 7. Material

|  |  |
|---|---|
| Class | L5 ordinary chondrite |
| Notes | Pre-atmospheric radius 20-50 cm (noble gases) or 40 +- 10 cm (gamma radionuclides); mass 115-1800 kg or 930 +- 230 kg. Recovered: 720 g in three stones. |
| Source | Vida et al. (submitted 2026), Table 7 of the data record |

Not given in case.json, so taken by default (see docs/materials.md):

| Property | Value | From |
|---|---|---|
| Ablation coefficient | 5e-09 s2/m2 | L class (data/materials.json) |

## 8. From the Solar System to the Ground

![From the Solar System to the strewn field (one representative run, all runs on the ground).](figures/approach.gif)

*From the Solar System to the strewn field (one representative run, all runs on the ground).*

## 9. Inputs and Data

| Input | Source |
|---|---|
| Trajectory | WMPL solver report (trajectory/20200228_093032_report.txt) and Table 3 of the data record |
| Trajectory errors | Table 3 of the data record (1 sigma; the azimuth and elevation are of the radiant, apparent, ground-fixed) |
| Release: main mass | dark_flight/darkflight_config.ini of the data record: the main terminal fragment slows to 3 km/s at 15.8 km; reference time 09:30:32.27 UTC plus 4.37 s |
| Release: fragment 12 | dark_flight/fragment_resolved_endpoints.csv of the data record: fragment 12, seen separating in the video and propagated to 3 km/s (Sec. 4.5); mass bracket 166-303 g |
| Release: fragment 14 | dark_flight/fragment_resolved_endpoints.csv of the data record: fragment 14, seen separating in the video and propagated to 3 km/s (Sec. 4.5); mass bracket 124-200 g |
| Release: fragment 16 | dark_flight/fragment_resolved_endpoints.csv of the data record: fragment 16, seen separating in the video and propagated to 3 km/s (Sec. 4.5); mass bracket 337-661 g |
| Monte Carlo ranges | Fragment shapes: 1.0-2.0 times a sphere's K at the stones' density, the project's standard range for every fall (issue #43); not fitted to these finds |
| Wind (ERA5) | 1 scenario(s): 2020-02-28 09:30 UTC |
| Wind error | Assumed (docs/wind.md#wind-error), one draw per run for the whole profile: wind speed x 0.85-1.15 as Moscati et al. (2026) on GFS, plus an east and a north offset of -2 to +2 m/s each, the size DFN_darkflight draws per layer. Not fitted to the finds. |
| Terrain | AWS Terrain Tiles (terrarium), zoom 12, 20 tiles; EGM96 geoid height +46.83 m added |
| Finds | 3 in recovered_meteorites.csv |
| Reference orbit | Table 3 of the data record (WMPL) |

Not given (each would add to the analysis):

- no meteoroid: mass, drag, ablation, density, strength, fragmentation events: the full flight and the strewn field

References:

- Vida, D., Segon, D., Segon, M., et al. (submitted 2026). Atmospheric entry, fragmentation, and recovery of the Novo Mesto L5 chondrite. Meteoritics & Planetary Science. Data: doi:10.5281/zenodo.23194261 (CC BY 4.0)

Attributions: ERA5 contains modified Copernicus Climate Change Service information (CC-BY 4.0); terrain from the AWS Terrain Tiles (USGS 3DEP, EU-DEM, SRTM and others; see docs/terrain.md); see data/novo_mesto_2020/README.md for the data of this fall.

## 10. Method and Limits

- **Flight:** single-body drag and ablation equations in the Earth-fixed frame (NRLMSISE-00 density, wind), integrated with a compiled Dormand-Prince 5(4) solver; drag coefficient as a function of Mach number below Mach 4 (Ceplecha 1987).
- **Fragmentation:** the events observed in the light curve, at their heights (dust released, fragments shed with a power-law mass distribution), or the thesis cascade; without a model, stones from the published release points.
- **Monte Carlo:** each run draws the trajectory within its errors, a wind scenario with one error for its whole profile, the event heights and the shape (drag) of each fragment; stones land on the terrain.
- **Orbit:** Ceplecha (1987) analytic reduction (rotation, gravity, zenith attraction), Earth from JPL DE440s.
- **Limits:** where the fragments leave the luminous flight matters more than their shape or material (Novo Mesto); fragments thrown sideways at a breakup are not modelled; the size of the wind's error is assumed from the literature, not taken from an ensemble; the analytic orbit is least accurate for slow, low-inclination meteoroids (its node); the finds are an incomplete sample. See docs/review.md, docs/novo_mesto.md and docs/origin.md.

---

Generated by MeteorFall 0.1.0 (commit 36bbb79) on 2026-12-05 08:18 UTC: `python scripts/analyse.py novo_mesto_2020` (1000 runs, 10000 orbit clones, seed 2020). Full results: `results.npz` (every stone of every run) and `summary.json` (key numbers) in this folder.
