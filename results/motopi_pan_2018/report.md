# Motopi Pan (Botswana) 2018

Howardite fall of 2018-06-02, 16:44 UTC, Central Kalahari Game Reserve, Botswana, from asteroid 2018 LA, discovered about 8 h before impact: the second asteroid seen in space before it fell on land. The fireball was filmed only by distant security cameras, which located its single bright flare (peak about -23 mag) at 27.8 +- 0.9 km; fragments were seen to continue below it. The trajectory is the asteroid's drag-free path of JPL solution 8 (Table 4), fitted to the telescopic astrometry with the video flare position and the satellite time as constraints. 23 meteorites (0.5-18 g, 122 g) were recovered over about 7 km. No fragmentation model is published: the headline variant breaks the body in one terminal event at the published flare height, with the share of mass that becomes stones assumed (0.1-10 %); the alternative variant runs the model's default cascade from the dynamic pressure at the flare. Out-of-sample case, added after the freeze (tag freeze-2026-12); nothing was chosen from the finds.

| | |
|---|---|
| Date and time (UTC) | 2018-06-02 16:44:01 |
| End of the luminous trajectory | 21.2436 deg S, 23.2630 deg E, 27.80 km (Central Kalahari Game Reserve, Botswana) |
| Meteorite | howardite |
| Recovered | 23 stones, 0.122 kg |
| This analysis | full flight; meteoroid 'published_flare', ERA5 wind, terrain, 1000 runs with sampled inputs |

## Summary

- **Orbit:** Apollo (crosses the Earth's orbit from outside), a = 1.374 AU, e = 0.430, i = 4.28 deg; Tisserand parameter T_J = 4.713 +- 0.001 (0 % of the clones below 3).
- **Origin:** the present semi-major axis lies in the region inside the belt's inner edge (nu6, a < 2.1 AU) (100 % of the clones); a hint, not a source (section 6).
- **Strewn field:** 40 stones and 181.77 kg on the ground per run, largest 38.1 kg; stones of 1 g-110 g centred +3.29 km along and -0.35 km across the track from the end point.
- **Finds:** 20 finds of 1 g or more; 80 % have model stones within 250 m in some run (0 % of runs on average); where they were found, the model's stones are 2.5 times the found mass (median).
- **Luminous end:** model fragments glow down to 17.2 km (observed: 27.80 km).
- **Material:** howardite.

## 1. The Fireball

The observed luminous trajectory and the radiant, reduced to the geocentric radiant and speed with the method of Ceplecha (1987).

| Quantity | Value | 1 sigma |
|---|---|---|
| Start (lat, lon, height) | 21.3789 deg S, 24.7725 deg E, 100.00 km |  |
| End (lat, lon, height) | 21.2436 deg S, 23.2630 deg E, 27.80 km |  |
| Entry speed (Earth-fixed) | 17.00 km/s | 0.001 km/s |
| Radiant elevation, azimuth (at the end point) | 23.73 deg, 95.74 deg | 0.01 deg, 0.01 deg |
| Apparent radiant (RA, Dec) | 234.55 deg, -13.31 deg |  |
| Geocentric radiant (RA, Dec) | 244.18 deg, -10.32 deg |  |
| Geocentric speed v_g | 12.351 km/s |  |
| Zenith attraction | 10.53 deg |  |

## 2. Atmospheric Flight

![Height against along-track distance and time of the fragments of a representative run.](figures/atmospheric_trajectory.png)

*Height against along-track distance and time of the fragments of a representative run.*

Fragmentation of the main body in the representative run:

| Height | Dynamic pressure | Speed | Mass before | Released as dust |
|---|---|---|---|---|
| 28.4 km | 5.87 MPa | 15.8 km/s | 5.07e+03 kg | 4.85e+03 kg |

The fragments glow (faster than 3 km/s) down to 17.2 km; the observed luminous trajectory ends at 27.80 km. Mass budget of the run: 5624.1 kg at entry, 119.44 kg on the ground, 656.1 kg ablated, 4848.6 kg released as dust.

## 3. Strewn Field

![Model stones of all runs on the terrain, and the recovered meteorites; mass against along-track position below.](figures/strewn_field.png)

*Model stones of all runs on the terrain, and the recovered meteorites; mass against along-track position below.*

Configuration: meteoroid 'published_flare', ERA5 wind, terrain, 1000 runs with sampled inputs. Positions in the track frame: origin below the end of the luminous trajectory, along-track positive in the direction of flight (azimuth 276 deg), cross-track positive to the left. Statistics of stones of 1 g to 110 g.

|  | Model | Finds |
|---|---|---|
| Stones on the ground per run | 40.0 | 23 found |
| Mass on the ground per run | 181.77 kg | 0.122 kg found |
| Largest stone (median over runs) | 38.1 kg | 17.9 g |
| Median along-track position | +3.29 km | -2.44 km |
| Mean cross-track position | -0.35 km | -0.78 km |
| Cross-track spread | 0.48 km | 0.39 km |
| Along-track shift per decade of mass | 6.79 km | 3.30 km |

What moves the field (correlation of each run's drawn input with its median along-track position):

- radiant azimuth: -0.01
- heights of the fragmentation events: -0.20
- mass_factor: +0.00
- radiant elevation: -0.04
- entry speed: -0.00
- strength_factor: +0.00
- east wind offset: -0.12
- north wind offset: +0.07
- wind speed factor: -0.26
- run-to-run spread of the median along-track position [km]: 1.99

## 4. Recovered Meteorites

The finds are not a complete sample: searches cover some places and not others, and small stones are rarely found. Each find is therefore compared with the model stones that land within 250 m of it: does the model put stones there, and of what mass? A model stone where nothing was found is no evidence against the model.

| Found on | Mass | Along [km] | Cross [km] | Runs with a stone within 250 m | Model mass there (median) | log10(found / model) |
|---|---|---|---|---|---|---|
| 2018-10-11 | 4.96 g | -4.42 | -1.19 | 0 % | 3.69 g | +0.13 |
| 2018-10-11 | 4.51 g | -3.87 | -0.82 | 0 % | 10.4 g | -0.36 |
| 2018-10-12 | 1.35 g | -3.58 | -0.66 | 0 % | - | - |
| 2018-10-11 | 3.95 g | -3.58 | -0.91 | 0 % | 10.4 g | -0.42 |
| 2018-10-11 | 8.55 g | -3.51 | -0.87 | 0 % | - | - |
| 2018-10-11 | 3.6 g | -3.49 | -0.77 | 0 % | - | - |
| 2018-10-12 | 4.35 g | -3.44 | -1.16 | 0 % | 6.44 g | -0.17 |
| 2018-10-12 | 2.71 g | -3.44 | -1.16 | 0 % | 6.44 g | -0.38 |
| 2018-10-11 | 2.59 g | -3.25 | -0.77 | 0 % | 17.5 g | -0.83 |
| 2018-10-12 | 4.93 g | -2.78 | -0.80 | 0 % | 12.7 g | -0.41 |
| 2018-10-12 | 6.19 g | -2.09 | -0.82 | 0 % | 14.3 g | -0.36 |
| 2018-10-10 | 13.2 g | -1.97 | -0.73 | 0 % | 16.2 g | -0.09 |
| 2018-10-12 | 1.85 g | -1.80 | -0.85 | 0 % | 19.2 g | -1.02 |
| 2018-10-12 | 7.6 g | -1.72 | -0.86 | 0 % | 19.4 g | -0.41 |
| 2018-10-12 | 3.76 g | -0.93 | -0.82 | 1 % | 21.5 g | -0.76 |
| 2018-10-10 | 10.1 g | -0.79 | -0.81 | 0 % | 17.7 g | -0.25 |
| 2018-10-12 | 4.73 g | -0.69 | -0.89 | 1 % | 20.7 g | -0.64 |
| 2018-10-12 | 8.85 g | +0.07 | -0.78 | 1 % | 21.3 g | -0.38 |
| 2018-10-09 | 4.28 g | +0.88 | -0.74 | 1 % | 28.2 g | -0.82 |
| 2018-06-23 | 17.9 g | +2.45 | +0.79 | 0 % | - | - |

**Masses and positions, separated.** The model mass at a find mixes two things: the field is sorted by mass, so a field that is shifted puts heavier or lighter stones where the finds are.

|  | Model | Finds |
|---|---|---|
| Median mass of the stones of 1 g or more | 1.41 kg | 4.62 g |
| Where the model puts stones of each found mass, minus where it was found (median) | -0.84 km along, -0.40 km across | - |

3 finds lighter than 1 g are not compared (the model follows stones of 1 g and more).

## 5. Orbit

![The orbit before the encounter among the planets.](figures/heliocentric_orbit.png)

*The orbit before the encounter among the planets.*

Heliocentric elements (J2000 ecliptic) before the encounter, from the Ceplecha (1987) reduction with the meteoroid at the Earth's position; clones drawn from the trajectory errors.

| Element | Model | Clones (median +- sd) | Jenniskens et al. (2021) |
|---|---|---|---|
| a [AU] | 1.3735 | 1.3735 +- 0.0003 | 1.37372 +- 0.00011 |
| e | 0.4303 | 0.4303 +- 0.0001 | 0.430304 +- 6.1e-05 |
| i [deg] | 4.279 | 4.279 +- 0.004 | 4.28364 +- 0.00043 |
| Omega [deg] | 71.881 | 71.881 +- 0.000 | 71.8782 +- 1.2e-05 |
| omega [deg] | 256.038 | 256.038 +- 0.023 | 256.043 +- 0.00055 |
| q [AU] | 0.7825 | 0.7825 +- 0.0001 | 0.782602 +- 2e-05 |
| Q [AU] | 1.964 | 1.964 +- 0.001 | 1.96484 +- 0.00016 |
| T_J | 4.713 | 4.713 +- 0.001 | 4.71234 +- 0.0003 |

![Orbit clones drawn from the trajectory errors, with T_J = 3 and the nearest resonances.](figures/orbit_uncertainty.png)

*Orbit clones drawn from the trajectory errors, with T_J = 3 and the nearest resonances.*

## 6. Origin

![The orbit among the asteroid belt, its escape routes and the near-Earth-object groups.](figures/source_region.png)

*The orbit among the asteroid belt, its escape routes and the near-Earth-object groups.*

- **Near-Earth object group:** Apollo 100 %.
- **Tisserand parameter with respect to Jupiter:** 4.713 +- 0.001; 0 % of the clones below 3 (the Jupiter-family-comet side).
- **Belt zone of the present semi-major axis:** region inside the belt's inner edge (nu6, a < 2.1 AU) 100 %.
- **Nearest Jupiter resonances:** 4:1 at -0.691 AU; 3:1 at -1.128 AU.

The belt zone of the present orbit is a hint, not an origin: after a body leaves the belt through a resonance, close encounters with the terrestrial planets change its semi-major axis. Escape-route probabilities need a near-Earth-object population model, which is not yet part of this analysis; the meteorite class is a prior the dynamics do not know (a stony meteorite on an orbit with T_J < 3 is still asteroidal). See docs/origin.md.

## 7. Material

|  |  |
|---|---|
| Class | howardite |
| Bulk density [kg/m3] | 2870 |
| Notes | HED polymict breccia: howardite, cumulate and basaltic eucrite and diogenite lithologies (Jenniskens et al. 2021, abstract and Table 12); classified as a howardite. Bulk density of MP-01 2850 +- 10 kg/m3 (laser scan), grain density 3260 kg/m3, porosity 13 %. The model uses the howardite class default, 2870 +- 140 kg/m3 (data/materials.json), not the density measured on the find. Cosmic-ray exposure age 22.8 +- 3.8 Myr. Pre-atmospheric size (Discussion): 'about 156 cm in diameter, with a mass of about 5,700 kg', from the absolute magnitude (+31.08 for G = 0), an albedo of about 0.25, a density of about 2.85 g/cm3, an impact energy of about 0.2 kt and the cosmogenic nuclides (radius times density). Other estimates in the paper: 133 +- 23 cm or 96 +- 17 cm for the V-type albedo 0.37 (G = 0 or 0.15); 8,700-14,500 kg from the infrasound energy (0.3-0.5 kt); the US Government satellite energy, 0.98 kt, is called likely overestimated. Origin: Vesta or the Vestoids through the nu6 resonance. |
| Source | Jenniskens et al. (2021): abstract, Results (non-destructive analysis of MP-01; video and infrasound), Discussion (meteoroid size); data/materials.json (howardite) |

Not given in case.json, so taken by default (see docs/materials.md):

| Property | Value | From |
|---|---|---|
| Bulk density | 2870 kg/m3 | howardite class (data/materials.json) |
| Ablation coefficient | 5e-09 s2/m2 | howardite class (data/materials.json) |

## 8. From the Solar System to the Ground

![From the Solar System to the strewn field (one representative run, all runs on the ground).](figures/approach.gif)

*From the Solar System to the strewn field (one representative run, all runs on the ground).*

## 9. Inputs and Data

| Input | Source |
|---|---|
| Trajectory | Jenniskens et al. (2021), Table 4 (JPL solution 8, latitude and longitude WGS84): start at the 100 km point, 16:44:01.59 UTC, 21.378885 S, 24.772478 E, speed 16.999 km/s relative to the atmosphere. Heights taken as above the WGS84 ellipsoid, as JPL's impact trajectories (Farnocchia et al. 2017 for 2008 TC3); the table does not state the datum, and the EGM96 geoid height here (+17.7 m) is far below the 0.9 km error of the flare height. |
| Trajectory errors | Jenniskens et al. (2021), Table 6: 1-sigma of the entry azimuth and elevation (0.01 deg each) and speed (0.001 km/s) at 100 km, JPL solution 8. The along-track position error at the flare (1-sigma footprint 2.14 x 0.34 km) is not drawn: MeteorFall does not vary the end point (issue #5). |
| Meteoroid and fragmentation | Headline variant. Entry mass 5,700 kg, the paper's adopted value (Discussion; see material.notes for what it rests on). Density: howardite class default 2870 kg/m3; ablation coefficient: class default 5e-9 s2/m2 (data/materials.json); shape-density coefficient: a sphere's K (case default). One fragmentation event, at the published flare height and terminal: 'The resulting bolide disrupted in a brief red flare, with fragments continuing further down, according to eyewitnesses' (Jenniskens et al. 2021); the flare peaked at about -23 mag and is the only flare in the light curve (Fig. 9). Its height, 27.8 +- 0.9 km (2 sigma), is from the video triangulation; the event is anchored to it and its height drawn +-0.9 km per run (monte_carlo). In calm air the unbroken body meets 6.3 MPa there. ASSUMPTIONS (nothing is published): the share of the mass that leaves the flare as stones, and their number and mass distribution. The dust fraction is drawn from 0.90-0.999 (stones 0.1-10 % of the mass at the flare), a wide range around the catastrophic disruptions of other falls (Saint-Pierre-le-Viger about 98 %, Egal et al. 2025); 40 stones on the model's default power law (s = 1); the stones break again in the model's cascade when the air pressure exceeds their scaled strength. Set before any comparison with the finds; not taken from the found masses or their total. |
| Monte Carlo ranges | Entry mass: 0.6-2.5 times 5,700 kg (log-uniform), from 3.5 t (a 133 cm sphere at 2850 kg/m3, the paper's size for the V-type albedo with G = 0; computed here) to 14.5 t (the upper infrasound estimate). Event height (variant published_flare): +-0.9 km, the paper's 2-sigma range of the flare height. Strength (variant default_cascade only): 0.888-1.124 times 6.34 MPa (log-uniform), the dynamic pressure from 28.7 to 26.9 km, the same height range. Fragment shapes: 1.0-2.0 times a sphere's K at the case density, the project's standard range (issue #43). Wind error: the default. Not fitted to the finds. |
| Wind (ERA5) | 1 scenario(s): 2018-06-02 16:44 UTC |
| Wind error | Assumed (docs/wind.md#wind-error), one draw per run for the whole profile: wind speed x 0.85-1.15 as Moscati et al. (2026) on GFS, plus an east and a north offset of -2 to +2 m/s each, the size DFN_darkflight draws per layer. Not fitted to the finds. |
| Terrain | AWS Terrain Tiles (terrarium), zoom 12, 18 tiles; EGM96 geoid height +17.68 m added |
| Finds | 23 in recovered_meteorites.csv |
| Reference orbit | JPL Horizons, 2018 LA (solution JPL#8, the solution of Jenniskens et al. 2021, Table 6), heliocentric ecliptic J2000 osculating elements at 2018-05-03.0 TDB, a month before impact. Table 6 gives JPL#8 at 2018-06-02.0 TDB (a = 1.37640 +- 0.00011 AU, e = 0.431861 +- 0.000061, i = 4.29741 +- 0.00043 deg, Omega = 71.869605 +- 0.000012 deg, omega = 256.04869 +- 0.00055 deg, q = 0.781986 +- 0.000020 AU), 17 h before impact and after the asteroid entered the Earth's Hill sphere (2018-06-01 07:27 TDB, Table 6 note), where the Earth's attraction has already changed a by 0.0027 AU. Between 2018-04-03 and 2018-05-03 the Horizons elements drift by 0.0011 deg in Omega and 0.0007 deg in omega. Sigmas: the formal 1-sigma of JPL#8 at 2018-06-02.0 (SBDB; none are given at the earlier epoch). T_J computed here (a_Jupiter = 5.2026 AU). Moscati et al. (2026) refit the orbit with SkyMapper astrometry submitted to the MPC later; that solution is not on JPL Horizons. |

References:

- Jenniskens, P., et al. (2021). The impact and recovery of asteroid 2018 LA. MAPS 56, 844-893. doi:10.1111/maps.13653. Preprint arXiv:2105.05997, the version read here (Tables 2, 4, 6, 7, 8; text on the video flare, infrasound and meteoroid size)
- JPL Horizons and SBDB, 2018 LA, solution JPL#8 (17 observations, solution date 2020-02-18; read 2026-12-05)
- Moscati, A., et al. (2026). From orbit to ground: pre-impact meteorite strewn field predictions for imminent impactors and meteorite recovery. arXiv:2609.01722 (comparison only)

Attributions: ERA5 contains modified Copernicus Climate Change Service information (CC-BY 4.0); terrain from the AWS Terrain Tiles (USGS 3DEP, EU-DEM, SRTM and others; see docs/terrain.md); see data/motopi_pan_2018/README.md for the data of this fall.

## 10. Method and Limits

- **Flight:** single-body drag and ablation equations in the Earth-fixed frame (NRLMSISE-00 density, wind), integrated with a compiled Dormand-Prince 5(4) solver; drag coefficient as a function of Mach number below Mach 4 (Ceplecha 1987).
- **Fragmentation:** the events observed in the light curve, at their heights (dust released, fragments shed with a power-law mass distribution), or the thesis cascade; without a model, stones from the published release points.
- **Monte Carlo:** each run draws the trajectory within its errors, a wind scenario with one error for its whole profile, the event heights and the shape (drag) of each fragment; stones land on the terrain.
- **Orbit:** Ceplecha (1987) analytic reduction (rotation, gravity, zenith attraction), Earth from JPL DE440s.
- **Limits:** where the fragments leave the luminous flight matters more than their shape or material (Novo Mesto); fragments thrown sideways at a breakup are not modelled; the size of the wind's error is assumed from the literature, not taken from an ensemble; the analytic orbit is least accurate for slow, low-inclination meteoroids (its node); the finds are an incomplete sample. See docs/review.md, docs/novo_mesto.md and docs/origin.md.

---

Generated by MeteorFall 0.1.0 (commit 36bbb79) on 2026-12-05 09:25 UTC: `python scripts/analyse.py motopi_pan_2018` (1000 runs, 10000 orbit clones, seed 2020). Full results: `results.npz` (every stone of every run) and `summary.json` (key numbers) in this folder.
