# Novo Mesto (2020): an Independent Test of the Dark Flight

## Overview

Hamburg's model stones land about 3.4 km up-track of the finds even after the fragmentation was calibrated on the observed flares and the luminous end ([review.md](review.md)). One candidate is the drag of the fragments, which depends on their shapes. Tuning that drag on Hamburg alone would hide any other error, so it is tested on a second fall instead.

Novo Mesto (Slovenia, 2020-02-28, L5 chondrite, three stones of 48, 203 and 469 g) has an open data package (Vida et al., submitted 2026; doi:10.5281/zenodo.23194261, CC BY 4.0) with:
- the release point of the dark flight;
- the WRF wind profile at the luminous end point;
- the authors' dark-flight endpoints for spheres and cones of 1 g to 50 kg from that release, computed with their own dark-flight code (not part of the public WMPL, which has no dark flight; its inputs come from WMPL utilities);
- the find coordinates.

The test has two questions:
1. Does MeteorFall's dark flight agree with the published one for the same inputs?
2. What drag do the real stones need, and is that consistent with Hamburg?

`scripts/studies/novo_mesto_dark_flight.py` runs it. The extracts used are in `data/novo_mesto_2020/` (see its README for attribution).

## Set-up

- **Release:** the common release point of the published dark flight (`dark_flight/darkflight_config.ini`): 45.86436° N, 15.05776° E, 15.8 km, 3.0 km/s, radiant azimuth 155.81° and elevation 47.39°, 4.37 s after 09:30:32.27 UTC. This is where the main terminal fragment slows to 3 km/s. Ground at 260 m, density 3400 kg/m³ (`mf.novo_mesto_2020_dark_flight_release()`). WMPL's heights are above the EGM96 geoid (mean sea level); MeteorFall works above the WGS84 ellipsoid, so the case adds the geoid height N = +46.8 m to the trajectory, the release points and the flat ground (15 847 m and 307 m above the ellipsoid).
- **Wind:** the published WRF profile, read with `mf.profile_from_sounding`; ERA5 for comparison. Both give heights above mean sea level, so they are raised by N as well (issue #16; before, the winds were 47 m too low, which moved the spheres' endpoints by 7–32 m).
- **Atmosphere:** NRLMSISE-00 at the release.
- **Drag:** a sphere, $K = \Gamma A \rho_m^{-2/3}$ with Ceplecha's $\Gamma(4)$ = 0.58, $A$ = 1.209 and $\rho_m$ = 3400 kg/m³, giving $K$ = 0.00310. The drag follows $\Gamma(M)$ below Mach 4 (R17). Other shapes are expressed as a factor on this $K$.

## Results

**1. Spheres: MeteorFall against the published dark flight, same release and wind.** The endpoints of 1 g to 50 kg spheres differ by 100–240 m. The published spread from source-state uncertainty (2.5–97.5 % of 200 clones) is about 1.1 km. The two codes agree on the dark flight.

**2. The published cone** corresponds to a drag factor of 2.40–2.45 relative to a sphere (1 g to 1 kg; the remaining distance is below 80 m).

**3. The found stones.** The table gives the distance of each stone's sphere landing point from its find, and the drag factor (relative to a sphere) that lands it closest to the find:

| Stone | Sphere, WRF: distance to find | Best factor, WRF | Distance at best factor | Best factor, ERA5 | Distance |
|---|---|---|---|---|---|
| 48 g | 3.9 km | 2.05 | 1.3 km | 2.30 | 0.66 km |
| 203 g | 4.7 km | 2.65 | 0.33 km | 2.90 | 0.21 km |
| 469 g | 0.87 km | 0.90 | 0.75 km | 0.95 | 0.49 km |

The authors found the same pattern with their dark flight (their Table 5): the two small stones match cones, the large one a sphere.

**4. Release points: where the stones left the luminous flight.** The common release point (15.8 km) is where the main mass slowed to 3 km/s. The authors also tracked fragments seen separating earlier, at 20–22 km and several km up-track (`fragment_resolved_endpoints.csv`). Released from there as plain spheres, the stones land near their finds:

| Release (height) | 48 g: distance to find | 203 g | 469 g |
|---|---|---|---|
| Common release (15.8 km), WRF | 3.9 km | 4.7 km | 0.87 km |
| Fragment 12 (21.9 km), WRF / ERA5 | 1.25 / 0.86 km | 1.01 / 1.47 km | 3.70 / 3.25 km |
| Fragment 14 (21.3 km), WRF / ERA5 | 1.10 / 0.90 km | 1.29 / 1.79 km | 3.45 / 2.98 km |

The two small stones fit fragments that separated at about 21–22 km. The 469 g stone fits the main mass at 15.8 km.

**5. Material and ablation are not the cause.** After the release a stone loses about 2 % of its mass, and still only 9 % with five times the ablation coefficient. That moves it by about 100 m. Extra mass loss also points the wrong way: a stone heavier at release flies further downrange, away from the up-track finds. An L5 chondrite is about as dense as Hamburg's H4, and the drag scales only as $\rho^{-2/3}$.

## What it Means

**The release point matters more than the shape.** From the common release, the two small stones seemed to need 2–3 times a sphere's drag (result 3). From the points where their fragments were seen to separate, plain spheres land within about 1 km of them (result 4). The large drag factors of result 3 were mostly a release-point effect. `case.json` now lists all four release points, and the Monte Carlo (`scripts/analyse.py novo_mesto_2020`) releases stones from each.

**Fragment shapes still spread the drag,** but how much is not settled by these three stones. The project keeps 1.0–2.0 times a sphere's drag for fragments, a physical range not fitted to any fall.

**The Hamburg offset is not the drag of the fragments.**
- Hamburg's fitted $K$ = 0.0046 is 1.48 times a sphere's. Its fragments are drawn between 1.0 and 2.0 times a sphere ($K$ × 0.67–1.35; since issue #43 the range is given in sphere units for every fall, [materials.md](materials.md)).
- To land on the finds, Hamburg's stones would need less drag than a sphere. Even pure sphere drag left them 2.3 km short (review.md).
- At Novo Mesto, spheres from the right release points land near the finds. Nothing here asks for less drag than a sphere.

So Hamburg's remaining offset comes from something the two falls do not share: the wind there (GFS and ERA5 agree, but no measured profile has been checked yet), the trajectory end point, or where the stones left the luminous flight. Hamburg's flares are anchored at their observed heights, but individual fragments separating elsewhere were not tracked there.

**What looking at fallen stones gives the model.** A fall with open data like this one checks the dark-flight code against an independent one, and here the two agree within 300 m. It also shows which assumption matters most: here, where each stone left the luminous flight. Neither depends on Hamburg. Each further fall with finds and published dark flight (2023 CX1, Žďár, Košice; [validation_data.md](validation_data.md)) adds to this.

## Light Curve

`scripts/studies/novo_mesto_light_curve.py` flies the meteoroid with the authors' nominal MetSim solution (2100 kg at 72 km, ten fragmentation events anchored at their heights) and computes its light curve with `meteorfall.lightcurve`, from the track of each fragment recorded during the integration (`IntegrationSettings(record_tracks=True)`). Each body radiates a fraction $\tau$ of the kinetic energy it loses to the air (the work of the drag and the ablation; gravity's work is not light, issue #10: counted before, it made the top of the curve up to 0.75 mag too faint, and Hamburg's dark above 75 km); the dust of each breakup radiates its kinetic energy in a flare that decays in 0.05 s. The fragmentation is the authors', so this tests the conversion of mass loss into light, not the fragmentation. Heights are above the WGS84 ellipsoid: the data record's (above the geoid) plus N = 46.8 m.

![Novo Mesto light curve](figures/novo_mesto_light_curve.png)

| Luminous efficiency | Peak | Mean deviation from the observed curve, 20–50 km |
|---|---|---|
| Borovička et al. (2020): 5 % for large bodies, 2.5 % for small ones at 15 km/s | −20.41 mag at 35.1 km | 0.51 mag |
| Ceplecha & ReVelle (2005), intrinsic | −18.39 mag at 35.1 km | 2.76 mag |
| Observed (video, scaled to Sesvete) | −20.57 mag at 34.5 km | |
| MetSim, same solution | −20.48 mag at 35.0 km | |

- **The efficiency of Borovička et al. (2020) reproduces the main flare and everything below 40 km.** It is the efficiency of the fragmentation models of meteorite-dropping fireballs, and MeteorFall uses it by default. The intrinsic efficiency of Ceplecha & ReVelle (2005) is about five times lower: 2–3 magnitudes too faint.
- **Above 40 km the model's flares are too sharp.** The early MetSim events are eroding fragments that shed their grains over seconds; here they release the dust at once. The observed curve rises smoothly there. Eroding fragments fix it (next section).
- **The dust flare time matters:** 0.05 s fits best (MetSim's main body loses most of its mass in about 0.06 s at the main flare); 0.2 s lowers the peak by 1.3 mag.

The light curve is the basis for fitting the fragmentation events of a fall to its observed light curve, which is what places the release points of the stones.

### Eroding Fragments

Nine of MetSim's ten events are eroding fragments ("EF"). Each splits off a fragment that erodes into grains of 0.1–1 g as it flies, with an erosion coefficient $\eta$ from 2.5 s²/km² (72 km) down to 0.05 s²/km² (29 km) (`metsim_fragmentation_entries.txt` of the data record). MeteorFall now flies them as such ([model](model.md#fragmentation), [#2](https://github.com/ocayon/MeteorFall/issues/2)). The same script compares four versions of MetSim's events: the eroding fragments flown as dust released at once (as above) or as eroding fragments; and the grains' light as the 0.05 s flare, or with every grain flying and slowing down as a single body, as in MetSim. The model is averaged over a video frame (1/30 s).

![Novo Mesto light curve with eroding fragments](figures/novo_mesto_light_curve_erosion.png)

| MetSim's "EF" events flown as | Observed, 40–72 km | Observed, 20–40 km | MetSim, 40–72 km | MetSim, 20–40 km | Peak |
|---|---|---|---|---|---|
| Dust at once, flare 0.05 s | 1.08 mag | 0.51 mag | 1.28 mag | 0.35 mag | −20.04 at 34.7 km |
| Dust at once, grains fly | 0.40 | 0.68 | 0.41 | 0.35 | −20.14 at 34.7 km |
| Eroding, flare 0.05 s | 0.59 | 0.54 | 0.56 | 0.43 | −19.86 at 34.3 km |
| **Eroding, grains fly** | **0.24** | **0.53** | **0.20** | **0.25** | −20.41 at 34.7 km |
| Observed | | | | | −20.57 at 34.5 km |

Mean absolute difference in magnitude at the observed points and at MetSim's.

- **With eroding fragments and flying grains, MeteorFall reproduces MetSim's light curve** to 0.2–0.25 mag at all heights, from the same events. The two codes are independent, so this tests the erosion, the grains and the luminous efficiency together.
- **Most of the old error above 40 km was the grains' flight.** A grain of 0.1–1 g shed at 70 km glows for about 1.3 s before it slows down; at 35 km for 0.05 s, which is why the 0.05 s flare fitted the main flare. Flying grains alone take the error above 40 km from 1.08 to 0.40 mag; erosion, which sheds the grains over up to 0.6 s instead of at once (90 % of the fragment at 72 km in 0.6 s, at 55 km in 0.2 s), takes it to 0.24 mag. All of MetSim's eroding fragments erode away before they slow down, so none reaches the ground.
- **Below 40 km the observed curve is matched as well as MetSim matches it** (0.53 mag). The remaining misses, such as the shoulder at 33–34 km after the main flare, are in MetSim's curve too: they belong to the events, not to how the light is made.
- **The flare stays the default** of `model_light_curve` and of the release fit, so the fit below and its numbers are unchanged. Fitting eroding releases with flying grains is the next step of the fit ([#1](https://github.com/ocayon/MeteorFall/issues/1)).

## Releases Fitted to the Light Curve

`scripts/studies/novo_mesto_light_curve_fit.py` fits where the meteoroid released its mass to the observed light curve alone, with `meteorfall.lightcurve_fit`. The main body may release dust at height-anchored events; the fit finds the entry mass and the fraction of the main body each event releases. The grains of the dust fly and slow down as single bodies ([eroding fragments](#eroding-fragments)), so dust released high up glows for up to seconds. The other properties are MetSim's (density 3400 kg/m³, $\Gamma A$ = 0.8, $\sigma$ = 0.005 s²/km²), the luminous efficiency is Borovička et al.'s, and the model curve is averaged over a video frame (1/30 s). It runs in two least-squares stages, with the Jacobian flown in parallel (about 40 s each on 11 cores):

1. **Grid:** a release every 1 km from the top of the observed curve to its bottom, heights fixed. The flares of a noisy light curve cannot be picked by eye or by peak detection (the stations scatter by ±0.5 mag), and the grid needs no such guess.
2. **Events:** the heights of the releases that take at least 0.5 % of the main body are fitted too, each between its neighbours. The smaller releases stay on the grid and stand for a gradual loss of mass.

![Novo Mesto light curve fit](figures/novo_mesto_light_curve_fit.png)

**Dust releases stand for MetSim's eroding fragments.** The test curve is the one MeteorFall computes for MetSim's ten events with its eroding fragments: the closest stand-in for the real fireball whose answer is known. The fit releases dust, not eroding fragments, and it still gives back:

| | MetSim's events | Fit to their curve |
|---|---|---|
| Entry mass | 2100 kg | 2205 kg (+5 %) |
| Main flare | 35.55 km (25 % of the main body), 35.15 km (96.5 %) | 35.48 km (31 %), 34.95 km (85 %) |
| Entry mass released above 60 / 45 / 37 km | 4.0 / 9.2 / 17.4 % | 6.5 / 9.6 / 12.9 % |
| rms | | 0.17 mag |

- **The main flare comes back to 0.2 km and the mass to 5 %.**
- **Above 45 km the released mass comes back** (9.6 % against 9.2 %). Between 45 and 37 km a third of it is missing: MetSim's event at 40 km sheds three fragments that keep glowing (5.7 % of the entry mass), which dust releases cannot stand for.
- **Below the main flare the fit spreads each event over several grid releases** (MetSim's 29.05 km event as releases at 28.6–32.5 km), because MetSim's last eroding fragments erode in 0.04–0.12 s, faster than the grid steps.
- Eroding releases were also tried in the fit (one fitted erosion coefficient for all releases, then one per release, and a fixed one). They are slower by more than a factor 30, because every release becomes a fragment whose grains are flown, and none fitted better in the runs that finished.

**On the observed curve** (rms 0.28 mag, from 70.6 to 17.8 km; 0.30 mag with the 0.05 s flare before):

| | MetSim (the authors' nominal solution) | MeteorFall fit |
|---|---|---|
| Entry mass | 2100 kg | 3520 kg |
| Main flare | 35.15 km (96.5 % of the main body), 35.55 km (25 %), 36.85 km (15 %) | 34.94 km (67 %), 35.56 km (32 %), 34.11 km (76 %) |
| Entry mass released above 60 / 45 / 37 km | 4.0 / 9.2 / 17.4 % | 3.8 / 5.2 / 5.2 % |
| Lower flares | 29.05 km (25 %), 23.55 km (60 %) | 32.3–28.6 km (12–4 % each); 23.6, 23.0 km (10 %, 10 %); 20.6–18.8 km (11–18 % each) |

- **The main flare is placed where the authors put it**, within 0.2 km, from the light curve alone. The fit adds a release at 34.1 km: the observed curve stays bright for 1 km after the peak, which MetSim's solution misses (the shoulder in the figure).
- **The entry mass is about 70 % above MetSim's.** Both are above the 930 ± 230 kg from radionuclides (Table 7 of the data record), which do not depend on the flight. The light gives about the mass times the luminous efficiency, uncertain by a factor 2 or more, so the fitted mass is uncertain by as much. The flying grains raise it from the 2920 kg of the flare model. The flare radiated all of the dust's kinetic energy with the efficiency at its release speed; flying grains radiate as they slow down, where the efficiency is lower (about 5.0 instead of 6.9 MJ per kg of grains released at 20 km/s), so more mass gives the same light.
- **The end of the light agrees with the observed end.** Below 17.1 km, where the cameras lost the fireball, the fitted model is at most −9.84 mag, 0.69 mag fainter than the last observed points (−10.53 mag). It slows below 3 km/s only at 14.3 km, but that is not what the cameras see.
- **The mass on the ground is not constrained.** The fitted main body ends with 17 kg, as one body because the fit releases only dust. That end state depends on the assumed luminous efficiency, drag and ablation, which the faint, slow end of the light hardly tests. The recovered stones (48–469 g) stay an independent check and are not fitted.
- **The deceleration is not fitted.** The WMPL report lists the measured positions along the track, and the fitted body runs ahead of them, by about 2 km at the end. Freeing the drag or the luminous efficiency would absorb that, but either one fits, with very different masses, so the data would not choose between them. The positions come from casual videos, whose timing errors are also possible. Tests and numbers are in issue #1.

What is still missing for the strewn field: fragments that keep glowing after they separate (MetSim's "F" events, here turned into dust), so that the fit places the stones and not only the dust; the synthetic test above shows what they hide (a third of the mass released between 45 and 37 km). Saint-Pierre-le-Viger (2023 CX1) has an open light curve and 100 finds: its fitted releases are the test of the strewn field ([#1](https://github.com/ocayon/MeteorFall/issues/1)).

## Not Done Here

- **The full flight to the ground.** The light curve above flies MetSim's events; the strewn field still starts from the published release points. The terminal fragments of the package (`terminal_fragments/`) would test the fragments' masses as well.
- **The full Monte Carlo with fragment releases** is in `results/novo_mesto_2020/report.md` (`scripts/analyse.py novo_mesto_2020`).

## Reference

Vida, D., Šegon, D., Šegon, M., et al. (submitted 2026). Atmospheric entry, fragmentation, and recovery of the Novo Mesto L5 chondrite. *Meteoritics & Planetary Science*. Data: doi:10.5281/zenodo.23194261 (CC BY 4.0).
