# Novo Mesto (2020): an Independent Test of the Dark Flight

## Overview

Hamburg's model stones land about 3.4 km up-track of the finds even after the fragmentation was calibrated on the observed flares and the luminous end ([review.md](review.md)). One candidate is the drag of the fragments, which depends on their shapes. Tuning that drag on Hamburg alone would hide any other error, so it is tested on a second fall instead.

Novo Mesto (Slovenia, 2020-02-28, L5 chondrite, three stones of 48, 203 and 469 g) has an open data package (Vida et al., submitted 2026; doi:10.5281/zenodo.23194261, CC BY 4.0) with:
- the release point of the dark flight;
- the WRF wind profile at the luminous end point;
- the WMPL dark-flight endpoints for spheres and cones of 1 g to 50 kg from that release;
- the find coordinates.

The test has two questions:
1. Does MeteorFall's dark flight agree with WMPL's for the same inputs?
2. What drag do the real stones need, and is that consistent with Hamburg?

`scripts/novo_mesto_dark_flight.py` runs it. The extracts used are in `data/novo_mesto_2020/` (see its README for attribution).

## Set-up

- **Release:** the common release point of the published dark flight (`dark_flight/darkflight_config.ini`): 45.86436° N, 15.05776° E, 15.8 km, 3.0 km/s, radiant azimuth 155.81° and elevation 47.39°, 4.37 s after 09:30:32.27 UTC. This is where the main terminal fragment slows to 3 km/s. Ground at 260 m, density 3400 kg/m³ (`mf.novo_mesto_2020_dark_flight_release()`).
- **Wind:** the published WRF profile, read with `mf.profile_from_sounding`; ERA5 for comparison.
- **Atmosphere:** NRLMSISE-00 at the release.
- **Drag:** a sphere, $K = \Gamma A \rho_m^{-2/3}$ with Ceplecha's $\Gamma(4)$ = 0.58, $A$ = 1.209 and $\rho_m$ = 3400 kg/m³, giving $K$ = 0.00310. The drag follows $\Gamma(M)$ below Mach 4 (R17). Other shapes are expressed as a factor on this $K$.

## Results

**1. Spheres: MeteorFall against WMPL, same release and wind.** The endpoints of 1 g to 50 kg spheres differ by 130–280 m. WMPL's own spread from source-state uncertainty (2.5–97.5 % of 200 clones) is about 1.1 km. The two codes agree on the dark flight.

**2. WMPL's cone** corresponds to a drag factor of 2.35–2.45 relative to a sphere (1 g to 1 kg; the remaining distance is below 110 m).

**3. The found stones.** The table gives the distance of each stone's sphere landing point from its find, and the drag factor (relative to a sphere) that lands it closest to the find:

| Stone | Sphere, WRF: distance to find | Best factor, WRF | Distance at best factor | Best factor, ERA5 | Distance |
|---|---|---|---|---|---|
| 48 g | 3.9 km | 2.05 | 1.3 km | 2.30 | 0.65 km |
| 203 g | 4.6 km | 2.65 | 0.33 km | 2.90 | 0.21 km |
| 469 g | 0.89 km | 0.90 | 0.75 km | 0.95 | 0.49 km |

The authors found the same pattern with WMPL (their Table 5): the two small stones match cones, the large one a sphere.

## What it Means

**Fragment shapes spread the drag by a factor of about 3.** Three stones of one fall need 0.9 to 2.9 times the drag of a sphere. Irregular, tumbling stones scatter this much, so the drag of each fragment should be drawn from a wide distribution. It should not be fixed or fitted to one fall.

**The Hamburg offset is not the drag of the fragments.**
- Hamburg's fitted $K$ = 0.0046 is 1.48 times a sphere's. Its fragments are drawn between 1.0 and 2.0 times a sphere ($K$ × 0.67–1.33).
- To land on the finds, Hamburg's stones would need less drag than a sphere. Even pure sphere drag left them 2.3 km short (review.md).
- At Novo Mesto the stones have at least a sphere's drag, and mostly more.
- Widening Hamburg's range to what Novo Mesto shows, 0.9–3.0 times a sphere ($K$ × 0.61–2.03), moves the Hamburg field further up-track: median −4.85 km against −3.91 km, with the finds at −0.53 km; 1000 runs, ERA5.

So Hamburg's remaining offset comes from something the two falls do not share: the wind there (GFS and ERA5 agree, but no measured profile has been checked yet), the trajectory end point, or the conditions at release.

**What looking at fallen stones gives the model.** A fall with open data like this one calibrates the spread of the fragment drag: 0.9–3 times a sphere here. It also checks the dark-flight code against an independent one, and here the two agree within 300 m. Neither depends on Hamburg. Each further fall with stones and published dark flight (2023 CX1, Winchcombe; [validation_data.md](validation_data.md)) narrows the distribution. With three stones the estimate is rough.

## Not Done Here

- **The full flight.** The fragmentation sequence (MetSim, ten events up to 9 MPa) and the terminal fragments (`terminal_fragments/`) are in the package. Running MeteorFall's entry and event model on them would test the fragmentation as well. Here the dark flight starts from the published release.
- **Shapes in the Hamburg default.** The Hamburg Monte Carlo keeps $K$ × 0.67–1.33. Widening it to the Novo Mesto range is supported by evidence, but it makes the Hamburg comparison worse, and the reason for that offset should be found first.

## Reference

Vida, D., Šegon, D., Šegon, M., et al. (submitted 2026). Atmospheric entry, fragmentation, and recovery of the Novo Mesto L5 chondrite. *Meteoritics & Planetary Science*. Data: doi:10.5281/zenodo.23194261 (CC BY 4.0).
