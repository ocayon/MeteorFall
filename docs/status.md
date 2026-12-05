# Status: What Is Validated, and How Well

One page on where MeteorFall stands. The numbers come from `results/<fall>/` (1000 Monte Carlo runs and
10 000 orbit clones per fall, ERA5 winds, terrain), all five re-run on 2026-12-05 after phase A: one wind error
per run for the whole profile (#4), ERA5 up to 1 hPa (#40), fragment drag in sphere units (#43) and a dispersion
floor at separation (#3). The wind error widens the fields 1.2–6 times sideways; Žďár's stones moved 4.5 km
up-track, away from its finds (#43); the other medians moved by at most 0.6 km. The orbits did not change. This
state of the model is frozen (tag `freeze-2026-12`): new falls are added without tuning it. How each fall is set
up is in its `data/<fall>/README.md`.

## The Five Falls

| Fall | Strewn field from | Finds compared | Runs with a model stone at a find | Model mass at the finds (median) | Median along track, model / finds |
|---|---|---|---|---|---|
| Hamburg 2018 (H4) | Full flight, flares at the observed heights | 22 | 20 % | 3.2 × found | −3.97 / −0.53 km |
| Košice 2010 (H5) | Full flight, 8 published fragmentation events | 76 | 37 % | 1.5 × found | +6.67 / +6.23 km |
| Žďár nad Sázavou 2014 (L3.9) | Full flight, 4 published fragmentation events | 3 | 10 % | 2.5 × found | −14.37 / +1.39 km |
| Novo Mesto 2020 (L5) | 4 published release points | 3 | 17 % | 0.2 × found | −5.56 / −5.43 km |
| Saint-Pierre-le-Viger 2023 (L5-6) | 2 published release points | 93 | 14 % | 1.5 × found | +8.43 / +6.30 km |

"Runs with a model stone at a find" is the share of the 1000 runs that put a model stone of any mass within
250 m of a find, averaged over the finds. It replaces the share of finds covered in some run, which is now 100 %
for all five falls: with a wind error per run, the runs together reach every find. The model mass at a
find is the median mass of the model stones within 250 m of it. The medians along the track compare stones in
the mass range of the finds, so with few finds (Žďár, Novo Mesto) they mostly show where the finds happen to be.

| Fall | Orbit against the reference (model − reference) | Reference |
|---|---|---|
| Hamburg 2018 | a −0.005 AU, e −0.001, i −0.008°, Ω −0.008°, ω +0.03°: within 1σ | Brown et al. (2019) |
| Košice 2010 | a +0.001 AU, e +0.0002, i +0.01°, Ω +0.006°, ω +0.008°: within 1.3σ | Borovička et al. (2013a) |
| Žďár nad Sázavou 2014 | a +0.001 AU, e +0.0001, i +0.001°, Ω +0.004°, ω −0.02°: within 1.1σ | Spurný et al. (2020) |
| Novo Mesto 2020 | a +0.007 AU, e +0.0009, i −0.06°, ω +0.3°: within 2σ; Ω −0.014° | WMPL (Vida et al.) |
| Saint-Pierre-le-Viger 2023 | a +0.005 AU, e +0.002, i +0.014°, ω +0.06°: within 1σ; Ω −0.086° | Telescopic orbit (JPL #13) |

The node Ω is known to better than 0.001° from WMPL and telescopes. The analytic method (Ceplecha 1987) misses it
by 0.01–0.09°, most at low inclination (2023 CX1: i = 3.4°).

**Light curve.** With the authors' fragmentation events, eroding fragments and flying grains, MeteorFall
reproduces MetSim's Novo Mesto light curve to 0.2–0.25 mag at all heights ([novo_mesto.md](novo_mesto.md#eroding-fragments)).
Fitted to the light curve alone, the releases of mass reproduce it to 0.28 mag rms and place the main flare
within 0.2 km of the authors'; on a test curve made with MetSim's eroding events the fit gives back the entry
mass to 5 % ([novo_mesto.md](novo_mesto.md#releases-fitted-to-the-light-curve)).

## What Is Validated

- **Dark flight.** MeteorFall agrees with the published dark flight of Novo Mesto (Vida et al. 2026) within 100–240 m for the same release and wind.
- **Orbit.** Within the published uncertainties for all five falls, except the node at the level above.
- **Strewn fields from published fragmentation or release points.** Košice (97 % of 76 finds) and Žďár (all 3)
  are covered; Saint-Pierre-le-Viger's mass sorting along the track matches the finds.
- **Light curve** from mass loss, with the luminous efficiency of Borovička et al. (2020).
- **Inputs.** Published radiants, WMPL reports, ERA5 winds, terrain and material defaults by meteorite class
  ([materials.md](materials.md)).

## Known Gaps, Most Important First

1. **Where the fragments leave the luminous flight.** It decides where the stones land more than shape,
   material or ablation (Novo Mesto). Hamburg's stones land 3.4 km up-track of the finds, as in Brown et
   al.'s own model; the cause is still open. The releases of mass can now be fitted to an observed light curve.
   At Saint-Pierre-le-Viger the fit puts the main release 100 m from the published one, but leaves one 46 kg
   body after the flare whose stones land 4 km too far, so the strewn field does not improve
   ([saint_pierre_le_viger.md](saint_pierre_le_viger.md)). Fragments that keep glowing after they separate, which
   carry the stones, are not fitted yet ([#1](https://github.com/ocayon/MeteorFall/issues/1)). Above 60 km its
   light is 4–5 mag fainter than any single-body model allows.
   Related: per-event fragment mass ranges and fragments that break again ([#9](https://github.com/ocayon/MeteorFall/issues/9)).
2. **The model mass at the finds mixes mass with position.** The model's stones are not too heavy: the
   median masses match (Hamburg 10 g model against 17 g found, Košice 8 g against 9 g). The field is sorted by
   mass, so a shifted field puts heavier stones where the finds are. Hamburg: the model puts stones of the
   found masses about 2 km up-track of where they were found. Košice: along the track the masses match, but
   the small stones lie about 0.5 km too far sideways, which points to the ERA5 crosswind. The wind error per
   run (#4) lowered Košice's ratio from 4.7 to 1.5 by spreading the field, not by moving it. The report shows
   masses and positions separately (section 4). An ERA5 ensemble for the wind: [#4](https://github.com/ocayon/MeteorFall/issues/4).
3. **Žďár's fragments with sphere drag.** Since fragment drag is counted in sphere units (#43, 1–2 times a
   sphere), the stones of the found masses land 5.8 km up-track of Žďár's three finds, against 1.0 km before;
   the share of runs with a stone at a find fell from 50 % to 10 %. The finds want less drag than a sphere, or
   later fragmentation. Hamburg and Košice moved much less. Left as it is for the freeze.
4. **Fragments thrown sideways.** About 30 small finds of Saint-Pierre-le-Viger lie 0.5–1 km north of the
   model's band; the paper explains them with ejection up to 5° at the flare. The model has none ([#3](https://github.com/ocayon/MeteorFall/issues/3)).
5. **Erosion is in the forward model, not yet in the fit.** Eroding fragments and flying grains reproduce
   MetSim's Novo Mesto light curve to 0.2–0.25 mag at all heights ([light curve](novo_mesto.md#eroding-fragments)).
   The release fit still releases dust at once with a short flare ([#1](https://github.com/ocayon/MeteorFall/issues/1)).
6. **The orbit's node at low inclination.** A numerical (N-body) orbit would remove the 0.01–0.09° offsets ([#6](https://github.com/ocayon/MeteorFall/issues/6)).
7. **The end point of the trajectory is not varied** in the Monte Carlo (only the radiant and speed); for
   Košice its error is about ±1 km ([#5](https://github.com/ocayon/MeteorFall/issues/5)).
8. **Escape routes** (which part of the asteroid belt the meteoroid came from, with probabilities) need a
   near-Earth-object population model ([origin.md](origin.md), [#7](https://github.com/ocayon/MeteorFall/issues/7)).

Output for searching a fresh fall (a GFS default wind and a KML/GPX export) is [#8](https://github.com/ocayon/MeteorFall/issues/8).

## Development Record

What has been built, in order, from the thesis port to now. Planned work is in the
[issues](https://github.com/ocayon/MeteorFall/issues).

- [x] Model summary and code review ([docs](README.md))
- [x] Python port reproducing the thesis results, verified against the original MATLAB code (tag `thesis-reproduction`, [details](reproduction.md))
- [x] Bug fixes from the review, one commit each, with their effect on the results ([fix log](review.md#fix-log)). The orbit now agrees with Brown et al. (2019) within 1σ in all five elements
- [x] Compiled integrator (numba): a fall in 0.2 s, 1000-run Monte Carlo sets in under a minute
- [x] Fragmentation calibrated on the flares Brown et al. observed; comparison with each recovered meteorite ([review](review.md))
- [x] ERA5 winds and terrain, fetched automatically ([wind](wind.md), [terrain](terrain.md))
- [x] Orbit Monte Carlo with NEO group, Tisserand parameter, belt zone and resonances ([origin](origin.md))
- [x] Falls as data and one script per fall, with a report ([cases](cases.md))
- [x] Five falls: Hamburg, Košice, Žďár nad Sázavou, Novo Mesto ([dark-flight test](novo_mesto.md)), Saint-Pierre-le-Viger (2023 CX1); accuracy per fall above
- [x] Material defaults by meteorite class, with sources ([materials](materials.md))
- [x] Import from a WMPL trajectory report (`scripts/import_wmpl.py`)
- [x] Light curve of a simulated fall, tested on Novo Mesto ([light curve](novo_mesto.md#light-curve))
- [x] Entry mass and releases of mass fitted to an observed light curve ([fit](novo_mesto.md#releases-fitted-to-the-light-curve))
- [x] Eroding fragments and flying grains in the forward model, as MetSim's; MetSim's Novo Mesto light curve reproduced ([erosion](novo_mesto.md#eroding-fragments))
- [x] Camera trajectories for screened fireballs: GMN and UKMON searched automatically, other networks listed with their access route ([screening](screening.md#camera-trajectories-gmn-and-ukmon))
- [x] Fireball found and tracked in videos, tested on the open Ådalen videos ([video](video.md)); calibration and triangulation are left to the networks and WMPL ([#30](https://github.com/ocayon/MeteorFall/issues/30))
- [x] Phase A re-run of the five falls; model frozen for new falls (tag `freeze-2026-12`)
