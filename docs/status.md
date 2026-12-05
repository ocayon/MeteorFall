# Status: What Is Validated, and How Well

One page on where MeteorFall stands. The numbers come from `results/<fall>/` (1000 Monte Carlo runs and
10 000 orbit clones per fall, ERA5 winds, terrain), all five re-run on 2026-12-05 after phase A: one wind error
per run for the whole profile (#4), ERA5 up to 1 hPa (#40), fragment drag in sphere units (#43) and a dispersion
floor at separation (#3). The wind error widens the fields 1.2–6 times sideways; Žďár's stones moved 4.5 km
up-track, away from its finds (#43); the other medians moved by at most 0.6 km. The orbits did not change. This
state of the model is frozen (tag `freeze-2026-12`): new falls are added without tuning it. Four have been added
since, as tests out of sample ([below](#four-falls-after-the-freeze)). How each fall is set up is in its
`data/<fall>/README.md`.

## The Five Development Falls

| Fall | Strewn field from | Finds compared | Runs with a model stone at a find | Model mass at the finds (median) | Median along track, model / finds |
|---|---|---|---|---|---|
| Hamburg 2018 (H4) | Full flight, flares at the observed heights | 22 | 20 % | 3.2 × found | −3.97 / −0.53 km |
| Košice 2010 (H5) | Full flight, 8 published fragmentation events | 76 | 37 % | 1.5 × found | +6.67 / +6.23 km |
| Žďár nad Sázavou 2014 (L3.9) | Full flight, 4 published fragmentation events | 3 | 9.6 % | 2.5 × found | −14.37 / +1.39 km |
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

## Four Falls After the Freeze

Added on the frozen model (tag `freeze-2026-12`): nothing in `src/` was changed, and no input was chosen by
looking at where the meteorites lie. Where a paper leaves an input open, the choice is stated in the fall's notes
and was made before the comparison.

| Fall | Strewn field from | Finds compared | Runs with a model stone at a find | Model mass at the finds (median) | Median along track, model / finds |
|---|---|---|---|---|---|
| Almahata Sitta 2008 (ureilite, 2008 TC3) | The asteroid's path; events at 44, 37.5 and 33 km; stones sized to the published fallen mass | 567 | 19 % | 19 × found | +2.83 / +2.99 km |
| Motopi Pan 2018 (howardite, 2018 LA) | One flare at 27.8 km; 0.1–10 % of the mass as 40 stones (assumed) | 20 | 0.3 % | 2.5 × found | +3.29 / −2.44 km |
| Winchcombe 2021 (CM2) | 11 published events (McMullan et al. 2024, Table 4): eroding fragments, then 3 fragments at 34.9 km | 10 | 4.3 % | 2.4 × found | +1.71 / +3.46 km |
| Murrili 2015 (H5) | Published single body, no fragmentation | 1 | 30 % | 5.6 × found | +6.11 / +5.80 km |

- **Almahata Sitta** ([notes](almahata_sitta.md)). The field lies where the finds are, with the same centre and
  width, but its stones are too heavy for where they land: the model drops stones of each found mass 9.6 km
  up-track of where such masses were found. Jenniskens et al. (2022) find the same with their own break-up model and explain it with
  small fragments carried in the asteroid's wake until the final collapse
  ([#64](https://github.com/ocayon/MeteorFall/issues/64)).
- **Motopi Pan** ([notes](motopi_pan.md)). The share of the mass that survives the single flare as stones is not
  published. The assumed 0.1–10 % puts 182 kg of mostly kilogram stones on the ground per run, against 0.12 kg of
  0.5–18 g finds. The model's few stones of the found masses land 0.8 km up-track and 0.4 km to the side of them
  ([#57](https://github.com/ocayon/MeteorFall/issues/57)). The end point's along-track error is about 2 km
  ([#5](https://github.com/ocayon/MeteorFall/issues/5)).
- **Winchcombe** ([notes](winchcombe.md)). The three fragments land where the seven small finds lie; the main body
  ends at 353 g against the 319.5 g main mass, but lands 1.4 km short. The paper lowers the drag below 35 km;
  MeteorFall keeps one drag value per body ([#55](https://github.com/ocayon/MeteorFall/issues/55)).
- **Murrili** ([notes](murrili.md)). With the published single-body parameters the body lands as one stone of
  about 10 kg, not 1.68 kg: those parameters do not reproduce the published deceleration. The stone still lands
  near the find, since along this fall line the place hardly changes with mass between 1 and 10 kg
  ([#56](https://github.com/ocayon/MeteorFall/issues/56)).

| Fall | Orbit against the reference (model − reference) | Reference |
|---|---|---|
| Almahata Sitta 2008 | a −0.0017 AU, e −0.0005, i +0.005°, Ω −0.10°, ω +0.22° | Telescopic orbit (JPL #18) |
| Motopi Pan 2018 | a −0.0002 AU, e −0.00004, i −0.005°, Ω +0.003°, ω −0.005° | Telescopic orbit (JPL #8) |
| Winchcombe 2021 | a −0.0004 AU, e −0.00003, i +0.0001°: within 0.2σ; Ω +0.16°, ω −0.16° | McMullan et al. (2024) |
| Murrili 2015 | a −0.004 AU, e −0.0003, i +0.018°, ω +0.009°: within 0.3σ; Ω −0.070° | Sansom et al. (2020) |

The telescopic orbits are known far better than the model's clones spread, so their offsets are given without
sigmas. Winchcombe's node and ω are off by 0.16° in opposite directions; their sum agrees to 0.001°. At
i = 0.46°, the lowest inclination of the falls, the analytic method places the node poorly.

**Light curve.** With the authors' fragmentation events, eroding fragments and flying grains, MeteorFall
reproduces MetSim's Novo Mesto light curve to 0.2–0.25 mag at all heights ([novo_mesto.md](novo_mesto.md#eroding-fragments)).
Fitted to the light curve alone, the releases of mass reproduce it to 0.28 mag rms and place the main flare
within 0.2 km of the authors'; on a test curve made with MetSim's eroding events the fit gives back the entry
mass to 5 % ([novo_mesto.md](novo_mesto.md#releases-fitted-to-the-light-curve)).

## What Is Validated

- **Dark flight.** MeteorFall agrees with the published dark flight of Novo Mesto (Vida et al. 2026) within 100–240 m for the same release and wind.
- **Orbit.** Within the published uncertainties for the five development falls, except the node at the level above.
  Of the four later falls, Motopi Pan and Murrili agree as well; Almahata Sitta (ω 0.22°) and Winchcombe (Ω and ω
  0.16°) are the furthest off so far, both at low inclination.
- **Strewn fields from published fragmentation or release points.** Košice (97 % of 76 finds) and Žďár (all 3)
  are covered; Saint-Pierre-le-Viger's mass sorting along the track matches the finds. Out of sample, Almahata
  Sitta's field has the centre and width of its 30 km strip of finds, and Murrili's stone lands within 250 m of
  the find in 30 % of the runs.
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
4. **How much of the meteoroid survives as stones, and of what size, out of sample.** The four falls added after
   the freeze put their fields roughly in the right place, but their stones at the finds are 2.4–19 times the
   found mass. Almahata Sitta's small fragments, shed at 44 km, brake on their own and land up-track instead of
   riding in the wake ([#64](https://github.com/ocayon/MeteorFall/issues/64)); no default exists for the share of
   stones in a single catastrophic flare (Motopi Pan, [#57](https://github.com/ocayon/MeteorFall/issues/57)); a
   body keeps one drag value for its whole flight (Winchcombe, [#55](https://github.com/ocayon/MeteorFall/issues/55));
   stones may break again in dark flight ([#61](https://github.com/ocayon/MeteorFall/issues/61)).
5. **Fragments thrown sideways.** About 30 small finds of Saint-Pierre-le-Viger lie 0.5–1 km north of the
   model's band; the paper explains them with ejection up to 5° at the flare. The model has none ([#3](https://github.com/ocayon/MeteorFall/issues/3)).
6. **Erosion is in the forward model, not yet in the fit.** Eroding fragments and flying grains reproduce
   MetSim's Novo Mesto light curve to 0.2–0.25 mag at all heights ([light curve](novo_mesto.md#eroding-fragments)).
   The release fit still releases dust at once with a short flare ([#1](https://github.com/ocayon/MeteorFall/issues/1)).
7. **The orbit's node at low inclination.** A numerical (N-body) orbit would remove the 0.003–0.16° offsets of the
   nine falls, largest at Winchcombe (i = 0.46°) ([#6](https://github.com/ocayon/MeteorFall/issues/6)).
8. **The end point of the trajectory is not varied** in the Monte Carlo (only the radiant and speed); for
   Košice its error is about ±1 km, for Motopi Pan about 2 km ([#5](https://github.com/ocayon/MeteorFall/issues/5)).
9. **Escape routes** (which part of the asteroid belt the meteoroid came from, with probabilities) need a
   near-Earth-object population model ([origin.md](origin.md), [#7](https://github.com/ocayon/MeteorFall/issues/7)).

Output for searching a fresh fall (a GFS default wind and a KML/GPX export) is [#8](https://github.com/ocayon/MeteorFall/issues/8).

## Next Steps

In order of value. The details are in the issues.

1. **Where, and at what size, the stones leave the luminous flight** (gaps 1 and 4). Fragments carried in the wake
   until a later breakup ([#64](https://github.com/ocayon/MeteorFall/issues/64)), a drag value that changes after
   an event ([#55](https://github.com/ocayon/MeteorFall/issues/55)), a default stone fraction for a catastrophic
   flare ([#57](https://github.com/ocayon/MeteorFall/issues/57)), and fragments that keep glowing in the light-curve
   fit ([#1](https://github.com/ocayon/MeteorFall/issues/1)). This is what the four falls after the freeze miss most.
2. **Re-run all nine falls once, after those fixes, and freeze again.** Fixes prompted by the four later falls make
   them development falls too. A new out-of-sample test then needs falls not yet used.
3. **New out-of-sample falls.** Ribbeck (2024 BX1) once individual find positions are published
   ([validation_data.md](validation_data.md#3-ribbeck-2024-bx1)); other candidates are in the same page.
4. **Smaller model items.** Unbroken bodies and their shape ([#56](https://github.com/ocayon/MeteorFall/issues/56)),
   the end point varied in the Monte Carlo ([#5](https://github.com/ocayon/MeteorFall/issues/5)), a numerical orbit
   for the node ([#6](https://github.com/ocayon/MeteorFall/issues/6)), Žďár's drag (#43), report fixes
   ([#63](https://github.com/ocayon/MeteorFall/issues/63)).
5. **Optional: a blind prediction.** Write down the strewn field of a screened fireball before any finds are
   reported, and compare once they are. It is a strong check, but it depends on a fall being found and published,
   so it is not a prerequisite for anything above.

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
- [x] Four falls added on the frozen model, out of sample: Almahata Sitta (2008 TC3), Motopi Pan (2018 LA), Winchcombe, Murrili ([above](#four-falls-after-the-freeze))
