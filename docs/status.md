# Status: What Is Validated, and How Well

One page on where MeteorFall stands. The numbers come from `results/<fall>/` (1000 Monte Carlo runs and
10 000 orbit clones per fall, ERA5 winds, terrain; commit `3e7e3ca`; Novo Mesto, Hamburg and Saint-Pierre-le-Viger
re-run after their heights were moved from the geoid to the ellipsoid, issue #18). How each fall is set up is in its
`data/<fall>/README.md`.

## The Five Falls

| Fall | Strewn field from | Finds compared | Finds with a model stone within 250 m | Model mass at the finds (median) | Median along track, model / finds |
|---|---|---|---|---|---|
| Hamburg 2018 (H4) | Full flight, flares at the observed heights | 22 | 86 % | 4.7 × found | −3.92 / −0.53 km |
| Košice 2010 (H5) | Full flight, 8 published fragmentation events | 76 | 97 % | 5.0 × found | +6.08 / +6.23 km |
| Žďár nad Sázavou 2014 (L3.9) | Full flight, 4 published fragmentation events | 3 | 100 % | 0.8 × found | −9.89 / +1.39 km |
| Novo Mesto 2020 (L5) | 4 published release points | 3 | 100 % | 0.3 × found | −5.67 / −5.43 km |
| Saint-Pierre-le-Viger 2023 (L5-6) | 2 published release points | 93 | 67 % | 1.6 × found | +8.49 / +6.30 km |

"Within 250 m" counts a find as covered if any run puts a model stone of any mass there. The model mass at a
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

**Light curve.** With the authors' fragmentation events, Novo Mesto's light curve is reproduced to 0.5 mag
below 50 km, and the main flare to 0.2 mag ([novo_mesto.md](novo_mesto.md#light-curve)). Fitted to the light
curve alone, the releases of mass reproduce it to 0.30 mag rms and place the main flare within 0.05 km of the
authors' ([novo_mesto.md](novo_mesto.md#releases-fitted-to-the-light-curve)).

## What Is Validated

- **Dark flight.** MeteorFall agrees with WMPL within 110–270 m for the same release and wind (Novo Mesto).
- **Orbit.** Within the published uncertainties for all five falls, except the node at the level above.
- **Strewn fields from published fragmentation or release points.** Košice (97 % of 76 finds) and Žďár (all 3)
  are covered; Saint-Pierre-le-Viger's mass sorting along the track matches the finds.
- **Light curve** from mass loss, with the luminous efficiency of Borovička et al. (2020).
- **Inputs.** Published radiants, WMPL reports, ERA5 winds, terrain and material defaults by meteorite class
  ([materials.md](materials.md)).

## Known Gaps, Most Important First

1. **Where the fragments leave the luminous flight.** It decides where the stones land more than shape,
   material or ablation (Novo Mesto). Hamburg's stones land 3.4 km up-track of the finds, as in Brown et
   al.'s own model; the cause is still open. The releases of mass can now be fitted to an observed light curve
   (Novo Mesto); fragments that keep glowing after they separate, which carry the stones, are not fitted yet,
   and no second fall with an open light curve and finds has been tried ([#1](https://github.com/ocayon/MeteorFall/issues/1)).
   Related: per-event fragment mass ranges and fragments that break again ([#9](https://github.com/ocayon/MeteorFall/issues/9)).
2. **The model mass at the finds mixes mass with position.** The model's stones are not too heavy: the
   median masses match (Hamburg 10 g model against 17 g found, Košice 8 g against 9 g). The field is sorted by
   mass, so a shifted field puts heavier stones where the finds are. Hamburg: the model puts stones of the
   found masses about 2 km up-track of where they were found. Košice: along the track the masses match, but
   the small stones drift 0.3–0.8 km too far sideways (the lighter, the further), which points to the ERA5
   crosswind; with the Poprad radiosonde the paper used, the ratio is 2.1 instead of 5. The report now shows
   masses and positions separately (section 4). Sampling the wind uncertainty: [#4](https://github.com/ocayon/MeteorFall/issues/4).
3. **Fragments thrown sideways.** About 30 small finds of Saint-Pierre-le-Viger lie 0.5–1 km north of the
   model's band; the paper explains them with ejection up to 5° at the flare. The model has none ([#3](https://github.com/ocayon/MeteorFall/issues/3)).
4. **Erosion high in the atmosphere.** Dust is released at once; early eroding events glow over seconds
   (Novo Mesto light curve above 40 km) ([#2](https://github.com/ocayon/MeteorFall/issues/2)).
5. **The orbit's node at low inclination.** A numerical (N-body) orbit would remove the 0.01–0.09° offsets ([#6](https://github.com/ocayon/MeteorFall/issues/6)).
6. **The end point of the trajectory is not varied** in the Monte Carlo (only the radiant and speed); for
   Košice its error is about ±1 km ([#5](https://github.com/ocayon/MeteorFall/issues/5)).
7. **Escape routes** (which part of the asteroid belt the meteoroid came from, with probabilities) need a
   near-Earth-object population model ([origin.md](origin.md), [#7](https://github.com/ocayon/MeteorFall/issues/7)).

Output for searching a fresh fall (a GFS default wind and a KML/GPX export) is [#8](https://github.com/ocayon/MeteorFall/issues/8).
