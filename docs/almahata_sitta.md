# Almahata Sitta (2008 TC3): an Out-of-Sample Fall

Almahata Sitta is the first fall added after the model freeze (tag `freeze-2026-12`). Nothing in `src/` was
changed, and no input was chosen by looking at where the meteorites lie. The finds were compared only at the end.
Case: [`data/almahata_sitta_2008/`](../data/almahata_sitta_2008/README.md); full results:
[`results/almahata_sitta_2008/report.md`](../results/almahata_sitta_2008/report.md).

## Inputs

| Input | Value | Source |
|---|---|---|
| Trajectory | Drag-free approach path of the asteroid (JPL solution 18): 100 km at 21.0871° N, 30.5380° E, 02:45:30.32 UTC; 12.380 km/s; radiant azimuth 281.10°, elevation 20.83° | Farnocchia et al. (2017), Tables 2–3 |
| Trajectory errors | Formal: 0.0034° in elevation, 0.0017° in azimuth, 0.06 m/s | Same |
| Meteoroid | 83 t (± 25 t drawn), 2300 kg/m³, sphere's K, ablation coefficient of the ureilite class | Jenniskens et al. (2009); `data/materials.json` |
| Fragmentation | Events at 44 km (start of the break-up, 46–42 km), 37.5 km (Meteosat flash), 33 km (end, terminal); heights drawn ± 1 km | Jenniskens et al. (2009); Popova et al. (2011); Jenniskens et al. (2022, abstract) |
| Stones | 40 at 44 km and 40 at 33 km, power law s = 1, together about the published fallen mass of 39 ± 6 kg | Assumption (below); fallen mass from Shaddad et al. (2010) |
| Wind | ERA5 at the fall time, with the default wind error | |
| Finds | 623 of the 704 finds in Tables 2–3 (567 of 1 g or more compared) | Shaddad et al. (2010) |
| Reference orbit | JPL Horizons elements at 2008-09-07 TDB, a month before impact | JPL#18 |

**What was approximated.**

- **No fireball was filmed.** The trajectory is the asteroid's path without the atmosphere. MeteorFall puts the start
  on the radiant line through the end point and then integrates with gravity. The 30 km point of the published
  path, used as the end, counted the curvature of the path twice and moved the flight 2.9 km up-range. The end is
  therefore computed: the point at 30 km on the straight line from the published 100 km point along the published
  radiant. In calm air the model then passes within 40 m of the published path at the three event heights.
- **The mass that became stones at each event is not published.** Following the abstract of Jenniskens et al.
  (2022), stones are shed at the first event (fragments carried in the wake) and at the 33 km collapse (larger
  stones, wider spread), each about half of the fallen mass that Shaddad et al. (2010) estimated from the finds per
  km of track. This total comes from the finds, as a single number. The dust fractions of the first two events
  are assumed too. The case was built from the abstract of Jenniskens et al. (2022); the full paper, read
  afterwards, gives no stone fraction or pressure per event, so the inputs stay as they are (see below).
  Its own reading puts the small stones at the 37 and 42 km flares rather than at 44 km, but that reading is
  inferred from the finds (its Fig. 11), so it is not used as an input.
- **Density.** 2300 kg/m³ (the value behind the 83 t) instead of the class default (3210 kg/m³, other ureilites).

## Strewn Field

![Strewn field: model stones of 1000 runs against the finds](../results/almahata_sitta_2008/figures/strewn_field.png)

| 1000 runs | Model | Finds |
|---|---|---|
| Finds with a model stone within 250 m in some run | 92 % (522 of 567) | |
| Share of runs with a stone within 250 m of a find (mean over finds) | 0.19 | |
| Median along track, stones of 1–379 g | +2.83 km | +2.99 km |
| Mean across track | −0.36 km | −0.55 km |
| Spread across track | 0.53 km | 0.58 km |
| Along-track shift per decade of mass | 10.0 km | 6.7 km |
| Model mass at the finds (median) | 19 × found | |
| Stones of the found masses, model minus finds | −9.6 km along, −0.17 km across | |
| Mass on the ground per run | 28 kg | 9.2 kg found; 39 ± 6 kg estimated fallen |
| Largest stone | 5.4 kg (median over runs) | 379 g |

- **The model puts the field in the right place.** The model stones cover the 30 km long strip of finds, with the
  same centre (2.8 against 3.0 km along the track) and the same width (0.53 against 0.58 km). Nine finds in ten
  have a model stone within 250 m in some run; on average a find has one in 19 % of the runs.
- **The stones are too heavy for where they land.** At the place of a find the model's stones are 19 times its
  mass (median). Seen the other way, the model drops stones of each found mass 9.6 km up-track of where such
  masses were found: its 1–10 g stones fall 5–28 km before the end point, where few finds were made, and the 1–30 g
  finds in the middle of the field get model stones of tens to hundreds of grams. The largest model stones (1–10 kg) land 20–37 km
  along the track, beyond the heaviest finds; Shaddad et al. (2010) searched east of the railway for larger masses
  and found none.
- **Possible causes (not tested here).** The stones may have come off lower or faster than the 44 and 33 km events
  of the case, or with a different mass split; nearly all finds show a broken face without matching pieces nearby
  (Jenniskens et al. 2009), so stones may have broken again after the luminous flight, which the model does not do
  ([#61](https://github.com/ocayon/MeteorFall/issues/61)).
- **Jenniskens et al. (2022) find the same error and name a process the model lacks.** Their break-up model,
  run without the finds, gives free-flying fragments "much heavier … than found" (p. 1654, Fig. 8). They explain
  the mass sorting with small fragments shed into the asteroid's wake: "In the vacuum wake of the asteroid, the
  small fragments are less decelerated … fall to the ground only when the asteroid shatters" (p. 1651). In
  MeteorFall the stones shed at 44 km brake on their own at once and land up-track, which is the error seen here
  ([#64](https://github.com/ocayon/MeteorFall/issues/64)). Their 10–50 m/s ejection at the final collapse widens
  the field across the track, not along it (p. 1655; [#3](https://github.com/ocayon/MeteorFall/issues/3)). The
  paper gives no find-independent stone fraction or pressure per event, and its heights (Table 4: 44, 35.5–37 and
  33 km) confirm the case's.
- **Across the track the model agrees.** Shaddad et al. (2010) put the field 1.8 km south of the path of the
  earlier solution JPL 15. On solution 18 the finds lie 0.55 km right of the track and the model stones 0.36 km;
  the found masses are 0.17 km off.
- **Luminous end.** The model's fragments glow to 27.4 km; the infrared light was seen to at least 32.7 km. (The
  report lists 30.0 km as "observed": that is the computed end of the chord, not an observation.)

![Atmospheric flight of the representative run](../results/almahata_sitta_2008/figures/atmospheric_trajectory.png)

## Orbit

| | Model (Ceplecha 1987) | JPL#18 at 2008-09-07 | Model − JPL |
|---|---|---|---|
| a [AU] | 1.2636 | 1.26530 | −0.0017 |
| e | 0.28077 | 0.28129 | −0.0005 |
| i [°] | 2.3016 | 2.2967 | +0.005 |
| Ω [°] | 194.084 | 194.188 | −0.104 |
| ω [°] | 234.098 | 233.876 | +0.222 |
| q [AU] | 0.90881 | 0.90938 | −0.0006 |
| Geocentric radiant | 348.12°, +7.63° | 348.1°, +7.6° (Shaddad et al. 2010) | |
| v_g [km/s] | 6.354 | 6.45 (Shaddad et al. 2010) | −0.10 |

- The geocentric radiant matches. The speed is 0.10 km/s below the value Shaddad et al. quote, which moves a by
  0.002 AU at this low v_g.
- The node is 0.10° off and ω 0.22°. The node error is the known weakness of the analytic reduction for slow,
  low-inclination bodies (Saint-Pierre-le-Viger: 0.086°); ω is further off than for any of the five falls.
- The telescopic orbit is known far better than the model's clones spread (Ω ± 0.000002°), so the offsets in
  sigmas mean nothing here; they are given in degrees and AU. Between 2008-08-08 and 2008-09-07 the JPL elements
  themselves still drift by 0.008° in Ω and 0.016° in ω.

## Comparison with Moscati et al. (2026)

Moscati et al. (arXiv:2609.01722) start from an impact state at 100 km from the final orbit (21.0884° N, 30.5347° E,
within 0.4 km of JPL#18) and also compare with the finds of Shaddad et al. (2010). They report that 94.7 % of the finds lie inside their 95 % probability region and all
inside the 99 % region, and that their best single run (3.6 m, 2000 kg/m³, 0.5 MPa, 90 % dust) has a median offset
of 138 m from the finds.

- The numbers are not the same measure. MeteorFall counts a find as covered when a model stone of any mass lands
  within 250 m of it in some run (92 %), and gives the share of runs that do so (0.19 on average). It does not
  pick a best run.
- Both models place the field and its extent correctly. Neither paper reports how well the masses are sorted
  along the track; here that is the main error (the model's stones are 19 times too heavy at the finds).

## References

- Farnocchia, D., et al. (2017). The impact trajectory of asteroid 2008 TC3. *Icarus* 294, 218–226.
- Jenniskens, P., et al. (2009). The impact and recovery of asteroid 2008 TC3. *Nature* 458, 485–488.
- Jenniskens, P., et al. (2022). Bolide fragmentation: What parts of asteroid 2008 TC3 survived to the ground?
  *MAPS* 57, 1641–1664, doi:10.1111/maps.13892 (CC BY 4.0).
- Moscati, A., et al. (2026). From orbit to ground: pre-impact meteorite strewn field predictions for imminent
  impactors and meteorite recovery. arXiv:2609.01722.
- Popova, O., et al. (2011). Very low strengths of interplanetary meteoroids and small asteroids. *MAPS* 46, 1525–1550.
- Shaddad, M. H., et al. (2010). The recovery of asteroid 2008 TC3. *MAPS* 45, 1557–1589.
