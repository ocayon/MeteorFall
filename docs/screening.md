# Screening Fireballs for Possible Meteorite Falls

Issue #21: find new fireballs that may have dropped meteorites, and give each a first strewn field. The screen reads the CNEOS fireball database (NASA/JPL) and flags the fireballs that peaked low and slowly over land. For those candidates it writes a case with wide priors, ready for `scripts/analyse.py`.

```bash
python scripts/screen_fireballs.py --month 2026-11            # table -> results/screening/2026-11.md
python scripts/screen_fireballs.py --month 2026-11 --cases    # also data/cneos_<date>_<time>/case.json per candidate
python scripts/analyse.py cneos_20200228_093034               # strewn field, orbit, source region of one candidate
```

![CNEOS fireballs 2010-2026, peak height against entry speed](figures/fireball_screen.png)

## Which Database

| | CNEOS (NASA/JPL) | Global Meteor Network | Fall papers / WMPL reports |
|---|---|---|---|
| What | US government sensors, worldwide | Video cameras, mostly Europe and the Americas | Camera networks, per fall |
| Events | About 35 a year, decimetre to metre-sized bodies | Thousands a day, mostly gram-sized | Only falls that were studied |
| Trajectory | Peak point, peak height and pre-entry velocity; about half the records give a velocity. No errors, no end point. | Begin and end points, radiant and speed, with errors | Full trajectory, errors, often release points and light curve |
| Latency | Days to weeks | Updated every 6 h | Months to years |
| Access | Open API (`ssd-api.jpl.nasa.gov/fireball.api`) | Open summaries, CC BY 4.0 | Paper, data records |
| Meteorite droppers | Six known falls among the 84 candidates since 2010 (figure) | None found in the summaries checked ([cases.md](cases.md)): the bright events end above 58 km | Yes, by selection |

**Recommendation: screen with CNEOS, then take the trajectory from cameras when they have it.** CNEOS sees the events that are big enough to drop meteorites, anywhere, within days. GMN gives far better trajectories, but its public summaries hold the small, high-ending meteors, not the droppers. Once a CNEOS candidate is found, a camera trajectory (a GMN row via `import_wmpl.py --gmn-id`, or a network's WMPL report) replaces the CNEOS line in the case. For UK-centred events, UKMON (`api.ukmeteors.co.uk`, CC BY 4.0) serves WMPL trajectories automatically.

## The Screen

`meteorfall.screening.screen` flags each record:

- **located:** the time, location and height of peak brightness are given;
- **velocity:** the pre-entry velocity is given;
- **low:** the peak is at or below 40 km (Košice 37.0 km, Novo Mesto 34.5 km in CNEOS);
- **slow:** the speed is at or below 25 km/s;
- **over land:** some land within 0.5° of the peak point (AWS terrain tiles at zoom 5, which include bathymetry). Antarctica counts as land.

**A candidate has all five flags.** From 2010 to 2026 the archive holds 594 fireballs. 308 are located and have a velocity, and 84 of those are candidates, about 5 a year (`results/screening/2010-01-01_2026-12-31.md`). Six of them are known meteorite falls: Košice (2010), Chelyabinsk (2013), Motopi Pan (2018 LA, 2018), Ozerki (2018), Viñales (2019) and Novo Mesto (2020). Hamburg (2018), Saint-Pierre-le-Viger (2023 CX1) and Ribbeck (2024 BX1) are not in CNEOS.

For each record the table also gives the radiant, a mass from the impact energy, and the orbit with its NEO group and Tisserand parameter. Two records have speeds below the escape speed (10.9 and 11.1 km/s), within CNEOS's errors, so they have no heliocentric orbit and are marked as such.

## CNEOS Against the Camera Trajectories

Košice and Novo Mesto are in both CNEOS and this repository:

| | Košice (2010) | Novo Mesto (2020) |
|---|---|---|
| Radiant, CNEOS against camera | 3.8° apart | 0.8° apart |
| Speed, CNEOS / camera | 15.07 / 15.00 km/s | 21.53 / 22.12 km/s |
| CNEOS peak point against the camera trajectory at that height | 5.0 km | 4.5 km |
| Orbit a, e, i: CNEOS / published | 2.72 AU, 0.65, 3.3° / 2.71 ± 0.24 AU, 0.647, 2.0 ± 0.8° | 1.45 AU, 0.59, 8.1° / 1.455 AU, 0.609, 8.78° |
| Mass from the impact energy | 15.9 t (fall paper: about 3.5 t) | 5.6 t (MetSim 2.1 t, radionuclides 0.93 t) |

- **The direction and the speed are good** to a few degrees and 0.6 km/s, enough for the orbit and its source region.
- **The peak point is off by about 5 km.** CNEOS gives it to 0.1°, about 10 km.
- **The mass is high by a factor 3 to 6.** CNEOS derives the impact energy from the radiated energy through an empirical efficiency, so this mass is an order of magnitude only.

## Cases for the Candidates

`--cases` writes `data/cneos_<date>_<time>/case.json` (`screening.case_config`):

- **Trajectory:** the straight line along the CNEOS velocity through the peak point, from 100 km. CNEOS gives no end of the luminous flight, so the case "ends" at the peak.
- **Assumed errors:** radiant 3° and speed 1 km/s, one sigma. These are wider than the two checks above, because other events may be worse.
- **Meteoroid:** generic stony (density 3400 kg/m³, sphere drag, the thesis cascade), its mass from the impact energy.
- **Monte Carlo:** wide priors as in [wide_priors.md](wide_priors.md). The entry mass varies within a factor 10 and the strength from 0.1 to 10 times the default, both log-uniform. The factor 10 covers the factor 3 to 6 above.
- **Wind:** ERA5 at the time of the peak, fetched by `analyse.py`, together with the terrain.

**Check on Novo Mesto.** From its CNEOS record alone, a 4-run `analyse.py --quick` put model stones of each find's mass 4–6 km from that find. The camera-based case gives about 1 km ([novo_mesto.md](novo_mesto.md)). The finds are used only for this check, not in the case. So a CNEOS case gives a first search area some kilometres wide, and a camera trajectory narrows it.

## Limits

- **No errors:** CNEOS gives none. The case's errors are assumed from two events.
- **Height datum:** not stated by CNEOS. The heights are used as above the ellipsoid; the geoid is within about 100 m of it, small next to the 5 km offset.
- **Only the peak:** there is no end height and no light curve. So the PE criterion and a photometric mass (issue #21) cannot be computed, and the fragmentation comes from the wide priors, not from the event.
- **Over land:** the land check is coarse (about 5 km pixels, a 0.5° box). It does not say whether anyone could search there.
- **Latency:** CNEOS adds events days to weeks after they happen, so a monthly run can miss the last days of a month. Running again later fills them in.
