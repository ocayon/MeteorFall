# Screening Fireballs for Possible Meteorite Falls

Issue #21: find new fireballs that may have dropped meteorites, and give each a first strewn field. The screen reads the CNEOS fireball database (NASA/JPL) and flags the fireballs that peaked low and slowly over land. It looks each one up in two independent sources: the GOES satellites' bolide detections (GLM), and, for the candidates, the US weather radars. For the candidates it also searches the two camera networks that publish their trajectories, GMN and UKMON (issue #31). For the candidates it writes a case with wide priors, ready for `scripts/analyse.py`, together with the GLM light curves and the radar scans of the dark flight. That case is a trigger, not a search area: on two known falls it puts the stones 4–6 km to the side of the finds ([below](#the-automatic-case-against-the-finds)). A search area needs a triangulated trajectory from cameras or videos.

```bash
python scripts/screen_fireballs.py --month 2026-11            # table -> results/screening/2026-11.md
python scripts/screen_fireballs.py --month 2026-11 --cases    # also data/cneos_<date>_<time>/ per candidate: case, GLM, radar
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

**Recommendation: screen with CNEOS, then take the trajectory from cameras when they have it.** CNEOS sees the events that are big enough to drop meteorites, anywhere, within days. GMN gives far better trajectories, but its public summaries hold the small, high-ending meteors, not the droppers. Once a CNEOS candidate is found, a camera trajectory (a GMN row via `import_wmpl.py --gmn-id`, or a network's WMPL report) replaces the CNEOS line in the case. The screen searches GMN and UKMON for each candidate itself ([below](#camera-trajectories-gmn-and-ukmon)); for the other networks, see [where to ask for a trajectory](#where-to-ask-for-a-trajectory). For UK-centred events, UKMON (`api.ukmeteors.co.uk`, CC BY 4.0) serves WMPL reports.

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
- **The mass is high by a factor 3 to 6** for these two. CNEOS derives the impact energy from the radiated energy through an empirical efficiency ([below](#the-cneos-mass)).

## The CNEOS Mass

The mass m = 2E/v² from CNEOS's impact energy, against the independent masses of the five candidates that are known falls:

| Fall | Impact energy | CNEOS mass | Independent mass | CNEOS / independent | How independent |
|---|---|---|---|---|---|
| Novo Mesto (2020) | 0.31 kt | 5.6 t | 0.93 ± 0.23 t, radionuclides (Vida et al., data record, Table 7) | 6.0 | fully: no flight model |
| Košice (2010) | 0.43 kt | 15.9 t | 3.5 t, fragmentation model of the fireball (Borovička et al. 2013) | 4.5 | partly: a luminous efficiency |
| 2018 LA / Motopi Pan (2018) | 0.91 kt | 26.7 t | 5.7 t, 1.56 m seen by telescopes before impact, 2.85 g/cm³ (Jenniskens et al. 2021) | 4.7 | fully: size before entry |
| Ozerki (2018) | 2.8 kt | 113 t | 94 ± 20 t, from the fireball (Kartashova et al. 2020) | 1.2 | partly: from its energy |
| Chelyabinsk (2013) | 441 kt | 10 650 t | 13 000 t, from the energy, factor 2 (Popova et al. 2013) | 0.8 | partly: from the energy |

**Below about 1 kt, CNEOS gives 4.5 to 6 times the independent mass**, and the two fully independent estimates are both in that group. Above, it agrees, but those references come from the energy too. That is where most candidates are: 75 of the 84 are below 1 kt (median 0.2 kt). Five falls are too few for a correction formula, so the cases vary the entry mass from 0.05 to 2 times the CNEOS mass (`screening.CNEOS_MASS_RANGE`), which covers all five (0.17 to 1.25) with a margin. The mass on the ground of a CNEOS case is correspondingly uncertain.

## Independent Observations

Each source is searched automatically by `meteorfall.crosscheck`.

| Source | What it gives | Coverage | In the screen | Automated |
|---|---|---|---|---|
| **GLM** on the GOES weather satellites (NASA bolide site, `neo-bolide.ndc.nasa.gov`) | Time, ground track and a light curve (energy received at the satellite, 2 ms steps), per satellite | The Americas and the Pacific, from July 2017; about 11 600 published bolides | GLM column for every located fireball; `--cases` downloads the light curves into `glm/` | Yes: one 30 MB download, matched within 60 s and 300 km |
| **NEXRAD** weather radar (NOAA Level II, open on AWS, `unidata-nexrad-level2`) | Volume scans every 4–10 min: falling meteorites show in the dark flight | The US, about 160 radars | Radars within 300 km of each candidate; `--cases` lists their scans from 10 min before to 30 min after the peak in `radar.json` | Finding the radars and scans: yes. Finding the meteorites in them: not yet, by a person |
| NASA All-Sky Fireball Network (Meteoroid Environment Office) | Camera trajectories, speeds, orbits | The US, from 2008 | Not used | No: only a 2013–2019 bulk file is downloadable; the daily results are web pages |

**GLM found all of the 11 candidates since mid-2017 that were in the satellites' view** (Viñales among them). The other 44 were outside it. **NEXRAD covers few candidates:** 2 of the 84 have a radar within 300 km (2017-09-05 and 2026-08-14, both in the US Northwest). Weather radar has seen 34 recovered falls and 33 probable ones in the US since the late 1990s (Fries 2024). The automated pipeline of the American Meteor Society (AMSNEXRAD, 2017) shows that the next step, scanning the volumes for meteorites, can be automated too. It needs a Level II reader (e.g. Py-ART) and care with weather, birds and insects.

**What each source tests:**
- **Whether anything fell:** the radar, independently of any mass or efficiency model.
- **The CNEOS position and direction:** the GLM ground track, and a second light curve for the flares.
- **The mass:** neither, directly. The GLM light curve gives one through a luminous efficiency, the same weak point as CNEOS's.

## Camera Trajectories: GMN and UKMON

Two camera networks publish their trajectories openly, and the screen searches both for each candidate. A trajectory matches if it begins within 60 s of the CNEOS peak and its begin or end point is within 200 km of the peak point.

- **Global Meteor Network:** the daily trajectory summaries of the day before, the day of and the day after the peak (0.2 MB a day in 2020, 4 MB in 2026; cached in `data/gmn/`; from 2018-12-09).
- **UK Meteor Network:** its API lists the multi-station events of a day (`api.ukmeteors.co.uk/matches?reqtyp=matches&reqval=YYYYMMDD`), and each event's folder holds the full WMPL report (`<date>_<time>_report.txt`). With `--cases`, the report is downloaded into the case's folder.

The GMN and UKMON columns of the table name the matches. With `--cases`, the notes give the command that imports one, which replaces the CNEOS line:

```bash
python scripts/import_wmpl.py data/gmn/traj_summary_20261114.txt cneos_<date>_<time> --gmn-id 20261114002748_QGcmG
python scripts/import_wmpl.py data/cneos_<date>_<time>/ukmon_20230213_025913_report.txt cneos_<date>_<time>
```

**Against known falls.** Five falls since GMN started, searched from their published time and place:

| Fall | GMN | UKMON | UKMON against the published trajectory |
|---|---|---|---|
| Novo Mesto, 2020-02-28 (daylight) | none | none | |
| Ådalen, 2020-11-07 | none | none | |
| Winchcombe, 2021-02-28 | none | `20210228_215416.116_UK`, 3 cameras | Slope 42.6° (41.9°), but initial speed 18.7 km/s (13.5–13.9 km/s, McMullan et al. 2024); ends at 25.0 km |
| Saint-Pierre-le-Viger, 2023-02-13 | none | `20230213_025913.678_UK`, 3 cameras | Begin point within 0.3 km, initial speed 14.06 ± 0.08 km/s (14.04 km/s, Egal et al. 2025); ends at 44.8 km (29.4 km): the UK cameras lost the low part over France |
| Ribbeck, 2024-01-21 | none | none | |

As a control, a GMN row of 2026-11-14 is found again from its own time and place.

![Saint-Pierre-le-Viger: UKMON's automatic trajectory against the published one](figures/ukmon_saint_pierre.png)

- **GMN's summaries hold none of these droppers.** "None" in the GMN column is the usual answer.
- **UKMON had two of the five,** both within reach of British cameras, and its reports import directly.
- **UKMON's solutions are automatic, so check them before use.** One matched the published speed, the other was 5 km/s too fast. Compare a match with the CNEOS line (direction, speed) and look at its number of cameras and its end height before it replaces the CNEOS line.

## Where to Ask for a Trajectory

For the other networks, the route is a request, or the network's own event pages. Checked on 2026-12-04:

| Network | Region | Trajectories | Stations |
|---|---|---|---|
| Global Meteor Network | Worldwide; densest in the UK, US, New Zealand, Korea, Canada, Australia, Europe | Open: daily summaries (searched by the screen); station data on request | Open: [JSON with pointing and field of view](https://globalmeteornetwork.org/data/kml_fov/GMN_station_coordinates_public.json), about 1900 cameras, CC BY 4.0 |
| UK Meteor Network | UK and Ireland | Open: API and WMPL reports (searched by the screen) | In the GMN list (UK cameras) |
| FRIPON / Vigie-Ciel (with PRISMA) | France and Italy; also Benelux, Germany, UK, Romania, Spain, Chile, Senegal, Canada | Events seen by 6 or more cameras: [data release DR1](https://fireball.fripon.org/list_pipeline.php); event pages; full data with an account. [Contact](https://www.fripon.org/contact-us/) | [Station page](https://fireball.fripon.org/list_station.php), about 300 all-sky cameras |
| PRISMA | Italy | Through FRIPON, or on request ([contact](https://prisma.inaf.it/contatti/)) | In the FRIPON list |
| European Fireball Network (Ondřejov) | Czechia, Slovakia, Austria, Germany | Pages for exceptional fireballs with rounded values; full values in papers or on request ([contact](https://meteor.asu.cas.cz/en/contact/)) | Not published |
| Norwegian Meteor Network | Norway, central Sweden | Open: [event pages](http://norskmeteornettverk.no/meteor/) with the trajectory, a KML and each camera's measured trail; [terms of use](http://norskmeteornettverk.no/bruk.html) | In each event's files |
| AllSky7 | Germany, Norway, Hungary, Austria, Sweden and others in Europe; New Zealand, US | Curated fireball archive, few with coordinates; the AMS viewer's data are not open. [Contact](https://allsky7.groups.io) | [Station list](https://allsky7.net/stations/stations.json), about 145 active, positions to 0.1° |
| SPMN | Spain, Balearic and Canary Islands | Yearly event lists without coordinates; on request | Not published |
| Finnish Fireball Network (Taivaanvahti, Ursa) | Finland | On request; the API is behind an anti-bot check | Not published |
| NASA All-Sky Fireball Network | Southeastern US, Ohio/Pennsylvania, New Mexico/Arizona | Open: [daily logs](https://fireballs.ndc.nasa.gov/) with an end point and orbit per event (last weeks only); [notable events](https://fireballs.ndc.nasa.gov/skyfalls/) | Not published (15 cameras) |
| Desert Fireball Network / Global Fireball Observatory | Australia; partners in the UK, US, Canada, Middle East, North Africa, Argentina | On request ([contact](https://gfo.rocks/contact.html)) | [Coverage areas](https://gfo.rocks/data/GFO.geojson) only |

Station lists show today's cameras, not those of past years. Ådalen (2020) shows how it usually goes: the Finnish and Norwegian networks recorded it, and the observations behind its trajectory were published with the paper years later (Moilanen et al. 2026, Zenodo doi:10.5281/zenodo.21526146).

## Cases for the Candidates

`--cases` writes `data/cneos_<date>_<time>/case.json` (`screening.case_config`):

- **Trajectory:** the straight line along the CNEOS velocity through the peak point, from 100 km. CNEOS gives no end of the luminous flight, so the case "ends" at the peak.
- **Assumed errors:** radiant 3° and speed 1 km/s, one sigma. These are wider than the two checks above, because other events may be worse.
- **Meteoroid:** generic stony (density 3400 kg/m³, sphere drag, the thesis cascade), its mass from the impact energy.
- **Monte Carlo:** wide priors as in [wide_priors.md](wide_priors.md). The entry mass varies from 0.05 to 2 times the CNEOS mass ([above](#the-cneos-mass)), and the strength from 0.1 to 10 times the default, both log-uniform.
- **Independent observations:** the GLM light curves (`glm/`) and the radar scans (`radar.json`), if there are any.
- **Wind:** ERA5 at the time of the peak, fetched by `analyse.py`, together with the terrain.

If cameras caught the same fireball, import their trajectory into the same folder ([cases.md](cases.md)): it replaces the CNEOS one.

## The Automatic Case Against the Finds

Issue #27. Košice and Novo Mesto are the two known falls with a CNEOS record with a velocity and a find list in this repository (Hamburg and Saint-Pierre-le-Viger are not in CNEOS; the Žďár nad Sázavou record has no velocity). `scripts/studies/cneos_check.py` runs the automatic case of each (200 runs) and compares it with the finds and with our model on the published trajectory (`results/<fall>`, 1000 runs). The finds are used only for the comparison. The automatic cases use the same ERA5 hour and terrain as the published ones.

![Košice and Novo Mesto: the stones of the automatic CNEOS case and of the published trajectory against the finds, and the stones per run above each mass](figures/cneos_check.png)

| Fall | Model | Finds with a stone within 250 m | Runs per find | Same mass: along [km] | Same mass: across [km] | Mass on the ground per run [kg] (16–84 %) | Largest stone [kg] |
|---|---|---|---|---|---|---|---|
| Košice 2010 | our model, published trajectory | 97 % | 39 % | −0.2 | −0.4 | 10 (9–11) | 6.4 |
| Košice 2010 | automatic CNEOS case | 0 % | 0 % | +1.4 | −4.3 | 537 (193–1580) | 11.3 |
| Košice 2010 | finds (76) | | | | | 4.3 | 2.17 |
| Novo Mesto 2020 | our model, published trajectory | 100 % | 19 % | +2.1 | +0.2 | 42 (31–57) | 8.3 |
| Novo Mesto 2020 | automatic CNEOS case | 0 % | 0 % | −4.1 | +5.0 | 114 (39–330) | 2.0 |
| Novo Mesto 2020 | finds (3) | | | | | 0.7 | 0.47 |

"Same mass": where the model puts stones of each found mass, minus where it was found, along and across the published track (median over the finds).

- **No automatic run puts a stone within 250 m of any find**, at either fall. Stones of the found masses land 4–6 km away, mostly to the side (4.3 and 5.0 km across the track). The published trajectory gets within 0.5 km at Košice and 2 km at Novo Mesto.
- **The shape of the field is right, its place is not.** The automatic field is elongated along the track like the published one, but shifted. The shift is the CNEOS peak point, which is about 5 km off ([above](#cneos-against-the-camera-trajectories)). The assumed 3° radiant error spreads the field along the track, not across it, so the runs do not cover the offset.
- **The mass on the ground is too high and very uncertain:** 50 times our published-trajectory model at Košice, 3 times at Novo Mesto, with a factor 3 either way between runs. The entry mass of 0.05–2 times the CNEOS mass still spans 0.8–32 t at Košice (3.5 t in the fall paper), and the generic strength lets more of it survive than the published meteoroid.

**So the automatic case says that a fall probably happened and in which region, not where to search.** A search area, about a kilometre wide, needs the end of the luminous flight and its direction from a triangulated trajectory: a camera network, or casual videos calibrated on the stars or landmarks (as for Novo Mesto). In the US, weather radar shows where stones fell, independently of any trajectory. Only UKMON's reports come as an automatic feed, for falls within reach of British cameras, and they need checking ([above](#camera-trajectories-gmn-and-ukmon)). So the realistic chain is: the screen flags a likely fall within days or weeks, a person gathers the videos or a network solution, and `scripts/analyse.py` turns that trajectory into the search area.

## Limits

- **No errors:** CNEOS gives none. The case's errors are assumed from two events, its mass range from five. On both known falls the assumed errors do not cover the 4–6 km offset of the field.
- **Height datum:** not stated by CNEOS. The heights are used as above the ellipsoid; the geoid is within about 100 m of it, small next to the 5 km offset.
- **Only the peak:** there is no end height and no light curve. So the PE criterion and a photometric mass (issue #21) cannot be computed, and the fragmentation comes from the wide priors, not from the event.
- **Over land:** the land check is coarse (about 5 km pixels, a 0.5° box). It does not say whether anyone could search there.
- **Latency:** CNEOS adds events days to weeks after they happen, so a monthly run can miss the last days of a month. Running again later fills them in.
