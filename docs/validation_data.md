# Validation Data: Instrumentally Observed Meteorite Falls

## Overview

MeteorFall is validated on one fall so far, Hamburg 2018 (Brown et al. 2019). This page lists other falls whose published data can check the two outputs of the model:

1. **Strewn field**: atmospheric flight, fragmentation and dark flight against the positions and masses of recovered meteorites.
2. **Orbit**: the Ceplecha (1987) reduction against an orbit that does not come from the fireball, ideally from telescopic astrometry of the asteroid before impact.

An event is useful in proportion to how much of the following it has:

| Item | Best case |
|---|---|
| Trajectory | Begin and end points, $v_\infty$, radiant, epoch; length vs time (deceleration); light curve with flare heights and dynamic pressures |
| Finds | Individual coordinates and masses (a map with masses is second best) |
| Orbit truth | Telescopic orbit of the pre-impact asteroid |
| Winds | The radiosonde or model profile used in the published dark flight |
| Access | Data files under an open licence, not only tables printed in a paywalled paper |

The survey was done on 2026-12-03. Values quoted here were read from the sources listed; where a fact could not be checked, the text says so.

**Main findings**

- **Several falls now come with open data packages** (Zenodo, CC BY 4.0) that hold the reduced astrometry, trajectory, light curve, wind profile and dark-flight runs: Saint-Pierre-le-Viger / 2023 CX1, Novo Mesto, Winchcombe, Madura Cave, Arpu Kuilpu, Al-Khadhaf and Zadzim. Saint-Pierre-le-Viger is the most complete case found: a telescopic orbit, a two-segment trajectory, flare pressures, WRF and radiosonde winds, and 100 finds with coordinates and masses.
- **Four pre-impact asteroids produced recovered meteorites**: 2008 TC3 (Almahata Sitta), 2018 LA (Motopi Pan), 2023 CX1 (Saint-Pierre-le-Viger) and 2024 BX1 (Ribbeck). The other telescopic impactors fell into the sea or into remote taiga, or no meteorite has been reported.
- **The telescopic orbit must be taken at a pre-encounter epoch.** JPL SBDB serves osculating elements at an epoch hours to a day before impact, which Earth's gravity has already changed. For 2008 TC3, $a$ is 1.308 AU at the SBDB epoch and 1.265 AU a month earlier.
- **A published Ceplecha-vs-asteroid comparison already exists.** For 2024 BX1 the bolide orbit matches the asteroid to 0.0001 AU in $a$, but differs by 0.05° in Ω, the same weakness of the analytic method noted in [source_region.md](source_region.md).
- **Conventions differ between groups.** The Ondřejov papers (Spurný, Borovička) quote azimuths that equal the direction of flight from north (the radiant azimuth counted from south), while WMPL-based papers quote the radiant azimuth from north. ESA's impactor table gives the heading. The values differ by 180°.
- **Compilations contain errors.** The WMPL copy of the meteoriteorbits.info list gives Winchcombe at 22:54:15 UT (the paper: 21:54:15.88 UT) and Saint-Pierre-le-Viger with $a$ = 1.6854 AU (JPL: 1.629 AU before encounter). Always go back to the primary paper.

## Ranked Events

Ranked by usefulness for cross-checking MeteorFall. "Open" means machine-readable files under an open licence; "paper" means tables printed in an article only. Hamburg (the current case) is not ranked.

| # | Event | Trajectory and dynamics | Finds | Orbit truth | Winds | Access | Why useful |
|---|---|---|---|---|---|---|---|
| 1 | **Saint-Pierre-le-Viger** (2023 CX1), 2023-02-13, France, L5–6 | Two-segment trajectory, flare at 29.4/27.1 km near 4 MPa, photometry, dynamics of 9 video fragments | 100 with coordinates and masses (SI Tables 9–10) | Telescopic (JPL), also combined solution | ALADIN, Herstmonceux radiosonde, WRF profiles | Open: Zenodo, CC BY 4.0 | All four items; tests both model outputs at once |
| 2 | **Novo Mesto**, 2020-02-28, Slovenia, L5 | WMPL solution from 9 videos with astrometry, light curves, MetSim fragmentation (0.03–9 MPa) | 3 with coordinates (Tables 2, S14) | No (CNEOS record exists) | WRF profile at end point | Open: Zenodo, CC BY 4.0 | Trajectory (WMPL), fragmentation (MetSim) and published dark-flight endpoints to compare step by step; the dark-flight code itself is not public |
| 3 | **Ribbeck** (2024 BX1), 2024-01-21, Germany, aubrite | EN trajectory, fragmentation table (0.03–2.2 MPa), 14 tracked fragments | ~200 finds, ~1.8 kg; individual coordinates not published in the trajectory paper | Telescopic, compared in the paper | ALADIN (CHMI) | Paper (CC BY); raw data on request | Published Ceplecha-vs-asteroid orbit check; fragmentation cascade benchmark |
| 4 | **Žďár nad Sázavou**, 2014-12-09, Czech Rep., L3.9 | EN photographic + radiometric; length vs time and photometry in supplement; fragmentation at 0.016 and 1.4–2.5 MPa | 3 with coordinates and masses (Table 4) | No | Composite: aircraft winds, ALADIN, Prague radiosonde | Paper + supplement (Wiley); arXiv preprint free | Long, shallow (25.7°) trajectory with high-quality deceleration |
| 5 | **Winchcombe**, 2021-02-28, UK, CM2 | Trajectory from 5 networks; fragmentation table (0.025–0.59 MPa) | 602 g known; map only (coordinates not checked) | No | WRF v4.0 | Open: Zenodo, CC BY 4.0 (astrometry, trajectory, WRF) | Weak carbonaceous body; open astrometry in GFE format |
| 6 | **Almahata Sitta** (2008 TC3), 2008-10-07, Sudan, ureilite + others | Astrometric impact path, Meteosat light at 45 and 37.5 km; no ground camera deceleration | >600 with fall coordinates, 10.7 kg | Telescopic (575 observations) | Discussed in the recovery paper (source not checked) | Paper (paywalled) | Largest find set with an independent orbit; 30 km long strewn field |
| 7 | **Košice**, 2010-02-28, Slovakia, H5 | 3 casual videos + EN radiometers; fragmentation model fitted to light curve and deceleration | 218 fragments, 11.3 kg; catalogue of 78 with location and mass | No (CNEOS record exists) | Not checked | Papers (recovery paper free to read) | Many finds over 5 × 3 km for mass sorting |
| 8 | **Motopi Pan** (2018 LA), 2018-06-02, Botswana, howardite | Video trajectory; main flare location | 23 in paper Table 7 (masses, locations); later counts higher | Telescopic | Not checked | Paper (paywalled); arXiv preprint | Second land impact of a pre-observed asteroid |
| 9 | **Zadzim**, 2026-04-17, Poland, iron | EN length vs time and photometry; no fragmentation despite 5.2 MPa | 1 (2.9 kg); location not checked | No | Not checked | Open: Zenodo, CC BY 4.0 | Clean single-body test of drag, ablation and integrator |
| 10 | **Golden**, 2021-10-04, Canada, L/LL5 | Many cameras; flare at 31 km under 3.3 MPa | 2 (1.3 and 0.9 kg); coordinates not checked | No | Not checked | Paper CC BY | Same group and method as Hamburg |
| 11 | **Madura Cave**, **Arpu Kuilpu**, **Al-Khadhaf** (DFN/GFO), 2019–2022, Australia and Oman | DFN pipeline trajectories | 1–2 per event | No | DFN atmospheric data in each package | Open: Zenodo, CC BY 4.0 (papers CC BY-NC or CC BY) | Single-mass dark-flight tests with the network's own wind data |
| 12 | **Murrili**, 2015-11-27, Australia, H5 | 10 DFN stations, 85–18 km | 1 (1.68 kg), within 50 m of the predicted fall line | No | Strong winds; see Towner et al. 2022 | Paper (arXiv free); dark-flight study CC BY | Published dark-flight sensitivity study (shape, mass, density) |
| 13 | **Ejby**, 2016-02-06, Denmark, H5/6 | EN trajectory (Spurný et al. 2017) | 11 fragments, 8.98 kg; map with masses | No | Danish Meteorological Institute data (not open) | Papers (arXiv preprint free) | Large fragment needs aerodynamic lift in dark flight |
| 14 | **Grimsby**, 2009-09-26, Canada, H4–6 | Video, radar, infrasound; flares at 39, 33, 30 km; 0.1 and 1.5 MPa | 13 fragments, 215 g; coordinates not checked | No | Not checked | Paper (free copy) | Western group; radar evidence of early fragmentation |
| 15 | **Neuschwanstein**, 2002-04-06, southern Germany, EL6 | EN photographic | 3 fragments; locations not checked | No (orbit twin of Příbram) | Not checked | Papers (search paper free to read) | Classic EN case; mountain terrain |

## Event Notes

### 1. Saint-Pierre-le-Viger (2023 CX1)

- **Fall**: 2023-02-13, first detection 02:59:13.22 UT, Normandy, France. L5–6 chondrite (Bischoff et al. 2023, CC BY).
- **Paper**: Egal et al. (2025), *Nature Astronomy* 9, 1624–1637, doi:10.1038/s41550-025-02659-8. Preprint arXiv:2509.12362.
- **Trajectory** (Table 3, WGS84): begin 101.755 km at 49.92182° N, 0.16713° W; the main flare splits it into two segments; end 18.912 km at 49.78903° N, 0.80614° E. $v_\infty$ = 14.04 ± 0.03 km/s, slope 49.1°, radiant azimuth 281.4° (from north). Apparent radiant α = 128.286°, δ = 41.505°; geocentric α = 117.25°, δ = 34.81°, $v_g$ = 8.91 km/s. The fireball and telescope trajectories agree to about 18 m at the reference height (Sect. 2.1.1).
- **Light curve and fragmentation** (Sect. 2.2): plateau near −12 mag for about 3 s, then a double flare at 29.4 and 27.1 km. Peak −17 mag at 02:59:20.32 UT under about 4 MPa. Seismo-acoustic source height 27.9 ± 1.0 km.
- **Finds**: more than 100 meteorites, 1.34 kg, along about 8 km (Sect. 2.3). SI Tables 9 and 10 list 100 finds with mass, latitude, longitude and date. They also name the finders, so drop that column. The largest stone is 490 g; the predicted ~1.5 kg fragment A has not been found.
- **Orbit truth**: telescopic solution JPL #13 and combined telescope + fireball solution #14 (Table 1, epoch 2022-12-14.0 TDB). The fireball-only orbit gives $a$ = 1.6356 AU, $e$ = 0.4369, $i$ = 3.430°, against 1.6293 AU, 0.4346, 3.418° from the telescope.
- **Winds**: ALADIN at 03 UT (Sect. 4.5), with the Herstmonceux radiosonde as an alternative. The rapid prediction two days after the fall (Borovička & Spurný 2023, IMO) used the Herstmonceux radiosonde of 13 February 00 UT.
- **Open data**: Zenodo doi:10.5281/zenodo.15328378, CC BY 4.0. Small files: `Dark_flight.zip` (11 MB) holds WRF vertical profiles, a sounding-style `wind.txt`, dark-flight parameter files (inputs written with WMPL utilities) for sphere, brick and cone shapes released at the end point or at the 27.7 km flare, the per-mass Monte Carlo results, and the dynamics of nine fragments (A–I) seen on the La Fresnaye video. The photometry archives are under 20 kB. `Fireball_trajectory.zip` (523 MB) and `Fireball_optical_data.zip` (1.2 GB) are large.
- **Published benchmarks**: Moscati et al. (2026) put all but one of 93 finds inside their 95% contour, with a median offset of 151 m for the best run. Carbognani et al. (accepted in *Icarus*) locate the strewn field to about 1 km from the orbit alone.

### 2. Novo Mesto

Used in MeteorFall as the test of the dark flight: [novo_mesto.md](novo_mesto.md).

- **Fall**: 2020-02-28 09:30:32 UT, daylight, south-eastern Slovenia. L5. Three meteorites, 720 g (469, 203 and 48 g).
- **Paper**: Vida et al., submitted to *MAPS* (2026). First results in Vida et al. (2021), EPSC2021-139.
- **Open data**: Zenodo doi:10.5281/zenodo.23194261, v1.0, one 63 MB zip, CC BY 4.0. Contents (from its README):
  - `trajectory/`: reduced astrometry of nine casual videos (CAMS FTPdetectinfo format), camera sites, the WMPL command, solver report, KML and the WMPL trajectory pickle.
  - `photometry/`: station light curves and a digitised CNEOS light curve.
  - `fragmentation_model/`: MetSim inputs and outputs and the fragmentation-event table.
  - `dark_flight/`: the WRF wind profile at the luminous end point, the dark-flight configuration, Monte Carlo endpoints for spheres and cones, and the comparison with the finds.
  - `tables/`: every article table as CSV, including the recovery coordinates (Tables 2 and S14).
  - Not included: the original videos (private) and the searchers' GPS tracks (withheld for privacy).
- **Trajectory** (Table 3): begin 72.569 km, end 17.075 km. Radiant azimuth 156.582° and elevation 47.858° (apparent, Earth-fixed). Initial speed 22.117 km/s. Geocentric α = 330.947°, δ = 2.360°, $v_g$ = 19.015 km/s. Orbit $a$ = 1.4549 AU, $e$ = 0.60948, $i$ = 8.776°.
- **Fragmentation** (Table 4): ten events from 72 to 23.5 km at 0.025–9.06 MPa. The main one is at 35.1 km and 3.41 MPa and releases 96.5% of the remaining mass.
- **Dark flight vs finds** (Table 5): the distance from each stone to the nearest modelled mass is 0.8–5.1 km for spheres and 0.8–4.5 km for cones, and the better shape differs from stone to stone. This makes the case a direct test of the shape assumption.

### 3. Ribbeck (2024 BX1)

- **Fall**: 2024-01-21 00:32:38 UT, near Ribbeck, Havelland, Germany. Aubrite (Bischoff et al. 2024, CC BY).
- **Paper**: Spurný et al. (2024), *A&A* 686, A67, CC BY 4.0, doi:10.1051/0004-6361/202449735 (arXiv:2403.00634).
- **Trajectory** (Table 2): begin 93.315 km at 52.58959° N, 12.38009° E; end 21.256 km at 52.63502° N, 12.64232° E. Slope 75.56°, azimuth 74.01° (Ondřejov convention, see Conventions). Length 74.42 km, duration 5.95 s.
- **Radiant and speed** (Table 3): $v_\infty$ = 15.199 ± 0.008 km/s; apparent α = 119.546°, δ = 46.739°; geocentric α = 114.592°, δ = 44.902°, $v_g$ = 10.476 km/s.
- **Dynamics**: light curve vs height in Fig. 5 and model in Fig. 7; lag in Fig. 8 (not tabulated). Table 4 lists seven fragmentation events from 66 to 24.4 km at 0.03–2.17 MPa, with parent and product masses. Table 5 lists fragments A–N with origin heights and initial masses of 14–990 g.
- **Orbit truth** (Table 3): bolide vs asteroid (MPEC 2024-B76): $a$ 1.3344 vs 1.33438 AU, $e$ 0.3740 vs 0.37402, $i$ 7.264 vs 7.2665°, ω 243.602 vs 243.604°, **Ω 300.092 vs 300.141°**. The authors attribute the Ω difference to the simplifications of the analytic method.
- **Winds and dark flight**: ALADIN forecast (Czech Hydrometeorological Institute) for 0 and 1 UT; dark flight with the Ceplecha (1987) method from 2 km/s. Predicted fall points in Fig. 9.
- **Finds**: about 200 pieces, about 1.8 kg, in a corridor about 1 km wide and 8 km long. Larger pieces (50–230 g) lie near Ribbeck and pieces below 10 g lie near Berge and Lietzow. The recovered mass is about 230 g per km along the corridor (Hamann et al. 2024, EPSC). The trajectory paper does not list individual finds. Whether Bischoff et al. (2024) or the Meteoritical Bulletin give a full list was not checked.

### 4. Žďár nad Sázavou

- **Fall**: 2014-12-09 16:16:45–54 UT, Czech Republic. L3.9.
- **Paper**: Spurný, Borovička & Shrbený (2020), *MAPS* 55, 376–401, doi:10.1111/maps.13444 (free preprint arXiv:1912.11784).
- **Trajectory** (Table 1): begin 98.062 km at 49.94052° N, 18.00129° E; end of the main body 36.310 km at 49.58873° N, 16.31110° E; end of the surviving fragment 24.710 km at 49.51609° N, 15.99090° E. Mean slope 25.66°, length 170.5 km, duration 9.16 s.
- **Radiant and orbit** (Table 2, Ceplecha method): $v_\infty$ = 21.89 ± 0.02 km/s; apparent α = 64.997°, δ = 30.406°; geocentric α = 69.298°, δ = 26.963°, $v_g$ = 18.56 km/s; $a$ = 2.093 AU, $e$ = 0.6792, $i$ = 2.796°, ω = 257.721°, Ω = 257.262°.
- **Dynamics**: Appendix S1 (`Supplementary_data.xlsx`, Wiley online supplement) holds the station coordinates, fireball dynamics (length vs time) and photometry. A severe fragmentation occurred at 0.016 MPa, and further ones at 1.4–2.5 MPa.
- **Winds** (Fig. 21): aircraft winds at 4–13 km, the ALADIN forecast for 16 UT, and the Prague 12 UT radiosonde above 27 km (University of Wyoming archive).
- **Finds** (Table 4): 5.92 g at 49.53205° N, 16.08326° E; 39.25 g at 49.51102° N, 15.97327° E; 41.70 g at 49.50751° N, 15.96280° E.

### 5. Winchcombe

- **Fall**: 2021-02-28 21:54:15.88 UT, Gloucestershire, UK. CM2.
- **Paper**: McMullan et al. (2024), *MAPS* 59, 927–947, CC BY, doi:10.1111/maps.13977.
- **Trajectory** (Table 2): begin 90.599 km at 51.870970° N, 3.109378° W; end 27.554 km at 51.940114° N, 2.096335° W. $v$ = 13.86 ± 0.01 km/s, radiant azimuth 263.342° and altitude 41.919°. Geocentric α = 56.638°, δ = 17.713°, $v_g$ = 8.123 km/s (Table 5).
- **Fragmentation** (Table 4): from 0.025 MPa at 65.3 km to 0.59 MPa at 34.9 km, where three ~0.12 kg fragments formed. The abstract reports a near-catastrophic fragmentation at about 0.07 MPa.
- **Finds**: 602 g known mass in a strewn field about 600 m wide and 8.5 km long, east–west, with the largest piece at the east end (Russell et al. 2023, CC BY). Find positions are plotted in McMullan et al. Fig. 12; a coordinate list was not checked.
- **Winds**: WRF v4.0, run started 12 UT; dark flight with the DFN code (Towner et al. 2022).
- **Open data**: Zenodo doi:10.5281/zenodo.6685719, CC BY 4.0: `astrometry_photometry.tar` (102 kB, Global Fireball Exchange format), `trajectory.tar` (481 kB), `atmospheric_data.tar` (677 MB), `orbital_integrations.tar` (553 MB), `optical_records.tar.gz` (2.9 GB).
- **Published benchmark**: Moscati et al. (2026) find 78% of fragments inside their 99.9% region.

### 6. Almahata Sitta (2008 TC3)

- **Fall**: 2008-10-07, CNEOS peak 02:45:45 UT, Nubian Desert, Sudan. Polymict ureilite, with 20–30% by mass of ordinary, enstatite and carbonaceous chondrites.
- **Trajectory**: from astrometry (Jenniskens et al. 2009; Farnocchia et al. 2017). Meteosat 8 caught the fireball at 45 and 37.5 km (−18.8 and −19.7 mag) and the dust clouds at about 44 and 36 km (Borovička & Charvát 2009). There is no ground-camera deceleration curve.
- **Finds** (Shaddad et al. 2010): more than 600 meteorites of 0.2–379 g, 10.7 kg in total, over 30 × 7 km. They fell at about 1.3 kg/km nearly independently of mass. The strewn field lies 1.8 km south of the calculated approach path, and the paper discusses the wind effect. A later abstract (Goodrich et al. 2017) counts about 660 finds, all with fall coordinates. The paper is paywalled and the table format was not checked.
- **Use**: the main independent-orbit test, and a strewn field 30 km long. The heterogeneous, very weak body (breakup near 37 km) is an extreme case for the fragmentation model.

### 7. Košice

- **Fall**: 2010-02-28 22:25 UT, eastern Slovakia. H5.
- **Trajectory and fragmentation** (Borovička et al. 2013, paywalled): three security videos from Hungary and radiometric light curves from seven EN stations. Slope 60°, 15 km/s, maximum −18 mag at 36 km, end at 17 km at 4.5 km/s. The fragmentation model fits both the light curve and the deceleration. Fragmentation started at 0.1 MPa and was heavy below 1 MPa; initial mass about 3500 kg.
- **Finds** (Tóth et al. 2015, free to read): 218 fragments, 11.3 kg, over 5 × 3 km. The paper catalogues 78 fragments with mass, size, location and discoverer (drop the names).

### 8. Motopi Pan (2018 LA)

- **Fall**: 2018-06-02 16:44 UT, Central Kalahari Game Reserve, Botswana. Howardite (HED).
- **Paper**: Jenniskens et al. (2021), *MAPS* 56, 844–893, doi:10.1111/maps.13653 (arXiv:2105.05997). Video records located the main flare.
- **Finds**: 23 in the paper. Table 7 lists locations, altitudes, dates, finders and masses. This was seen only in an indexed excerpt; the full PDF (>10 MB) was not opened. The Meteoritical Bulletin entry reportedly lists 24 specimens and 214.5 g, and Moscati et al. (2026) use 33 finds.
- **Published benchmark**: Moscati et al. (2026) put all finds but one inside their 80% area, about 1.67 km from the predicted centre.

### 9. Zadzim

- **Fall**: 2026-04-17 18:53:58 UT, Poland. Iron, one 2.9 kg mass. Observed by the EN and the Skytinel network.
- **Paper**: Borovička et al., accepted in *A&A*, arXiv:2611.32268 (DOI 10.1051/0004-6361/202663702 from the Zenodo record).
- **Open data**: Zenodo doi:10.5281/zenodo.24403049, CC BY 4.0, 0.2 MB. For Zadzim and seven other iron fireballs: length along the trajectory and height vs time per station (photographic or video), and absolute magnitude vs time (photographic, video or radiometric). Zadzim runs from 85.37 km (52.0677° N, 18.6277° E) to 13.71 km (51.8520° N, 18.8216° E).
- **Use**: no fragmentation despite 5.2 MPa, and a falling ablation coefficient (≤0.08 kg/MJ). This makes it a clean test of the single-body equations against raw length–time data. Density and luminous efficiency are those of an iron, not a stone.

### 10–15. Other Ranked Events

- **Golden**: Brown et al. (2023), *MAPS* 58, 1773–1807, CC BY. 2021-10-04 05:34 UT; 54°, 18 km/s, luminous from above 84 km to 18 km, peak −14 mag. More than half the mass was lost in a flare near 31 km under 3.3 MPa. Two fragments: 1.3 kg (landed on a bed) and 0.9 kg (found on the second day of a search guided by dark flight). Initial mass 70–200 kg.
- **DFN/GFO packages** (all Zenodo, CC BY 4.0, each with a small `trajectory` and `atmospheric_data` file and large photographic records):
  - Madura Cave, 2020-06-19, Western Australia, L5, one 1.072 kg stone, Aten orbit. doi:10.5281/zenodo.5763497; paper Devillepoix et al. (2022), CC BY-NC.
  - Arpu Kuilpu, 2019-06-01, South Australia, H5, one 42 g stone from a ~2 kg meteoroid. doi:10.5281/zenodo.5775303 (includes search GPS tracks); paper Shober et al. (2022), CC BY-NC.
  - Al-Khadhaf, 2022-03-08, Oman, H5–6, two stones of 13.85 and 8.21 g. Trajectory 67.6–30.2 km, slope 68.4°, 14.0 km/s. doi:10.5281/zenodo.18181404 (`DN220308_03_trajectory.csv`); paper Zappatini et al. (2026), CC BY.
  - Raja, Oman, EH3: data released (doi:10.5281/zenodo.18744094) for a paper submitted in 2026.
- **Murrili**: Sansom et al. (2020); 2015-11-27 10:43:45.526 UT; 10 DFN stations; 13.68 km/s; 85 to 18 km; slope 68.5°. Strong winds dominated the dark flight. The 1.68 kg stone was dug from 42 cm of lake mud less than 50 m from the predicted fall line. Towner et al. (2022, *PSJ*, CC BY) use Murrili to show how shape, mass and density move the predicted point. A sphere does not reproduce the find for this flattened stone.
- **Ejby**: trajectory in Spurný et al. (2017, *PSS*, paywalled). Haack et al. (2019; arXiv:2102.00715) give 11 fragments (8982 g), a find map with masses (Fig. 1), and dark flight from 53, 25, 18 and 15 km with Danish Meteorological Institute winds. The 6.5 kg fragment can only be explained with aerodynamic forces in dark flight.
- **Grimsby**: Brown et al. (2011). Six all-sky videos, CCD, radar and infrasound. 20.91 ± 0.19 km/s, radiant azimuth 309.40°, entry angle 55.20°. Flares at 39, 33 and 30 km; early fragmentation near 70 km at about 0.1 MPa and the main flare at 1.5 MPa. 13 fragments, 215 g.
- **Neuschwanstein**: Spurný, Oberst & Heinlein (2003) for the trajectory and orbit; Oberst et al. (2004) for the search (three EL6 fragments in high-mountain terrain). Its orbit is nearly identical to that of Příbram.

## Other Events

Shorter entries. Types are from the meteoriteorbits.info list (via WMPL); other values are from the cited papers.

| Event | Date | Type | What is available | Source | Access |
|---|---|---|---|---|---|
| Morávka | 2000-05-06 | H5–6 | 3 casual videos, seismic; slope 20.4°, 22.5 km/s, end 21 km; 6 stones, 1.4 kg; fragmentation in Part 4 | Borovička et al. 2003a,b | Paywalled |
| Stubenberg | 2016-03-06 | LL6 | EN trajectory and strewn-field prediction; 6 stones, 1473 g | Bischoff et al. 2017 | Free copy (green) |
| Haag | 2024-10-24 | LL4–6 | 5 stones, ~151 g; trajectory only in a conference abstract | Bischoff et al. 2025 (CC BY); Spurný & Borovička 2025 | Paper open |
| Renchen, Hradec Králové, Pusté Úlany | 2018, 2016, 2022 | L5–6, LL5, H5 | EN orbits; no full trajectory paper found | Spurný & Borovička 2025 (abstract); Bischoff et al. 2019 (Renchen meteorite) | Abstract only |
| Kindberg | 2020-11-19 | L6 | Orbit listed from an ADS-only entry (Kovago 2021); no trajectory paper found | meteoriteorbits.info | Not checked |
| Benešov | 1991-05-07 | LL3.5/H5 | Reanalysed EN trajectory; 4 small fragments found within 40 m of the predicted line, 20 years later | Spurný et al. 2014 | Free to read |
| Cavezzo | 2020-01-01 | L5-an | 8 PRISMA cameras; 68°, 12.8 km/s, end 21.5 km; 2 pieces (3.1 and 52.2 g); two flares in strewn-field model | Gardiol et al. 2021 | Free to read |
| Traspena | 2021-01-18 | L5 | Cameras + casual videos; 76.7°, 75.1–15.75 km; fragmentation at 1–5 MPa; strewn field from 3 dark flights; one 527 g stone | Andrade et al. 2023 | CC BY |
| Sariçiçek | 2015-09-02 | Howardite | Video trajectory, 17.3 km/s; fragmentations at 37, 33, 31, 27 km; 343 documented stones (coordinates not checked) | Unsalan et al. 2019 | Free to read |
| Chelyabinsk | 2013-02-15 | LL5 | Video trajectory and orbit; very large airburst; strewn-field data on the Meteoritical Bulletin (entry 57165) | Borovička et al. 2013b; Popova et al. 2013 | Paywalled; MBD |
| Sutter's Mill | 2012-04-22 | CM2 | 28.6 km/s entry, Doppler-radar-guided recovery | Jenniskens et al. 2012 | Free copy (NASA) |
| Creston, Novato | 2015, 2012 | L5/6, L6 | Video trajectories and orbits; finds not checked | Jenniskens et al. 2019, 2014 | Creston free copy |
| Dishchii'bikoh | 2016-06-02 | LL7 | Video trajectory; flares at 44, 34, 29, 25 km; 0.9–29 g stones under the radar footprint | Jenniskens et al. 2020 | Paywalled |
| Dingle Dell | 2016-10-31 | L/LL5 | DFN; 15.44 km/s, 51°, 81–19 km; 1.15 kg found within 130 m of the predicted line | Devillepoix et al. 2018 | CC BY-SA |
| Annama | 2014-04-18 | H5 | Finnish Fireball Network; 2 stones a few hundred metres from the predicted site | Trigo-Rodríguez et al. 2015 | Free to read |
| Ozerki | 2018-06-21 | L6 | Meteoroid parameters (paper not opened); CNEOS record exists | Kartashova et al. 2020 | Paywalled |
| Ådalen | 2020-11-07 | Iron | 13.8 kg iron; trajectory, dark flight and possible ricochet; raw videos and images on Zenodo | Kyrylenko et al. 2023 (orbit, CC BY); Moilanen et al. 2026 (arXiv, submitted) | Open raw data |
| Hillsborough | 2024-07-16 | CM1/2 | Daytime fireball over the New York area; orbit uncertain ($a$ = 2.13 ± 0.33 AU) | Jenniskens et al. 2026 | CC BY |
| Flensburg, Antonin | 2019, 2021 | C1-ung, L5 | Daylight fireballs; trajectory and orbit papers (not opened) | Borovička et al. 2021; Shrbený et al. 2022 | Paywalled; CC BY-NC-ND |
| Santa Filomena | 2020-08-19 | H5–6 | Shower; orbit from weather-broadcast cameras | Tosi et al. 2023 | Free copy |

## Pre-Impact-Observed Asteroids

These are the only cases where the orbit does not come from the fireball. Orbits are JPL SBDB solutions read through the SBDB API on 2026-12-03. **They are osculating elements at the SBDB epoch, which is 0–1 day before impact**, and Earth's attraction has already changed them.

| Asteroid | Impact (UT) | Location | Meteorites | Trajectory / analysis | SBDB $a$, $e$, $i$ (epoch) |
|---|---|---|---|---|---|
| 2008 TC3 | 2008-10-07 02:46 | Nubian Desert, Sudan | **Almahata Sitta**: >600, 10.7 kg | Jenniskens et al. 2009; Borovička & Charvát 2009; Farnocchia et al. 2017; Shaddad et al. 2010 | 1.30821, 0.312067, 2.54222° (2008-10-07.0) |
| 2014 AA | 2014-01-02 ~03:05 | Atlantic, ~13.1° N 44.7° W ± 140 km | None (ocean) | Farnocchia et al. 2016 (astrometry + infrasound) | 1.16157, 0.210903, 1.41095° |
| 2018 LA | 2018-06-02 16:44 | Kalahari, Botswana | **Motopi Pan**: 23 (paper) | Jenniskens et al. 2021 | 1.37640, 0.431861, 4.29741° (2018-06-02.0) |
| 2019 MO | 2019-06-22 21:25 (CNEOS peak; ESA lists 21:30) | Caribbean, south of Puerto Rico | None (ocean) | CNEOS record | 2.52620, 0.628799, 1.56067° |
| 2022 EB5 | 2022-03-11 21:22 | North Atlantic between Iceland and Jan Mayen, ~70° N 9° W | None (ocean) | CNEOS record | 2.82957, 0.686318, 10.4219° |
| 2022 WJ1 | 2022-11-19 08:26 | Lake Ontario / Niagara, Canada | None found (most mass over water, per ESA) | Kareta et al. 2024 | 1.90474, 0.513141, 2.61764° |
| 2023 CX1 | 2023-02-13 02:59 | Normandy, France | **Saint-Pierre-le-Viger**: >100, 1.34 kg | Egal et al. 2025 | 1.63586, 0.437097, 3.43525° (2023-02-12.0) |
| 2024 BX1 | 2024-01-21 00:32 | Brandenburg, Germany | **Ribbeck**: ~200, ~1.8 kg | Spurný et al. 2024 | 1.33649, 0.375495, 7.29309° (2024-01-20.0) |
| 2024 RW1 | 2024-09-04 16:39 | Philippine Sea off Luzon | None (ocean, per ESA) | CNEOS record | 2.50711, 0.706775, 0.528053° |
| 2024 XA1 | 2024-12-03 16:15 | Sakha (Yakutia), Russia | None reported; taiga | Gianotto et al. (accepted in *Icarus*), predicted strewn fields | 1.69639, 0.497679, 0.108345° |
| 2024 UQ | 2024-10-22 10:54 | Pacific, ~30° N 136° W | None | CNEOS record without velocity | 2.16828, 0.725826, 1.71117° |
| 2026 JN4 | 2026-05-15 ~13:40 | Arafura Sea | None; impact corridor too large | ESA NEOCC | 1.49489, 0.42754, 13.0402° |
| 2026 RW1 | 2026-09-06 16:07 | Indian Ocean NW of Australia | None (ocean) | ESA NEOCC; faint fireball photographed from Broome (GFO blog) | 0.942532, 0.191691, 1.51472° |

Of the ten asteroids in the original list, only four produced meteorites, and only those four have strewn fields to compare.

**Epoch matters.** The table below shows the same objects through the JPL Horizons API at an epoch weeks before encounter.

| Asteroid | Epoch (TDB) | $a$ [AU] | $e$ | $i$ [°] | Ω [°] | ω [°] |
|---|---|---|---|---|---|---|
| 2008 TC3 | 2008-09-07 | 1.265298 | 0.281290 | 2.29668 | 194.1875 | 233.8759 |
| 2023 CX1 | 2022-12-14 | 1.629318 | 0.434566 | 3.41838 | 323.8710 | 218.7882 |
| 2024 BX1 | 2023-12-20 | 1.334308 | 0.374061 | 7.26743 | 300.1320 | 243.6276 |

- The 2023 CX1 row reproduces Egal et al. Table 1 (JPL #14 at 2022-12-14) to all printed digits, so the procedure is the same as theirs.
- For 2008 TC3 the SBDB epoch is 2.8 h before impact. Between the two epochs, $a$ changes by 0.043 AU and $e$ by 0.031, far more than any fireball uncertainty.
- A Ceplecha orbit removes Earth's attraction analytically. It should therefore be compared with elements at a pre-encounter epoch, or the telescopic state should be integrated with ASSIST to the same epoch as the numerical method in [source_region.md](source_region.md). Comparing the geocentric radiant and $v_g$ directly avoids the epoch question for the first step.

Query used:

```
https://ssd.jpl.nasa.gov/api/horizons.api?format=text&COMMAND='DES=2023 CX1;'&EPHEM_TYPE=ELEMENTS
    &CENTER='500@10'&START_TIME='2022-12-14'&STOP_TIME='2022-12-15'&STEP_SIZE='1 d'&REF_PLANE=ECLIPTIC
```

## Databases and APIs

### Compilations of Meteorite Orbits

- **meteoriteorbits.info**: 61 meteorites with instrumentally determined orbits (as of 2026-09-22), with type, date, time, mass, elements and a reference code. The newest entries are Hillsborough and Haag. No licence and no download format are stated.
- **WMPL `wmpl/share/Meteorites_with_Orbits.csv`**: a semicolon-separated copy of the same list with element uncertainties, in an MIT-licensed repository. It can be refreshed with a WMPL script. It is the easiest machine-readable source, but it inherits the errors noted in the Overview.
- **Granvik & Brown (2018)** Table 1 and **Borovička, Spurný & Brown (2015)** (22 falls, *Asteroids IV*, arXiv:1502.03307) are older, curated compilations.
- **Shober (2025)**, Zenodo doi:10.5281/zenodo.15556459: 46 instrumentally observed falls and 535 possible meteorite-dropping fireballs from GFO, FRIPON and EFN, with geocentric radiants. The files were **embargoed** when checked. A companion debiased fireball set (doi:10.5281/zenodo.16945247) is restricted.

### Meteoritical Bulletin Database (MBD)

- `https://www.lpi.usra.edu/meteor/metbull.php?code=<id>` for each meteorite: classification, mass, fall coordinates.
- Strewn-field pages `https://www.lpi.usra.edu/meteor/strewnfield.php?id=<id>` list individual stones with mass and coordinates for some falls. Moscati et al. (2026) cite id 57165 (2021) for Chelyabinsk and id 79565 (2023) for 2023 CX1. A Meteoritical Bulletin report (No. 107, not opened here) reportedly uses Sutter's Mill as its example.
- The site sits behind a bot-protection page: scripted requests (curl, WebFetch) got HTTP 403 on 2026-12-03. Use a browser and save the tables by hand. The terms of use were not checked.

### NASA CNEOS Fireball API

- `GET https://ssd-api.jpl.nasa.gov/fireball.api?vel-comp=true` (v1.2): peak-brightness time, latitude, longitude, altitude, radiated energy, impact energy, and the entry velocity components $v_x, v_y, v_z$ in km/s in an Earth-fixed geocentric frame (z toward the north pole, x toward the prime meridian). Only date and energies are guaranteed non-null. No uncertainties are given. Cite Tagliaferri et al. (1994) for the data.
- **Known biases**: Devillepoix et al. (2019) found serious problems with the accuracy of the reported velocity vector. Brown & Borovička (2023) found speed errors of 10–15 km/s at high speeds and radiant errors averaging more than 10° where independent data exist. Peña-Asensio et al. (2022) use the catalogue for orbit statistics. Use it only as a secondary check, with uncertainties inflated accordingly.
- **Falls with a matching CNEOS record**, matched by date and position on 2026-12-03:

| Event | CNEOS peak (UT) | Lat, lon | Alt [km] | $v$ [km/s] |
|---|---|---|---|---|
| 2008 TC3 | 2008-10-07 02:45:45 | 20.9 N, 31.4 E | 38.9 | 13.3 |
| Košice | 2010-02-28 22:24:50 | 48.7 N, 21.0 E | 37.0 | 15.1 |
| Chelyabinsk | 2013-02-15 03:20:26 | 54.8 N, 61.1 E | 23.3 | 18.6 |
| Sariçiçek | 2015-09-02 20:10:30 | 39.1 N, 40.2 E | 39.8 | 24.1 |
| 2018 LA | 2018-06-02 16:44:12 | 21.2 S, 23.3 E | 28.7 | 16.9 |
| Ozerki | 2018-06-21 01:16:20 | 52.8 N, 38.1 E | 27.2 | 14.4 |
| Viñales | 2019-02-01 18:17:09 | 22.5 N, 83.8 W | 23.7 | 16.3 |
| 2019 MO | 2019-06-22 21:25:47 | 14.9 N, 66.2 W | 25.0 | 14.9 |
| Flensburg | 2019-09-12 12:49:47 | 54.5 N, 9.2 E | 42 | 18.5 |
| Novo Mesto | 2020-02-28 09:30:34 | 45.7 N, 15.1 E | 34.5 | 21.5 |
| Ådalen | 2020-11-07 21:27:04 | 59.8 N, 16.8 E | 22.3 | 16.7 |
| 2022 EB5 | 2022-03-11 21:22:45 | 70.0 N, 9.1 W | 33.3 | 17.2 |
| 2024 RW1 | 2024-09-04 16:39:32 | 18.0 N, 122.9 E | 25.0 | 19.7 |

  - Matching by date alone is not enough. On the dates of Ejby, Winchcombe and Žďár the catalogue holds unrelated events thousands of kilometres away.
  - 2023 CX1, 2024 BX1, 2024 XA1, 2022 WJ1 and Hamburg have no CNEOS record on their fall dates.
  - For Novo Mesto, the CNEOS velocity converted to a local radiant (az 155.0°, el 47.3°) is 1.2° from the video radiant, and its speed (21.5 km/s at 34.5 km) is close to the video initial speed (22.1 km/s). This is one good case, not a bound on the error.
  - 2008 TC3, 2018 LA, 2019 MO, 2022 EB5 and 2024 RW1 have both a CNEOS vector and a telescopic orbit, so they can measure the CNEOS orbit error directly.

### JPL SBDB and Horizons

- SBDB API: `https://ssd-api.jpl.nasa.gov/sbdb.api?sstr=2023%20CX1&full-prec=1` gives elements, covariance-derived sigmas, observation counts and $H$. It returned intermittent HTTP 500 errors; retry with a delay.
- Horizons API (above) gives elements or state vectors at any epoch and is the right source for pre-encounter comparisons.

### Open-Source References

- **WMPL** (Western Meteor Physics Library), `github.com/wmpg/WesternMeteorPyLib`, MIT. It covers trajectory solving (Monte Carlo), Ceplecha orbits, MetSim and the erosion model, drag fitting, NRLMSISE-00/NRLMSIS 2 and REBOUND integration. It is not on PyPI (conda and `setup.py`). WMPL has **no dark-flight integrator**: `Utils/DragFit.py` stops where the path bends, and `Utils/SampleTrajectoryPositions.py` writes the end state as input for a separate dark-flight code. The Novo Mesto and 2023 CX1 dark-flight configuration files are made that way, but the program that ran them (the Western group's own; `wmpg/Supracenter` calls it as a private binary) is not public, so the published endpoints can be compared with but not re-run.
- **DFN code**, `github.com/desertfireballnetwork`: `DFN_darkflight` (MIT; dark flight of Towner et al. 2022), `dtf_triangulation` (MIT), `alpha_beta_modules` (MIT) and `GFE_converters` (Global Fireball Exchange astrometry format). A WRF-based weather toolkit (Cupák et al. 2024, EPSC) is described as public, but its repository was not identified.
- **Global Meteor Network**: trajectory summary files at `globalmeteornetwork.org/data/traj_summary_data/`, updated every 6 h, CC BY 4.0. Cite Vida et al. (2020, 2021). Useful for fireballs observed by GMN cameras; specific meteorite falls in it were not checked. One row per meteor, no per-event WMPL reports; `scripts/import_wmpl.py --gmn-id` makes a case from a row ([cases.md](cases.md#a-fireball-from-the-global-meteor-network)).
- **FRIPON Geminid comparison** (Shober et al. 2025, Zenodo doi:10.5281/zenodo.15650370, CC BY 4.0): the same FRIPON events reduced by the FRIPON, DFN, WMPL and AMOS pipelines. It benchmarks trajectory solvers, not falls.
- **EN catalogue of 824 fireballs, 2017–2018** (Borovička et al. 2022, *A&A* 667, A157, CC BY): trajectory, velocity, radiant, orbit, terminal mass and maximum dynamic pressure for each fireball. Renchen (2018-07-10) falls inside the period; whether it is listed was not checked. Borovička et al. (2020, *AJ*) model the fragmentation of seven EN ordinary-chondrite falls and find two strength phases, 0.04–0.12 MPa and 0.9–5 MPa. These are the reference values for the strength scaling in MeteorFall.
- **Moscati et al. (2026)** (TU Delft and ESA, arXiv:2609.01722) is the closest published analogue of MeteorFall. It covers entry from an orbit solution, ablation, cascading fragmentation, GFS winds and Monte Carlo, validated on 2023 CX1, 2008 TC3, 2018 LA, Winchcombe and Chelyabinsk. Interactive outputs are at doi:10.5281/zenodo.18803957 (CC BY 4.0). No solver code is released.

### Wind Sources Used in Published Dark Flights

| Event | Wind source in the paper |
|---|---|
| Hamburg (MeteorFall) | GFS 0.5°, single profile at the end point |
| Saint-Pierre-le-Viger | ALADIN 03 UT; Herstmonceux radiosonde; WRF profiles in the data package |
| Ribbeck | ALADIN (CHMI), 0 and 1 UT |
| Žďár nad Sázavou | Aircraft winds 4–13 km, ALADIN 16 UT, Prague radiosonde 12 UT above 27 km |
| Winchcombe | WRF v4.0 (12 UT run), in the data package |
| Novo Mesto | WRF profile at the end point, in the data package |
| DFN/GFO falls | `atmospheric_data` file in each package (contents not opened; the DFN models winds with WRF, Cupák et al. 2024) |
| Ejby | Danish Meteorological Institute (not public) |
| Moscati et al. 2026 | GFS 0.25°, ~3-hourly, US Standard Atmosphere above |

Radiosondes used by the EN papers come from the University of Wyoming archive (`weather.uwyo.edu/upperair/sounding.html`). ERA5 and the NOAA IGRA radiosonde archive are other open options that were not checked here. Where a paper's own profile is in its data package, use it first; that separates wind error from model error.

## Conventions to Watch

- **Azimuth**: Ondřejov papers give an azimuth equal to the heading measured from north, which is the same number as the radiant azimuth measured from south. Ribbeck's 74.01° is a flight toward ENE, and Žďár's radiant azimuth 252.8° (Table 1) corresponds to a flight toward WSW. WMPL-based papers (Egal, McMullan, Vida) and Brown et al. give the radiant azimuth from north: 281.4° for 2023 CX1 and 263.3° for Winchcombe, both flying east. ESA's impactor table gives the heading (101.4° for 2023 CX1).
- **Slope / zenith angle**: "slope" is the elevation of the trajectory above the horizon. Brown et al. (2019) call the Hamburg elevation a "zenith angle" (see [source_region.md](source_region.md)).
- **Time stamps**: papers use the first detection or a reference time; CNEOS uses the time of peak brightness.
- **Speeds**: $v_\infty$ at the top of the trajectory (fireball papers), speed at peak brightness (CNEOS) and speed at 100 km (ESA) are not the same quantity.
- **Personal data**: several find tables include finder names (2023 CX1 Tables 9–10, Žďár Table 4, Košice catalogue, 2018 LA Table 7). Import only coordinates, masses and dates.

## Recommended First Events after Hamburg

**1. Saint-Pierre-le-Viger (2023 CX1).** It tests both outputs.

- **Orbit**: run the Ceplecha reduction on Table 3 and compare with Horizons at 2022-12-14 (above) and with the published fireball-only orbit ($a$ = 1.6356 AU). Compare the geocentric radiant (117.25°, 34.81°) and $v_g$ (8.91 km/s) first.
- **Flight**: compare the modelled breakup with the double flare at 29.4/27.1 km under about 4 MPa, and with the video fragments A–I and their masses.
- **Strewn field**: use the WRF profile from the package and then GFS. Score the 100 finds by the median distance from each find to the modelled point of its mass and by the fraction inside the 95% region, and compare with Moscati et al. (151 m; all but one within 95%).

**2. Ribbeck (2024 BX1).** This is the cleanest orbit test of the Ceplecha implementation.

- **Orbit**: reproduce the bolide elements of Table 3 from Tables 2–3. Check that MeteorFall shows the same Ω offset of about 0.05° from the asteroid, and that the numerical (ASSIST) method removes it.
- **Fragmentation**: run the cascade against Table 4 (heights, pressures, parent/product masses).
- **Strewn field**: compare with Fig. 9 and with the ~230 g/km mass distribution along the 8 km corridor. A list of individual finds still has to be obtained (Bischoff et al. 2024, or the Meteoritical Bulletin by hand).

**3. Novo Mesto.** Step-by-step comparison against an open reference pipeline.

- **Trajectory**: use the WMPL report and pickle as the trajectory input.
- **Fragmentation**: the MetSim table (Table 4, ten events up to 9 MPa) for the fragmentation model.
- **Dark flight**: the WRF profile and the published dark-flight endpoints. Compare the per-stone distances for sphere vs cone (Table 5). The shape effect there is several kilometres, which makes this case a check of the drag-shape assumption.

**4. Žďár nad Sázavou.** Deceleration and a long, shallow trajectory.

- **Flight**: fit the length-vs-time data from the online supplement with the single-body equations up to the 2.1 s breakup. Then compare the flare pressures (0.016 MPa, 1.4–2.5 MPa) with the strength scaling.
- **Strewn field**: predict the three finds of Table 4 with the published composite wind profile, then with GFS. At a 25.7° slope the wind and the along-track spread matter more than for Hamburg's 66° entry.

**5. Winchcombe.** A weak body and open astrometry.

- **Trajectory**: re-solve from the GFE astrometry, or take Table 2 directly.
- **Strength**: test the low-strength end of the model (first fragmentation at 0.025 MPa, maximum 0.6 MPa).
- **Strewn field**: use the WRF output to compare with the 8.5 km east–west strewn field and the 78% coverage reported by Moscati et al.

**Quick check: Zadzim.** The open length–time data of an unfragmented iron fireball are a small, clean regression test for the integrator and the drag–ablation coefficients before any fragmentation is switched on.

### Reference Inputs

All values from the papers cited above, with heights as published. Saint-Pierre-le-Viger's are above the WGS84 ellipsoid (Table 3 of Egal et al.). Žďár's and Novo Mesto's are above the EGM96 geoid, and so, inferred, are Hamburg's. Ribbeck's and Winchcombe's datums were not checked. The cases in `data/` add the geoid height N where needed (see their `height_note`).

| Event | Begin (lat, lon, h) | End (lat, lon, h) | $v_\infty$ [km/s] | Apparent radiant (α, δ) | Epoch (UT) |
|---|---|---|---|---|---|
| Hamburg | 42.320, −83.567, 83.02 km | 42.451, −83.857, 19.73 km | 15.83 | 72.83°, 27.37° | 2018-01-17 01:08:29 |
| Saint-Pierre-le-Viger | 49.92182, −0.16713, 101.755 km | 49.78903, 0.80614, 18.912 km | 14.04 | 128.286°, 41.505° | 2023-02-13 02:59:13.22 |
| Ribbeck | 52.58959, 12.38009, 93.315 km | 52.63502, 12.64232, 21.256 km | 15.199 | 119.546°, 46.739° | 2024-01-21 00:32:38.48 |
| Žďár nad Sázavou | 49.94052, 18.00129, 98.062 km | 49.51609, 15.99090, 24.710 km | 21.89 | 64.997°, 30.406° | 2014-12-09 16:16:45 |
| Winchcombe | 51.870970, −3.109378, 90.599 km | 51.940114, −2.096335, 27.554 km | 13.86 | not checked (geocentric 56.638°, 17.713°) | 2021-02-28 21:54:15.88 |
| Novo Mesto | in `trajectory/` report, 72.569 km | in report, 17.075 km | 22.117 | az 156.582°, el 47.858° (ground-fixed) | 2020-02-28 09:30:32 |

The 2023 CX1 and Žďár trajectories are piecewise: the trajectory changes direction slightly at the main flare. Use the post-flare segment for dark flight.

## References

- Andrade, M. et al. (2023). The Traspena meteorite: heliocentric orbit, atmospheric trajectory, strewn field, and petrography of a new L5 ordinary chondrite. *MNRAS* 518, 3850–3876. doi:10.1093/mnras/stac2911
- Bischoff, A. et al. (2017). The Stubenberg meteorite—An LL6 chondrite fragmental breccia recovered soon after precise prediction of the strewn field. *MAPS* 52, 1683–1703. doi:10.1111/maps.12883
- Bischoff, A. et al. (2019). The Renchen L5-6 chondrite breccia – The first confirmed meteorite fall from Baden-Württemberg (Germany). *Geochemistry* 79, 125525. doi:10.1016/j.chemer.2019.07.007
- Bischoff, A. et al. (2023). Saint-Pierre-le-Viger (L5-6) from asteroid 2023 CX1 recovered in the Normandy, France. *MAPS* 58, 1385–1398. doi:10.1111/maps.14074
- Bischoff, A. et al. (2024). Cosmic pears from the Havelland (Germany): Ribbeck, the twelfth recorded aubrite fall in history. *MAPS* 59, 2660–2694. doi:10.1111/maps.14245
- Bischoff, A. et al. (2025). The fall of the Haag (LL4-6) chondrite breccia. *MAPS* 60, 2676–2702. doi:10.1111/maps.70060
- Borovička, J. & Charvát, Z. (2009). Meteosat observation of the atmospheric entry of 2008 TC3 over Sudan and the associated dust cloud. *A&A* 507, 1015–1022. doi:10.1051/0004-6361/200912639
- Borovička, J. & Kalenda, P. (2003). The Morávka meteorite fall: 4. Meteoroid dynamics and fragmentation in the atmosphere. *MAPS* 38, 1023–1043. doi:10.1111/j.1945-5100.2003.tb00296.x
- Borovička, J. et al. (2003). The Morávka meteorite fall: 1. Description of the events and determination of the fireball trajectory and orbit from video records. *MAPS* 38, 975–987. doi:10.1111/j.1945-5100.2003.tb00293.x
- Borovička, J. et al. (2013a). The Košice meteorite fall: Atmospheric trajectory, fragmentation, and orbit. *MAPS* 48, 1757–1779. doi:10.1111/maps.12078
- Borovička, J. et al. (2013b). The trajectory, structure and origin of the Chelyabinsk asteroidal impactor. *Nature* 503, 235–237. doi:10.1038/nature12671
- Borovička, J., Spurný, P. & Brown, P. (2015). Small near-Earth asteroids as a source of meteorites. In *Asteroids IV*. doi:10.2458/azu_uapress_9780816532131-ch014 (arXiv:1502.03307)
- Borovička, J. et al. (2020). Two strengths of ordinary chondritic meteoroids as derived from their atmospheric fragmentation modeling. *AJ* 160, 42. doi:10.3847/1538-3881/ab9608
- Borovička, J. et al. (2021). Trajectory and orbit of the unique carbonaceous meteorite Flensburg. *MAPS* 56, 425–439. doi:10.1111/maps.13628
- Borovička, J. et al. (2022). Data on 824 fireballs observed by the digital cameras of the European Fireball Network in 2017–2018. I. *A&A* 667, A157. doi:10.1051/0004-6361/202244184
- Borovička, J. & Spurný, P. (2023). The atmospheric trajectory of 2023 CX1 and the possible meteorite strewn field. IMO news, 15 Feb 2023. https://www.imo.net/the-atmospheric-trajectory-of-2023-cx1-and-the-possible-meteorite-strewn-field/
- Borovička, J. et al. (2026). The 2026 iron meteorite fall near Zadzim (Poland) and atmospheric ablation of iron meteoroids. *A&A*, accepted. arXiv:2611.32268. Data: doi:10.5281/zenodo.24403049
- Brown, P. et al. (2011). The fall of the Grimsby meteorite—I: Fireball dynamics and orbit from radar, video, and infrasound records. *MAPS* 46, 339–363. doi:10.1111/j.1945-5100.2010.01167.x
- Brown, P. G. et al. (2019). The Hamburg meteorite fall: Fireball trajectory, orbit, and dynamics. *MAPS* 54, 2027–2045. doi:10.1111/maps.13368
- Brown, P. G. et al. (2023). The Golden meteorite fall: Fireball trajectory, orbit, and meteorite characterization. *MAPS* 58, 1773–1807. doi:10.1111/maps.14100
- Brown, P. G. & Borovička, J. (2023). On the proposed interstellar origin of the USG 20140108 fireball. *ApJ* 953, 167. doi:10.3847/1538-4357/ace421
- Carbognani, A., Fenucci, M., Salerno, R. & Micheli, M. Ab initio strewn field for small asteroids impacts. *Icarus*, accepted. arXiv:2410.15823
- Ceplecha, Z. (1987). *Bull. Astron. Inst. Czechosl.* 38, 222.
- Cupák, M. et al. (2024). A weather modelling software toolkit for planetary science applications. EPSC2024-810.
- Devillepoix, H. A. R. et al. (2018). The Dingle Dell meteorite: A Halloween treat from the Main Belt. *MAPS* 53, 2212–2227. doi:10.1111/maps.13142
- Devillepoix, H. A. R. et al. (2019). Observation of metre-scale impactors by the Desert Fireball Network. *MNRAS* 483, 5166–5178. doi:10.1093/mnras/sty3442
- Devillepoix, H. A. R. et al. (2022). Trajectory, recovery, and orbital history of the Madura Cave meteorite. *MAPS* 57, 1328–1338. doi:10.1111/maps.13820. Data: doi:10.5281/zenodo.5763497
- Egal, A. et al. (2025). Catastrophic disruption of asteroid 2023 CX1 and implications for planetary defence. *Nature Astronomy* 9, 1624–1637. doi:10.1038/s41550-025-02659-8 (arXiv:2509.12362). Data: doi:10.5281/zenodo.15328378
- Farnocchia, D. et al. (2016). The trajectory and atmospheric impact of asteroid 2014 AA. *Icarus* 274, 327–333. doi:10.1016/j.icarus.2016.02.056
- Farnocchia, D. et al. (2017). The impact trajectory of asteroid 2008 TC3. *Icarus* 294, 218–226. doi:10.1016/j.icarus.2017.03.007
- Gardiol, D. et al. (2021). Cavezzo, the first Italian meteorite recovered by the PRISMA fireball network. *MNRAS* 501, 1215–1227. doi:10.1093/mnras/staa3646
- Gianotto, F. et al. The fall of asteroid 2024 XA1 and the location of possible meteorites. *Icarus*, accepted. arXiv:2502.09712
- Goodrich, C. et al. (2017). Asteroid 2008 TC3 breakup and meteorite fractions. ACM 2017 abstract, NTRS 20170000498.
- Gritsevich, M. et al. (2016). Constraining the pre-atmospheric parameters of large meteoroids: Košice, a case study. *Astrophysics and Space Science Proceedings*, Springer, 153–183. doi:10.1007/978-3-319-46179-3_8
- Granvik, M. & Brown, P. G. (2018). Identification of meteorite source regions in the Solar System. *Icarus* 311, 271–287. doi:10.1016/j.icarus.2018.04.012
- Haack, H. et al. (2019). Ejby—A new H5/6 ordinary chondrite fall in Copenhagen, Denmark. *MAPS* 54, 1853–1869. doi:10.1111/maps.13344 (arXiv:2102.00715)
- Hamann, C. et al. (2024). Abstract on the Ribbeck strewn field and recovery. EPSC2024-979.
- Jenniskens, P. et al. (2009). The impact and recovery of asteroid 2008 TC3. *Nature* 458, 485–488. doi:10.1038/nature07920
- Jenniskens, P. et al. (2012). Radar-enabled recovery of the Sutter's Mill meteorite, a carbonaceous chondrite regolith breccia. *Science* 338, 1583–1587. doi:10.1126/science.1227163
- Jenniskens, P. et al. (2014). Fall, recovery, and characterization of the Novato L6 chondrite breccia. *MAPS* 49, 1388–1425. doi:10.1111/maps.12323
- Jenniskens, P. et al. (2019). The Creston, California, meteorite fall and the origin of L chondrites. *MAPS* 54, 699–720. doi:10.1111/maps.13235
- Jenniskens, P. et al. (2020). Orbit and origin of the LL7 chondrite Dishchii'bikoh (Arizona). *MAPS* 55, 535–557. doi:10.1111/maps.13452
- Jenniskens, P. et al. (2021). The impact and recovery of asteroid 2018 LA. *MAPS* 56, 844–893. doi:10.1111/maps.13653 (arXiv:2105.05997)
- Jenniskens, P. et al. (2026). Meteor over New York City: Brines in a primitive CM asteroid. *Science Advances* 12. doi:10.1126/sciadv.aea2105
- Kareta, T. et al. (2024). Telescope-to-fireball characterization of Earth impactor 2022 WJ1. *PSJ*. arXiv:2411.14595
- Kartashova, A. et al. (2020). Investigation of the Ozerki meteoroid parameters. *PSS* 193, 105034. doi:10.1016/j.pss.2020.105034
- King, A. J. et al. (2022). The Winchcombe meteorite, a unique and pristine witness from the outer solar system. *Science Advances* 8. doi:10.1126/sciadv.abq3925
- Kyrylenko, I. et al. (2023). The first instrumentally documented fall of an iron meteorite: Orbit and possible origin. *ApJ* 953, 20. doi:10.3847/1538-4357/acdc21
- McMullan, S. et al. (2024). The Winchcombe fireball—That lucky survivor. *MAPS* 59, 927–947. doi:10.1111/maps.13977 (arXiv:2303.12126). Data: doi:10.5281/zenodo.6685719
- Moilanen, J., Gritsevich, M. & Visuri, J. (2026). The first instrumentally documented fall of an iron meteorite: atmospheric trajectory and ground impact. arXiv:2602.15440 (submitted to *PSJ*). Data: doi:10.5281/zenodo.21526146
- Moscati, A. et al. (2026). From orbit to ground: pre-impact meteorite strewn field predictions for imminent impactors and meteorite recovery. arXiv:2609.01722. Outputs: doi:10.5281/zenodo.18803957
- Oberst, J. et al. (2004). The multiple meteorite fall of Neuschwanstein: Circumstances of the event and meteorite search campaigns. *MAPS* 39, 1627–1641. doi:10.1111/j.1945-5100.2004.tb00062.x
- Peña-Asensio, E. et al. (2022). Orbital characterization of superbolides observed from space. *AJ* 164, 76. doi:10.3847/1538-3881/ac75d2
- Popova, O. P. et al. (2013). Chelyabinsk airburst, damage assessment, meteorite recovery, and characterization. *Science* 342, 1069–1073. doi:10.1126/science.1242642
- Russell, S. S. et al. (2023). Recovery and curation of the Winchcombe (CM2) meteorite. *MAPS* 59, 973–987. doi:10.1111/maps.13956
- Sansom, E. K. et al. (2020). Murrili meteorite's fall and recovery from Kati Thanda. *MAPS* 55, 2157–2168. doi:10.1111/maps.13566 (arXiv:2006.07151)
- Shaddad, M. H. et al. (2010). The recovery of asteroid 2008 TC3. *MAPS* 45, 1557–1589. doi:10.1111/j.1945-5100.2010.01116.x
- Shober, P. M. et al. (2022). Arpu Kuilpu: An H5 from the outer main belt. *MAPS* 57, 1146–1157. doi:10.1111/maps.13813. Data: doi:10.5281/zenodo.5775303
- Shober, P. (2025). 46 instrumentally observed meteorite falls and 535 possible meteorite dropping fireballs. Zenodo, doi:10.5281/zenodo.15556459 (embargoed when checked)
- Shrbený, L. et al. (2022). Analysis of the daylight fireball of July 15, 2021, leading to a meteorite fall and find near Antonin, Poland. *MAPS* 57, 2108–2126. doi:10.1111/maps.13929
- Spurný, P., Oberst, J. & Heinlein, D. (2003). Photographic observations of Neuschwanstein, a second meteorite from the orbit of the Příbram chondrite. *Nature* 423, 151–153. doi:10.1038/nature01592
- Spurný, P. et al. (2014). Reanalysis of the Benešov bolide and recovery of polymict breccia meteorites. *A&A* 570, A39. doi:10.1051/0004-6361/201424308
- Spurný, P. et al. (2017). Atmospheric trajectory and heliocentric orbit of the Ejby meteorite fall in Denmark on February 6, 2016. *PSS* 143, 192–198. doi:10.1016/j.pss.2016.11.010
- Spurný, P., Borovička, J. & Shrbený, L. (2020). The Žďár nad Sázavou meteorite fall: Fireball trajectory, photometry, dynamics, fragmentation, orbit, and meteorite recovery. *MAPS* 55, 376–401. doi:10.1111/maps.13444 (arXiv:1912.11784)
- Spurný, P. et al. (2024). Atmospheric entry and fragmentation of the small asteroid 2024 BX1. *A&A* 686, A67. doi:10.1051/0004-6361/202449735
- Spurný, P. & Borovička, J. (2025). Abstract 5212, 87th Annual Meeting of the Meteoritical Society.
- Tagliaferri, E. et al. (1994). Detection of meteoroid impacts by optical sensors. In *Hazards due to Comets and Asteroids*, Univ. Arizona Press.
- Tosi, A. et al. (2023). The Santa Filomena meteorite shower. *MAPS* 58, 621–642. doi:10.1111/maps.13976
- Tóth, J. et al. (2015). The Košice meteorite fall: Recovery and strewn field. *MAPS* 50, 853–863. doi:10.1111/maps.12447
- Towner, M. C. et al. (2022). Dark-flight estimates of meteorite fall positions: Issues and a case study using the Murrili meteorite fall. *PSJ* 3, 44. doi:10.3847/PSJ/ac3df5
- Trigo-Rodríguez, J. M. et al. (2015). Orbit and dynamic origin of the recently recovered Annama's H5 chondrite. *MNRAS* 449, 2119–2127. doi:10.1093/mnras/stv378
- Unsalan, O. et al. (2019). The Sariçiçek howardite fall in Turkey. *MAPS* 54, 953–1008. doi:10.1111/maps.13258
- Vida, D. et al. (2020). Estimating trajectories of meteors: an observational Monte Carlo approach – I. Theory. *MNRAS* 491, 2688–2705. doi:10.1093/mnras/stz3160
- Vida, D. et al. (2021). The Global Meteor Network – Methodology and first results. *MNRAS* 506, 5046–5074. doi:10.1093/mnras/stab2008
- Vida, D. et al. (submitted 2026). Atmospheric entry, fragmentation, and recovery of the Novo Mesto L5 chondrite. *MAPS*. Data: doi:10.5281/zenodo.23194261
- Zappatini, A. et al. (2026). Al-Khadhaf: The first camera-observed (H5–6) meteorite fall from Oman. *MAPS*. doi:10.1111/maps.70110. Data: doi:10.5281/zenodo.18181404

**Web resources**: meteoriteorbits.info; Meteoritical Bulletin Database (lpi.usra.edu/meteor); CNEOS fireball API (ssd-api.jpl.nasa.gov/doc/fireball.html); JPL SBDB and Horizons APIs (ssd-api.jpl.nasa.gov, ssd.jpl.nasa.gov/api/horizons.api); ESA NEOCC past impactors (neo.ssa.esa.int/past-impactors); WMPL (github.com/wmpg/WesternMeteorPyLib); DFN code (github.com/desertfireballnetwork); GMN data (globalmeteornetwork.org/data).
