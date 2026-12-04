# Žďár nad Sázavou (2014) data

Values transcribed from:

> Spurný, P., Borovička, J. & Shrbený, L. (2020). The Žďár nad Sázavou meteorite fall: Fireball trajectory, photometry, dynamics, fragmentation, orbit, and meteorite recovery. *Meteoritics & Planetary Science* 55, 376–401. doi:[10.1111/maps.13444](https://doi.org/10.1111/maps.13444).

The version read is the free preprint [arXiv:1912.11784](https://arxiv.org/abs/1912.11784) (arXiv non-exclusive distribution licence). The journal version and its online supplement (`Supplementary_data.xlsx`: station coordinates, length against time, photometry; `FigureS1.jpg`) are on Wiley and were not read: Wiley refuses automated downloads. Only numbers (facts) are taken from the paper, and no text, figures or tables are copied. Cite the article when using them.

| File / block | Source in the paper | Content |
|---|---|---|
| `case.json` → `observation` | Table 1, Table 2, Table 3 | Beginning of the main trajectory (98.062 km) and end of the surviving fragment (24.710 km); time of the beginning, 16:16:45.6 UT (Table 3; the light curve's time scale starts at 16:16:46 and the beginning is at −0.4 s); entry speed 21.89 ± 0.02 km/s (Table 2) |
| `observation.radiant` | Table 2 | Apparent radiant (J2000.0) 64.997°, 30.406°, valid at the beginning. The trajectory is put on it through the end point; the chord between the two points of Table 1 is 0.15° off it (gravity bending and the turn at the break-up), and with the chord the inclination came out 0.10° (11σ) too high |
| `trajectory_uncertainty` | Tables 1, 2 | Formal one-sigma of the main straight-line solution (0.004°) and of the speed (0.02 km/s) |
| `reference_orbit` | Table 2 | a, e, q, Q, i, ω, Ω with one-sigma (J2000.0). T_J = 3.42 from the text, without an error, is not entered |
| `meteoroid` | Section "Fragmentation model", Table 3, Figs. 16–17 | Entry mass 150 kg, Γ·A, density, ablation coefficient; the four fragmentation events at 74, 40.2, 36.8 and 34.2 km and the masses around them, mapped onto meteorfall's event model (below) |
| `material` | Sections "Search for meteorites", "Conclusions" | L3.9, S2, W0 (classification by Kalasová et al. 2020, as quoted); 150 ± 20 kg, about 45 cm |
| `wind.times_utc` | Section "Expected meteorite distribution" | Fall time; why the time matters (wind change between 12 and 0 UT) |
| `recovered_meteorites.csv` | Table 4 | Three finds: date, coordinates, mass. The finder column is omitted. |

**Height datum.** Table 1 gives the coordinates "in the WGS84 system" but does not say what the heights are measured from. The European Fireball Network computes heights above the geoid (Borovička et al. 2022, *A&A* 667, A157, Sect. 3.3.2, describing the same reduction software). The EGM96 geoid height (`meteorfall.terrain.geoid_height_egm96`: +42.84 m at the beginning, +45.78 m at the end, +44 to +45 m at the event heights) was therefore added to every height.

**Azimuths.** The azimuths of Table 1 are counted from the south through the west: 252.833° at the beginning is a radiant azimuth of 72.833° from north, so the fireball flew towards the WSW. `case.json` needs only the start and end points. The radiant azimuth and zenith distance at all four points of Table 1 are kept in `observation.geometry_note`.

**Fragmentation mapping.** The paper's semi-empirical model follows many fragments in parallel: three regular fragments of 36, 21 and 20 kg and five eroding fragments of 70 kg in total, all from the break-up at 74 km under 0.016 MPa. Fragments 1 and 2 disintegrate at 40.2 km. Fragment 3 breaks at 37.3–36.8 km, leaving the 3.5 kg body that was seen on the photographs, and that body loses 2.0 → 1.5 kg at 34.2 km and ends with 1.3 kg. meteorfall has one main body whose shed fragments never break again. Here the main body is the line of descent of the surviving fragment, and from 74 to 40.2 km it stands for fragments 1–3 together. The eroding fragments become dust. At 40.2 km, 57/77 of the main body leaves it. At 36.8 km the main body is reduced to about 3.5 kg, and at 34.2 km it loses 25 %. The paper gives the total stone mass only as an upper limit (13 kg, with ~250 stones of 10–200 g and ~3000 of 1–10 g), for all late events together. The shed-fragment fractions are therefore set so that 100 fragments per event, on meteorfall's power law, span about 1 g to 0.2 kg: the paper's range, with the second-largest predicted meteorite at 100–200 g. The split of each event's loss between dust and stones is a choice, stated in each event's `source`. In calm air this model reproduces the published times and pressures of the events and the end state: 4.9 km/s and 1.0 kg at 24.75 km, against 4.8 km/s and 1.3 kg in the paper. It does so with Γ·A = 0.7, the paper's value for fragments in denser air. The variant `gamma_a_0.8` uses the paper's upper value, Γ·A = 0.8.

**Not used.** Fig. 21 is the paper's composite wind profile: aircraft winds at 4–13 km, the ALADIN forecast for 16 UT and the Prague 12 UT radiosonde above 27 km. It exists only as a plot, and its direction trace folds back on itself between 4 and 13 km, so it could not be digitised reliably; ERA5 is the wind instead. The predicted strewn field of Figs. 22–23 is not entered either: the 1.3 kg main mass near 49.465° N, 15.79° E, read from the plot, is quoted only for comparison.

**Open questions**

- The height datum is inferred from the network's methods paper, not stated in this paper. A 45 m offset matters little here.
- Table 4 gives 39.25 g for M2 (41.1 g at recovery, before drying; the text says 39.3 g). 39.25 g is used.
- The supplement's length-against-time data (682 points) would allow fitting K and σ of the main body directly; it could not be downloaded.
- Ablation coefficient: meteorfall has one value for all bodies; the paper used 0.001 s²/km² above 74 km and for the final fragment, and 0.005 s²/km² otherwise. 0.005 is used.

`era5_wind_subset_20141209T16.npz` and `era5_surface_20141209T16.npz` are not from the paper: they are ERA5 subsets fetched by `scripts/analyse.py` ([docs/wind.md](../../docs/wind.md)). Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels / on single levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6 and doi:10.24381/cds.adbb2d47), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

`terrain.npz` covers 49.40–49.62° N, 15.65–16.35° E on a 0.001° grid: ground heights above the WGS84 ellipsoid from the AWS Terrain Tiles plus the EGM96 geoid height (+45.78 m). It was fetched with `mf.fetch_terrain` over a box wider than the automatic one, so that it includes the published main-mass area about 14 km beyond the end point. Terrain: Europe terrain data produced using Copernicus data and information funded by the European Union - EU-DEM layers; global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution.
