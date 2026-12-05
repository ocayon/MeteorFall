# Almahata Sitta (2008 TC3) data

Values transcribed from:

> Shaddad, M. H., Jenniskens, P., Numan, D., et al. (2010). The recovery of asteroid 2008 TC3. *Meteoritics & Planetary Science* 45, 1557–1589. doi:[10.1111/j.1945-5100.2010.01116.x](https://doi.org/10.1111/j.1945-5100.2010.01116.x).

> Farnocchia, D., Jenniskens, P., Robertson, D. K., Chesley, S. R., Dimare, L., Chodas, P. W. (2017). The impact trajectory of asteroid 2008 TC3. *Icarus* 294, 218–226. doi:[10.1016/j.icarus.2017.03.007](https://doi.org/10.1016/j.icarus.2017.03.007). Accepted manuscript on NASA NTRS ([20190000232](https://ntrs.nasa.gov/citations/20190000232)).

> Jenniskens, P., Shaddad, M. H., Numan, D., et al. (2009). The impact and recovery of asteroid 2008 TC3. *Nature* 458, 485–488. doi:[10.1038/nature07920](https://doi.org/10.1038/nature07920).

Shaddad et al. (2010) is © The Meteoritical Society and not open access; the user supplied a PDF, which is not part of this folder. Only numbers (facts) are taken from it; no text, figures or tables are copied as such. Cite the three papers when using these data.

## What Came from Where

| File / block | Source | Content |
|---|---|---|
| `recovered_meteorites.csv` | Shaddad et al. (2010), Table 2 (December 2008 searches) and Table 3 (2009 searches) | UOK number, mass, latitude and longitude (WGS84) and the date heading of each find. Finder names are omitted, as are elevation, density, class, type and notes. 623 of the 704 rows (9.25 kg of 10.57 kg); see below |
| `observation` (start, epoch, speed) | Farnocchia et al. (2017), Tables 2 and 3 | Drag-free trajectory of JPL solution 18 at 100 km: 02:45:30.32 UTC, 21.0871° N, 30.5380° E, 12.380399 km/s relative to the ground. Heights above the WGS84 ellipsoid (Sect. 3), so no geoid conversion |
| `observation.radiant` | Farnocchia et al. (2017), Table 2 | Azimuth 281.0968° (from north), elevation 20.8332°, seen from the 100 km point |
| `observation.end` | Computed here | The point at 30 km on the straight line from the 100 km point along that radiant (see below) |
| `trajectory_uncertainty` | Farnocchia et al. (2017), Table 2 | Formal 1σ of JPL solution 18: elevation 0.0034°, azimuth 0.0017°, speed 0.057 m/s |
| `reference_orbit` | JPL Horizons (solution JPL#18), 2008-09-07.0 TDB; sigmas from JPL SBDB | Pre-encounter osculating elements (see below) |
| `meteoroid` | Jenniskens et al. (2009); Popova et al. (2011) through `data/materials.json`; Jenniskens et al. (2022), abstract; Shaddad et al. (2010), abstract | Entry mass 83 ± 25 t, density 2300 kg/m³, three events at 44, 37.5 and 33 km; stone fractions assumed (below) |
| `material` | Jenniskens et al. (2009); Shaddad et al. (2010) | Anomalous polymict ureilite with 20–30 % chondrites by mass; densities |
| `era5_*.npz`, `terrain.npz` | Fetched by `scripts/analyse.py` | See the last section |

## Choices and Open Questions

- **No fireball trajectory.** No ground camera recorded the fireball. The trajectory is the asteroid's approach path computed from 883 telescopic observations without the atmosphere (Farnocchia et al. 2017). Its formal errors (an impact ellipse of 0.46 × 0.05 km at 100 km) are far smaller than any fireball's, so the Monte Carlo spread comes from the fragmentation, the stones' shapes and the wind, not from the trajectory.
- **End point computed.** MeteorFall keeps the end point fixed, puts the start on the radiant line through it, and then integrates the flight from the start with gravity. Using the 30 km point of Table 3 as the end counted the curvature of the path twice: the start moved 2.6 km up-range and the flight ran 2.9 km up-range of Table 3 at the event heights. The case therefore uses the point at 30 km on the straight line from the published 100 km point along the published radiant (20.74629° N, 32.33400° E). The start is then the published 100 km point, and in calm air the integrated flight passes within 40 m of Table 3 at 44, 37.5 and 33 km. Shaddad et al. (2010, Table 1) print the path of the earlier solution JPL 15, within 1.6 km of solution 18.
- **Fragmentation events at published heights.** 44 km: the middle of the start of the break-up at 46–42 km under 0.2–0.3 MPa (Jenniskens et al. 2009). 37.5 km: the brightest flash seen by Meteosat 8 (37.5 ± 1.0 km), the catastrophic disruption at about 1 MPa. 33 km, terminal: the final light pulse, the last infrared light (≥ 32.7 km) and no dust below 33 km (Jenniskens et al. 2009); the collapse at 33 km of Jenniskens et al. (2022). The event heights are drawn ±1 km per run (the Meteosat height error). The model meets 0.37, 0.89 and 1.6 MPa at these heights in calm air.
- **Stone fractions: an assumption.** No paper gives the mass of stones per event. Following the abstract of Jenniskens et al. (2022) (early fragments moved into the wake of the body; the stones of the 33 km collapse were larger and spread wider), stones are shed at the first and the last event, 40 at each, on the default power law (s = 1). Their mass is set so that each event gives about half of the total fallen mass of 39 ± 6 kg that Shaddad et al. (2010) estimated from the mass found per km of track. This total comes from the finds, but only as one number; nothing was adjusted to the positions of the finds. In calm air the model puts 19–32 kg on the ground per run, with the largest stone 3–9 kg; the largest find is 379 g. The dust fractions of the first two events (0.2–0.5 and 0.90–0.97) are assumptions too.
- **Jenniskens et al. (2022) read after the run.** The case was built from the abstract of the fragmentation paper (*MAPS* 57, 1641–1664, doi:10.1111/maps.13892, CC BY 4.0), because the publisher's site refused scripted downloads; the `case.json` notes say "abstract" for that reason. The full paper, read afterwards, gives no stone fraction or dynamic pressure per event, and its light-curve maxima (Table 4: 44, 35.5–37 and 33 km) confirm the event heights, so the inputs are unchanged. Its attribution of the small stones to the 37/42 km flares and of the large ones to the 33 km collapse is inferred from the finds (Fig. 11) and is not used. Its explanation of the mass sorting, small fragments carried in the wake until the collapse, is discussed in docs/almahata_sitta.md.
- **Density.** 2300 kg/m³, the density Jenniskens et al. (2009) assumed for the 83 t and the meteorite density quoted from Popova et al. (2011) in `data/materials.json`. The ureilite class default (3210 kg/m³, other ureilites) is not used. Shaddad et al. (2010) measured 1.5–3.4 g/cm³ on the stones, most ureilites near 2.8 g/cm³.
- **Reference orbit.** JPL SBDB gives the elements at 2008-10-07.0 TDB, 2.8 h before impact, when the Earth's attraction has already changed them (a = 1.308 AU there, 1.265 AU a month earlier). The case compares with the Horizons elements at 2008-09-07.0 TDB (docs/validation_data.md). Between 2008-08-08 and 2008-09-07 these still drift by 0.0075° in Ω and 0.016° in ω. Only the SBDB epoch has sigmas; they are formal and tiny (Ω ± 1.5e-6°), so offsets are given in degrees and AU as well as in sigmas.
- **Wind.** ERA5 at the fall time. Shaddad et al. (2010, Fig. 4, Tables 5–6) compare the Aswan radiosonde (350 km north, 00 UTC), the UK Met Office model (12 UTC) and ECMWF (00 UTC). To explain the strewn field 1.8 km south of the path they needed a stronger southward wind below 5 km than the models give; that adjusted profile is not used.

## Finds

Shaddad et al. (2010) list 704 finds: 55 in Table 2 (December 2008) and 649 in Table 3 (February–March and December 2009), 10.57 kg in all (the paper: "over 600", 10.7 kg). The text calls the number of the later finds approximate, "as some finds were only the size of a grain of sand, and some doubtful finds may turn out to not be meteorites".

- **Imported:** 623 rows, 9.25 kg, 567 of them of 1 g or more (the ones the comparison uses).
- **No position (27):** UOK 17–22 (28–29 December 2008: the paper says those positions were in error and prints none), 40, 47, 48, 52, 53, 54, 226, 262, S195a, S500, S501, A500–A502, 1079, 1098, 2005a, 2015a, 2015b, 2021a, 2048.
- **No mass (37):** 56, S51, S71, S74, S83, S114, S115, 182, 191, 233, 244, S157, S160, S163, S172, S174, S177, S182, S196, A121, A122, A136, A138, 604, 1002, 1013, 1014, 1015, 633A, 677A, 708A, 714, A85, A104, A105, A108, A114.
- **Marked "Doubtful" in the notes (14):** 64 ("doubtful (terrestrial)"), 609, 612, 1055, 1081, 1085, 623, 627, 637, 652, 659, 668, A92, A111.
- **Other notes:** 33 ("Unrelated to A.S.?"), 55 ("Uncertain location", found between searches), S75 ("Position wrong?"; S74 has the same note and no mass).
- **Shared coordinates:** 58 imported rows share their position with another (several pieces of one stone or a cluster, for example UOK 209, 209a, 209b). All are kept and flagged in `note`.
- **Survey flag:** 34 rows come from the cross-track "1 g survey" of December 2009 and are flagged in `note`.
- **Dates:** the date heading of each row in the tables. UOK 55 has none.
- **Elevations** are not imported; one row (UOK 72, 842 m) is evidently a misprint among values of 450–520 m.

Goodrich et al. (2017, NTRS 20170000498) count about 660 finds in the University of Khartoum collection, all with fall coordinates; a later list was not found. Moscati et al. (2026) also used the finds of Shaddad et al. (2010).

## ERA5 and Terrain

`era5_wind_subset_20081007T02.npz` and `era5_surface_20081007T02.npz` were fetched by `scripts/analyse.py` (ARCO-ERA5). Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels / on single levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6 and doi:10.24381/cds.adbb2d47), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

`terrain.npz`: ground heights above the WGS84 ellipsoid over 20.609–20.863° N, 32.021–32.605° E (the default box of `scripts/analyse.py`, which covers the finds), from the AWS Terrain Tiles plus the EGM96 geoid height (+10.15 m). Global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution.
