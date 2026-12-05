# Saint-Pierre-le-Viger (2023 CX1) data

Extracts from:

> Egal, A., Vida, D., Colas, F., et al. (2025). Catastrophic disruption of asteroid 2023 CX1 and implications for planetary defence. *Nature Astronomy* 9, 1624. doi:[10.1038/s41550-025-02659-8](https://doi.org/10.1038/s41550-025-02659-8). Preprint arXiv:[2509.12362](https://arxiv.org/abs/2509.12362) v1, CC BY 4.0.
>
> Egal, A. (2025). 2023 CX1 – Saint-Pierre-Le-Viger data. Zenodo, doi:[10.5281/zenodo.15328378](https://doi.org/10.5281/zenodo.15328378), CC BY 4.0.

The published article is paywalled. The main-text values here come from arXiv v1 (CC BY 4.0). The published Supplementary Information is free to download, and its find tables (Supplementary Tables 1–2) are identical to Tables 9–10 of arXiv v1. Whether the published Tables 1–4 differ from the preprint was not checked. Cite the article and the data record when using these data.

## What Came from Where

| Item | Source |
|---|---|
| `recovered_meteorites.csv` | arXiv Tables 9–10 (= Supplementary Tables 1–2): number, mass, latitude, longitude, date. Finder names omitted. |
| `observation` (begin, end, speed, epoch) | Table 3, pre-flare segment; first detection 02:59:13.22 UTC (Sect. 2.2). Heights above the WGS84 ellipsoid (Table 3 caption), so no geoid conversion. |
| `trajectory_uncertainty` | Table 3, beginning of the pre-flare segment: slope ± 0.010°, radiant azimuth ± 0.015°, speed ± 30 m/s |
| `reference_orbit` | Table 1, telescopic solution JPL #13 at 2022-12-14.0 TDB. Q and T_J computed here from a, e, i. The fireball-only and combined (JPL #14) solutions are listed in its `source`. |
| `dark_flight_release` | `Dark_flight.zip` of the data record: the dark-flight inputs `Shape_model_Flare_vs_Endpoint/df_end_*/2023CX1_df_params.txt` (end of the luminous flight, 19.4 km, 3.5 km/s, 10 g–10 kg) and `df_frag_27.7km_*/2023CX1_df_params.txt` (main flare, 27.7 km, 12.5 km/s, 1–500 g), with their Monte Carlo sigmas. The files' heights come from `wmpl.Utils.SampleTrajectoryPositions` (a comment in the files says so), which gives heights above the EGM96 geoid; their ground (`end_ht` 0.1 km) is above sea level too. `case.json` adds the geoid height N (+45.1 m): 19.472 and 27.772 km above the ellipsoid |
| `light_curve.csv` | `Fireball_photometry.zip` of the data record (`Fireball_Light_Curve.txt`): absolute magnitudes of five video cameras and three radiometers, with time, length and height. Column subset; the camera names (some are people's names) are omitted. The lengths and heights come from the record's velocity fit (the file says so), on the trajectory of Table 3, so they are taken as above the WGS84 ellipsoid. Paris-Botzaris camera 20 saturates at about −12 mag below 38 km |
| Stone ablation coefficient | Sect. 4.4: 0.005 kg/MJ = 5e-9 s²/m² for the fragments |
| `material` | Sects. 1, 2.1.3, 2.4, 4.9, Table 2 |
| `terrain.npz` | Not from the record (see below) |
| `era5_*.npz` | Not from the record (see below) |

### Conventions checked

- The azimuth in Table 3 (281.400° at the beginning) is the radiant azimuth from north: the fireball flew east-south-east. The dark-flight files give `az` as "Azimuth of radiant (opposite of direction of movement)", which is the same convention.
- In the dark-flight files, `lon_cos_corr` and `az_cos_corr` say that a factor 1/cos(lat) applies to `lon_sigma` and 1/cos(alt) to `az_sigma`. The case enters the scaled sigmas (0.00774° and 0.1516° at the end point; 0.00310° and 0.3035° at the flare), because MeteorFall perturbs the coordinates directly.
- The release epochs are the files' `ref_time` (02:59:13.797314 UTC) plus `ref_time_ds`.

## Choices and Open Questions

- **Two trajectory segments.** The direction changed by about 0.8° at the flare, so Table 3 gives two straight segments. `observation` holds the pre-flare segment, which carries the radiant and the entry speed. Its end (29.4 km, 0.683° E) is therefore the first fragmentation, not the end of the luminous flight (18.9 km, 0.806° E). The strewn field does not use this chord: it comes from the release points.
- **Radiant.** The published trajectory bends under gravity (slope 49.098° at the beginning, 48.725° at the end), so the straight chord between its two points is 0.1° off the published apparent radiant (128.286°, 41.505°). `observation.radiant` puts the trajectory on the published radiant; the model's geocentric radiant is then 117.226°, 34.810° (published 117.25 ± 0.07°, 34.81 ± 0.05°).
- **Terrain box.** `scripts/analyse.py` fetches the terrain around `observation.end` and 25 km of track before it. With the pre-flare end this would stop at 0.79° E, short of most finds, so the terrain was fetched beforehand over 49.72–49.90° N, 0.60–1.00° E with `mf.fetch_terrain` (EGM96 geoid height +45.12 m at 49.82° N, 0.80° E). The northern edge reaches the Channel coast; the lowest cells (22 m above the ellipsoid) are offshore.
- **Release points vs Table 3.** The end-point release (19.472 km above the ellipsoid, radiant azimuth 282.33°, elevation 48.71°) lies about 155 m lower than the post-flare segment of Table 3 at the same longitude, and 1° from its azimuth (283.34 ± 0.12°). The dark flights were evidently run on a different trajectory fit. The case keeps the files' values, because those are the published dark-flight inputs.
- **Stone density.** The dark-flight files use 3500 kg/m³; the stones measure 3300 kg/m³ (photogrammetry 3353 ± 80, laser scans 3294 ± 2). The case keeps 3500 to reproduce the published runs. The difference is a 4% change of K, small next to the drag factor of 1–2.
- **No fragmentation model.** The paper gives the flare heights (29.4 and 28.1 km, fragment F at 34.6 km), the pressure at the peak (4 MPa), the mass before the flare (630 kg) and the initial masses of nine video fragments (Table 4, 8.9 kg in all). It does not split the mass lost to dust between the two flare peaks, and it publishes no list of mass losses per event. The case therefore has no `meteoroid` block, and the events of the light-curve model would need the authors' fit. The ΓA (0.7) and σ values of Sect. 4.4 are noted here for that purpose: K = 0.7 × 3300^(−2/3) = 0.00316 m² kg^(−2/3), σ = 3e-9 s²/m² before the flare, 5e-9 for fragments and 15e-9 for fragment A.
- **Video fragments A–I.** `Individual_Fragments_from_La_Fresnaye_video/dynamics_fragment-*.txt` hold length and height against time for each fragment, per camera. The files name the camera owners, so they were not copied. They hold no release state (position, speed, direction) that could be entered without a new trajectory fit. Their predicted landing points and masses are in `Fragments_Deviation_5deg_Main_Flare/strewn-field.txt` of the record (for example fragment A, 1547 g, at 49.7917° N, 0.8789° E; it has not been found).
- **Wind.** There is no radiosonde-format profile in the record. The shape-model runs used a WRF profile (CSV, `vertical_profile_wrfout_d04_..._02_59_16.000_49.78952_0.80043.csv`, wind direction counted as the direction the wind comes from: 158° pairs with east −2.4 m/s, north +6.0 m/s). `wind.txt` has pressure, height, temperature, "azimuth" and speed, without a stated convention or model. The paper's video-fragment dark flights used ALADIN at 03:00 UTC, which is not in the record. MeteorFall reads only University of Wyoming text soundings, so the case uses ERA5 at the fall time. In a one-off check (300 runs, the WRF east/north/up components read into a `WindProfile` from a scratch script), the WRF profile and ERA5 gave almost the same field: 68% and 66% of the finds covered, median log10(found/model) −0.19 and −0.24.
- **Finds.**
  - **Imported:** 94 of the 100 rows, 1416 g.
  - **Excluded, wrong latitude:** SI #8 (22.18 g) has its latitude printed as 49.026883° N, about 90 km south of the field. It is probably a typo, but it is not corrected here.
  - **Excluded, no mass:** SI #94–98 have no published mass ("-.-").
  - **Shared coordinates:** several rows share exact coordinates. SI #1, #26 and #47 (490 g, 5.12 g, 1.51 g, three dates) share 49.796198° N, 0.859827° E. The "Unknown" stones of Table 9 (#15, #23, #27, #33, #39) share coordinates with stones of Table 10 (#52, #95, #94, #85), and so do #64/#72 and #77/#93. Some of these may be one stone listed twice or with a placeholder position. All are kept and flagged in the `note` column.
  - **Total mass:** the tables add up to 1438 g; the text says 1.34 kg. Duplicates would explain part of the difference.
- **Dates of the finds.** Only 27 rows have a published date; the others have an empty date, shown as "not published" in the report.

## ERA5 and Terrain

`era5_wind_subset_20230213T02.npz` and `era5_surface_20230213T02.npz` were fetched by `scripts/analyse.py` (ARCO-ERA5). Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels / on single levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6 and doi:10.24381/cds.adbb2d47), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

`terrain.npz`: ground heights above the WGS84 ellipsoid, 49.72–49.90° N, 0.60–1.00° E, 0.001° grid, from the AWS Terrain Tiles plus the EGM96 geoid height. Europe terrain data produced using Copernicus data and information funded by the European Union - EU-DEM layers; global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution.
