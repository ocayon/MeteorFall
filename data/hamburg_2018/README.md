# Hamburg (2018) data

| File | Content | Source |
|---|---|---|
| `recovered_meteorites.csv` | The 26 documented recoveries: date, coordinates, mass (finder names omitted) | Brown et al. (2019), *MAPS* 54, 2027–2045, Table 4, doi:10.1111/maps.13368 |
| `gfs_wind_subset_20180117.npz` | GFS 0.5° analyses at 00 and 06 UT around the fall (the thesis wind) | NOAA NCEP GFS |
| `era5_wind_subset_20180117.npz`, `era5_wind_subset_20180117_0203.npz` | ERA5 pressure-level fields, 01–02 and 02–03 UT | ERA5 via ARCO-ERA5 ([docs/wind.md](../../docs/wind.md)) |
| `era5_surface_20180117.npz`, `era5_surface_20180117_0203.npz` | ERA5 surface pressure, ground geopotential, 10 m and 100 m wind | ERA5 via ARCO-ERA5 |
| `terrain.npz` | Ground heights above the WGS84 ellipsoid, 42.30–42.55° N, 84.00–83.60° W, 0.001° grid | AWS Terrain Tiles + EGM96 geoid height ([docs/terrain.md](../../docs/terrain.md)) |
| `matlab_reference/`, `thesis_baseline_runs.npz` | Outputs of the thesis MATLAB code, for the reproduction | The 2020 thesis |

**Heights.** `case.json` takes the trajectory (Table 2) and the flare heights of Brown et al. (2019) as above the EGM96 geoid, and adds the geoid height N (−34.7 m at the start, −34.3 m at the end) to put them above the WGS84 ellipsoid, as the model and the terrain are. The datum is inferred, not certain. Table 2 says "referenced to the WGS84 geoid", and EGM96 is the geoid of WGS84. The trajectory was solved with the Monte Carlo line-of-sight method of Vida et al. (WMPL), which gives heights above the EGM96 geoid since May 2019. Before that, WMPL took the station heights as ellipsoidal, so sea-level station heights also gave heights above sea level. The paper does not list its station heights. The flat ground of the thesis, 260 m above sea level, is 225.75 m above the ellipsoid. The thesis and its MATLAB outputs used the published heights unchanged.

**ERA5:** Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels / on single levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6 and doi:10.24381/cds.adbb2d47), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

**Terrain:** United States 3DEP (formerly NED) and global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution of the AWS Terrain Tiles.
