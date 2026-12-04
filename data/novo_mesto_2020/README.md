# Novo Mesto (2020) data

Extracts from the supporting data of:

> Vida, D., Šegon, D., Šegon, M., et al. Atmospheric entry, fragmentation, and recovery of the Novo Mesto L5 chondrite. *Meteoritics & Planetary Science* (submitted 2026). Data: doi:[10.5281/zenodo.23194261](https://doi.org/10.5281/zenodo.23194261), version 1.0.

The data are released under the Creative Commons Attribution 4.0 International license (CC BY 4.0). The files here are unmodified copies or column subsets of files in that record. Cite the article and the record when using them.

| File | Source in the record | Content |
|---|---|---|
| `recovered_meteorites.csv` | `tables/main_table_02_...csv` (Table 2) | The three recovered stones: date, coordinates, mass. The finder column is omitted. |
| `wrf_wind_profile.txt` | `dark_flight/wrf_wind_profile.txt` | WRF wind profile at the luminous end point, in radiosonde text format. |
| `wmpl_common_release_endpoints.csv` | `dark_flight/common_release_endpoints.csv` | Published dark-flight endpoints (the authors' code, not part of WMPL) of spheres and cones of 1 g to 50 kg released at the common release point, with the 2.5–97.5 % range of 200 source-state clones. File names and checksums are dropped. |

The trajectory end points, speed and the dark-flight release points (`dark_flight/darkflight_config.ini`, `dark_flight/fragment_resolved_endpoints.csv`) are entered in `case.json`, each with its source. The record's heights are above the EGM96 geoid, as WMPL's; `case.json` adds the geoid height N (+46.4 to +46.8 m) to put them above the WGS84 ellipsoid, as the model and the terrain are.

`wmpl_report_20200228_093032.txt` is an unmodified copy of `trajectory/20200228_093032_report.txt` of the record: the WMPL trajectory solution. It is the test input of the WMPL reader (`src/meteorfall/wmpl.py`, `scripts/import_wmpl.py`).

`light_curve_station_scaled.csv` (`photometry/`), `metsim_fragmentation_events.csv` (`fragmentation_model/fragmentation_events.csv`), `metsim_fragmentation_entries.txt` (`fragmentation_model/metsim_fragmentation_entries.txt`, unmodified: MetSim's input, with the erosion and ablation coefficients and grain masses of each event) and `metsim_light_curve.csv` (a column subset of `fragmentation_model/metsim_simulation_results.csv`, every 4th row) are the inputs of the light-curve test (`scripts/studies/novo_mesto_light_curve.py`, [docs/novo_mesto.md](../../docs/novo_mesto.md#light-curve)).

`era5_wind_subset_20200228.npz` is not from that record: it is an ERA5 subset fetched with `mf.fetch_era5` for comparison ([docs/wind.md](../../docs/wind.md)). Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

`era5_surface_20200228.npz` (ERA5 near-surface fields, same attribution as above) and `terrain.npz` (ground heights above the WGS84 ellipsoid from the AWS Terrain Tiles plus the EGM96 geoid height, 45.68–45.92° N, 14.98–15.25° E) are also not from that record. Terrain: Europe terrain data produced using Copernicus data and information funded by the European Union - EU-DEM layers; global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey; see [docs/terrain.md](../../docs/terrain.md) for the full attribution.
