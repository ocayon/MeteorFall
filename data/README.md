# The Falls as a Dataset

Five meteorite falls, each with a camera trajectory, published fragmentation or release points, and recovered
meteorites with their positions and masses. Each fall is one folder, as JSON and CSV, with the source of every
value. The files can be used without MeteorFall, for example to test another dark-flight model against the same
inputs and finds.

| Fall | Date (UTC) | Meteorite | Finds with positions | Fragmentation | Wind data | Main references | Licence of the data |
|---|---|---|---|---|---|---|---|
| [`hamburg_2018`](hamburg_2018/README.md) | 2018-01-17 01:08 | H4 | 26 (0.57 kg) | 3 events at the observed flare heights, calibrated here | ERA5, GFS | Brown et al. (2019) | Numbers from the paper |
| [`kosice_2010`](kosice_2010/README.md) | 2010-02-28 22:24 | H5 | 78 (4.3 kg) | 8 published events | ERA5, Poprad radiosonde | Borovička et al. (2013), Tóth et al. (2015) | Numbers from the papers |
| [`zdar_nad_sazavou_2014`](zdar_nad_sazavou_2014/README.md) | 2014-12-09 16:16 | L3.9 | 3 | 4 published events | ERA5 | Spurný et al. (2020) | Numbers from the paper |
| [`novo_mesto_2020`](novo_mesto_2020/README.md) | 2020-02-28 09:30 | L5 | 3 | 4 published release points; light curve | ERA5, WRF profile | Vida et al. (2026) and data record | CC BY 4.0 |
| [`saint_pierre_le_viger_2023`](saint_pierre_le_viger_2023/README.md) | 2023-02-13 02:59 | L5-6 (asteroid 2023 CX1) | 94 | 2 published release points | ERA5 | Egal et al. (2025) and data record | CC BY 4.0 |

Full citations: [docs/sources.md](../docs/sources.md#the-five-falls). Cite the fall's papers and data records
when you use its folder. Finder names are left out of every list of finds.

## A Fall's Folder

| File | Content |
|---|---|
| `case.json` | The fall: trajectory and its uncertainties, published orbit, meteoroid and its fragmentation (or release points), wind times, material. Every block has a `source` |
| `recovered_meteorites.csv` | Finds: `date, lat_deg, lon_deg, mass_g, note`, with the source in the header comments |
| `era5_wind_subset_*.npz`, `era5_surface_*.npz` | ERA5 winds on pressure levels and near the surface, around the fall time |
| `terrain.npz` | Ground heights above the WGS84 ellipsoid (AWS Terrain Tiles + EGM96 geoid) |
| `README.md` | What came from where, conversions made (height datum, azimuth convention, units), open questions, attributions |
| Extras | Radiosonde or WRF profiles, WMPL reports, light curves, MetSim output, outputs of the thesis MATLAB code |

The keys of `case.json` are described in [docs/cases.md](../docs/cases.md#casejson).

**Conventions.** Heights are above the WGS84 ellipsoid. Where a paper gives them above the geoid (WMPL since
2019, the European Fireball Network), the geoid height has been added; each README says so. Azimuths are those of
the radiant, counted from north. Times are UTC.

## Also Here

- [`materials.json`](materials.json): bulk density, strengths, ablation coefficient, fragment shape and drag by
  meteorite class, each with its source ([docs/materials.md](../docs/materials.md)).
- Folders made by `scripts/import_wmpl.py` or `scripts/screen_fireballs.py --cases` for new fireballs; these use
  the same format.
