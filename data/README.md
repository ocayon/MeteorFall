# The Falls as a Dataset

Nine meteorite falls, each with a trajectory, published fragmentation or release points, and recovered
meteorites with their positions and masses. Each fall is one folder, as JSON and CSV, with the source of every
value. The files can be used without MeteorFall, for example to test another dark-flight model against the same
inputs and finds. The first five were used while MeteorFall was built; the last four were added after the model
was frozen (tag `freeze-2026-12`).

| Fall | Date (UTC) | Meteorite | Finds with positions | Fragmentation | Wind data | Main references | Licence of the data |
|---|---|---|---|---|---|---|---|
| [`hamburg_2018`](hamburg_2018/README.md) | 2018-01-17 01:08 | H4 | 26 (0.57 kg) | 3 events at the observed flare heights, calibrated here | ERA5, GFS | Brown et al. (2019) | Numbers from the paper |
| [`kosice_2010`](kosice_2010/README.md) | 2010-02-28 22:24 | H5 | 78 (4.3 kg) | 8 published events | ERA5, Poprad radiosonde | Borovička et al. (2013), Tóth et al. (2015) | Numbers from the papers |
| [`zdar_nad_sazavou_2014`](zdar_nad_sazavou_2014/README.md) | 2014-12-09 16:16 | L3.9 | 3 | 4 published events | ERA5 | Spurný et al. (2020) | Numbers from the paper |
| [`novo_mesto_2020`](novo_mesto_2020/README.md) | 2020-02-28 09:30 | L5 | 3 | 4 published release points; light curve | ERA5, WRF profile | Vida et al. (2026) and data record | CC BY 4.0 |
| [`saint_pierre_le_viger_2023`](saint_pierre_le_viger_2023/README.md) | 2023-02-13 02:59 | L5-6 (asteroid 2023 CX1) | 94 | 2 published release points | ERA5 | Egal et al. (2025) and data record | CC BY 4.0 |
| [`almahata_sitta_2008`](almahata_sitta_2008/README.md) | 2008-10-07 02:45 | Polymict ureilite (asteroid 2008 TC3) | 623 (9.3 kg) | 3 events at the published heights; trajectory from the asteroid's orbit | ERA5 | Shaddad et al. (2010), Farnocchia et al. (2017), Jenniskens et al. (2009) | Numbers from the papers |
| [`motopi_pan_2018`](motopi_pan_2018/README.md) | 2018-06-02 16:44 | Howardite (asteroid 2018 LA) | 23 (0.12 kg) | 1 flare at the observed height; stone share assumed | ERA5 | Jenniskens et al. (2021) | Numbers from the paper |
| [`winchcombe_2021`](winchcombe_2021/README.md) | 2021-02-28 21:54 | CM2 | 10 (0.60 kg) | 11 published events | ERA5 | McMullan et al. (2024) and data record, Russell et al. (2024) | CC BY 4.0 |
| [`murrili_2015`](murrili_2015/README.md) | 2015-11-27 10:43 | H5 | 1 (1.68 kg) | None: published single body | ERA5 | Sansom et al. (2020), Towner et al. (2022) | Numbers from the papers; Towner et al. CC BY 4.0 |

Full citations: [docs/sources.md](../docs/sources.md#the-falls). Cite the fall's papers and data records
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
