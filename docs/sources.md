# Data Sources and References

Everything MeteorFall reads comes from one of the sources below. Every number in a fall's `case.json` has a
`source` field that names its table, section or file, and each `data/<fall>/README.md` explains what came from
where and how it was converted. This page collects them in one place:

1. [Databases and services](#databases-and-services) that MeteorFall downloads or reads
2. [The five falls](#the-five-falls): papers and data records
3. [Method references](#method-references): the model, materials, wind, orbit
4. [Software](#software) MeteorFall builds on
5. [How to credit](#how-to-credit) a result made with MeteorFall
6. [Sources of the README figures](#sources-of-the-readme-figures)

## Databases and Services

| Source | What MeteorFall takes from it | Access in the code | Licence / terms | Credit |
|---|---|---|---|---|
| **ERA5** reanalysis (ECMWF, Copernicus Climate Change Service) | Wind profiles on pressure levels; surface pressure, ground geopotential, 10 m and 100 m wind | ARCO-ERA5 public cloud store ([google-research/arco-era5](https://github.com/google-research/arco-era5)), no account; Copernicus CDS API as fallback (`mf.fetch_era5`, [wind.md](wind.md)) | CC BY 4.0 | Hersbach et al. (2020), doi:[10.1002/qj.3803](https://doi.org/10.1002/qj.3803); data doi:[10.24381/cds.bd0915c6](https://doi.org/10.24381/cds.bd0915c6) and doi:[10.24381/cds.adbb2d47](https://doi.org/10.24381/cds.adbb2d47); Carver & Merose (2023) for ARCO-ERA5; Copernicus statement in each `data/<fall>/README.md` |
| **GFS** analyses (NOAA NCEP) | The thesis wind for Hamburg (`--wind gfs`) | Subset stored in `data/hamburg_2018/` | US Government work | NOAA NCEP |
| **Radiosondes**, University of Wyoming upper-air archive | Poprad-Ganovce sounding of the published Košice dark flight (`--wind sounding`) | Stored in `data/kosice_2010/` | Free to read; see [weather.uwyo.edu](https://weather.uwyo.edu/upperair/sounding.html) | University of Wyoming, Department of Atmospheric Science |
| **NRLMSISE-00** atmosphere | Air density and temperature along the flight | `pymsis`, with the CelesTrak space-weather file | `pymsis`: MIT | Picone et al. (2002); `pymsis` (Lucas et al.) |
| **AWS Terrain Tiles** (Tilezen / Mapzen; SRTM, GMTED2010, 3DEP, EU-DEM and others) | Ground heights under the strewn field | `mf.fetch_terrain` ([terrain.md](terrain.md)) | Per provider, see the attribution | Full attribution in [terrain.md](terrain.md#attribution) and in every `terrain.npz` |
| **EGM96 geoid** (GeographicLib GeoidEval) | Geoid height N: heights above sea level to the WGS84 ellipsoid | `meteorfall.terrain` | Public service | GeographicLib (C. F. F. Karney) |
| **JPL planetary ephemeris** DE440s (or any DE4xx in `$METEORFALL_SPK`) | The Earth's position and velocity for the orbit; the planets in the figures | `jplephem` / `astropy`, downloaded once | Public (NASA/JPL) | Park et al. (2021), *AJ* 161, 105 |
| **CNEOS fireball database** (NASA/JPL) | Fireballs for the screen: peak point, height, velocity, energy | [ssd-api.jpl.nasa.gov/fireball.api](https://ssd-api.jpl.nasa.gov/fireball.api) ([screening.md](screening.md)) | Public (NASA/JPL) | CNEOS, [cneos.jpl.nasa.gov/fireballs](https://cneos.jpl.nasa.gov/fireballs/) |
| **GOES GLM bolides** (NASA bolide site) | Independent detection, ground track and light curve of screened fireballs | [neo-bolide.ndc.nasa.gov](https://neo-bolide.ndc.nasa.gov) | Public (NASA) | NASA ATAP / GLM bolide team |
| **NEXRAD Level II** weather radar (NOAA) | Radar scans during the dark flight of screened fireballs | AWS Open Data bucket `unidata-nexrad-level2`; station list from NOAA NCEI | Public (NOAA) | NOAA National Weather Service, NCEI; Unidata |
| **Global Meteor Network** trajectory summaries | Camera trajectories: a case from one row (`import_wmpl.py --gmn-id`); search for screened fireballs | [globalmeteornetwork.org/data](https://globalmeteornetwork.org/data/traj_summary_data/) | CC BY 4.0 | Vida et al. (2020, 2021) |
| **UKMON** (UK Meteor Network) | Camera trajectories and WMPL reports of screened fireballs | [api.ukmeteors.co.uk](https://api.ukmeteors.co.uk) | CC BY 4.0 | UK Meteor Network |
| **WMPL trajectory reports** | A case from a report (`import_wmpl.py`) | Reader in `meteorfall.wmpl` | Reports belong to their authors | Vida et al. (2020), *MNRAS* 491, 2688; the report's authors |
| **Zenodo data records** | Fall data (below) and the Ådalen videos of the video test ([video.md](video.md)) | Copied subsets in `data/<fall>/`; `track_video.py --zenodo` | CC BY 4.0 (each record) | The record's citation, below |

## The Five Falls

The fall papers give the trajectory, fragmentation, orbit and finds that MeteorFall is compared against. Values
are transcribed as numbers only; no text, figures or tables are copied. Finder names are left out of the find
lists. `data/<fall>/README.md` says which table each value came from.

| Fall | Trajectory and orbit | Fragmentation or release points | Finds | Data licence |
|---|---|---|---|---|
| [Hamburg 2018](../data/hamburg_2018/README.md) | Brown et al. (2019), Table 2 | Flares of Brown et al. (2019); fragmentation calibrated here ([review.md](review.md)) | Brown et al. (2019), Table 4: 26 stones | Numbers from the paper |
| [Košice 2010](../data/kosice_2010/README.md) | Borovička et al. (2013), Tables 4, 7 | Borovička et al. (2013), Table 5: 8 events | Tóth et al. (2015), Table 1: 78 stones | Numbers from the papers |
| [Žďár nad Sázavou 2014](../data/zdar_nad_sazavou_2014/README.md) | Spurný et al. (2020), Tables 1–2 | Spurný et al. (2020), fragmentation model: 4 events | Spurný et al. (2020), Table 4: 3 stones | Numbers from the paper (arXiv preprint) |
| [Novo Mesto 2020](../data/novo_mesto_2020/README.md) | Vida et al. (2026), WMPL report in the data record | 4 release points of the data record | Data record, Table 2: 3 stones | CC BY 4.0 (Zenodo) |
| [Saint-Pierre-le-Viger 2023 (2023 CX1)](../data/saint_pierre_le_viger_2023/README.md) | Egal et al. (2025), Tables 1, 3 (orbit: JPL #13, telescopic) | 2 release points of the data record | Egal et al. (2025), Tables 9–10: 94 stones | CC BY 4.0 (arXiv v1 and Zenodo) |

**References of the falls**

- Brown, P. G. et al. (2019). The Hamburg meteorite fall: Fireball trajectory, orbit, and dynamics. *MAPS* 54, 2027–2045. doi:[10.1111/maps.13368](https://doi.org/10.1111/maps.13368)
- Borovička, J., Tóth, J., Igaz, A., et al. (2013). The Košice meteorite fall: Atmospheric trajectory, fragmentation, and orbit. *MAPS* 48, 1757–1779. doi:[10.1111/maps.12078](https://doi.org/10.1111/maps.12078)
- Tóth, J., Svoreň, J., Borovička, J., et al. (2015). The Košice meteorite fall: Recovery and strewn field. *MAPS* 50, 853–863. doi:[10.1111/maps.12447](https://doi.org/10.1111/maps.12447)
- Spurný, P., Borovička, J. & Shrbený, L. (2020). The Žďár nad Sázavou meteorite fall: Fireball trajectory, photometry, dynamics, fragmentation, orbit, and meteorite recovery. *MAPS* 55, 376–401. doi:[10.1111/maps.13444](https://doi.org/10.1111/maps.13444); arXiv:[1912.11784](https://arxiv.org/abs/1912.11784)
- Vida, D., Šegon, D., Šegon, M., et al. (submitted 2026). Atmospheric entry, fragmentation, and recovery of the Novo Mesto L5 chondrite. *MAPS*. Data: doi:[10.5281/zenodo.23194261](https://doi.org/10.5281/zenodo.23194261)
- Egal, A., Vida, D., Colas, F., et al. (2025). Catastrophic disruption of asteroid 2023 CX1 and implications for planetary defence. *Nature Astronomy* 9, 1624. doi:[10.1038/s41550-025-02659-8](https://doi.org/10.1038/s41550-025-02659-8); arXiv:[2509.12362](https://arxiv.org/abs/2509.12362)
- Egal, A. (2025). 2023 CX1 – Saint-Pierre-Le-Viger data. Zenodo, doi:[10.5281/zenodo.15328378](https://doi.org/10.5281/zenodo.15328378)
- Borovička, J. et al. (2022). Data on 824 fireballs observed by the digital cameras of the European Fireball Network in 2017–2018. I. *A&A* 667, A157. doi:[10.1051/0004-6361/202244184](https://doi.org/10.1051/0004-6361/202244184) (height datum of the Ondřejov papers)

Other falls with public data, and how they could be added, are in [validation_data.md](validation_data.md).

## Method References

The full lists are in each page; the main ones:

- **Flight and fragmentation:** Ceplecha (1987), *Bull. Astron. Inst. Czechosl.* 38, 222; Ceplecha & ReVelle (2005), *MAPS* 40, 35; Passey & Melosh (1980), *Icarus* 42; Laurence & Deiterding (2011), *JFM* 676; Artemieva & Shuvalov (1996, 2001) for the dispersion of fragment clouds ([model.md](model.md#references)).
- **Strengths and material:** Borovička, Spurný & Shrbený (2020), *AJ* 160, 42; Popova et al. (2011), *MAPS* 46, 1525; Ceplecha et al. (1998), *Space Sci. Rev.* 84, 327; Consolmagno, Britt & Macke (2008); Macke et al. (2010, 2011) ([materials.md](materials.md#references)).
- **Light curve:** luminous efficiency of Borovička et al. (2020), Eqs. 3–4; Ceplecha & ReVelle (2005) as an alternative ([novo_mesto.md](novo_mesto.md#light-curve)).
- **Dark flight:** Towner et al. (2022), *PSJ* 3, 44 ([materials.md](materials.md#references)).
- **Wind:** Hersbach et al. (2020, 2023); Carver & Merose (2023) ([wind.md](wind.md#references)).
- **Orbit and source region:** Ceplecha (1987), Sec. 11; Clark & Wiegert (2011); Granvik & Brown (2018); Granvik et al. (2018); Nesvorný et al. (2023); Deam et al. (2025) ([source_region.md](source_region.md#references)).
- **The model this code started from:** Cayon, O. (2020). *Numerical model of the trajectory of meteoroids.* Bachelor thesis, ESEIAAT, Universitat Politècnica de Catalunya ([model.md](model.md), [reproduction.md](reproduction.md)).

## Software

MeteorFall is written in Python on NumPy, SciPy, Numba and Matplotlib (BSD/PSF licences), `pymsis` (MIT),
`jplephem` (MIT) and Astropy (BSD-3). ERA5 access uses `xarray` (Apache-2.0), `zarr` (MIT) and `gcsfs` (BSD-3), or
`cdsapi` (Apache-2.0). It reads the output of WMPL (Vida et al. 2020, MIT) and compares against MetSim and the published
dark-flight endpoints (Vida et al. 2026; computed with the authors' own code, not part of WMPL) on Novo Mesto ([novo_mesto.md](novo_mesto.md)).

## How to Credit

When you use a result of MeteorFall, cite:

- this repository (`github.com/ocayon/MeteorFall`, with the commit or tag) and the thesis above;
- the papers and data records of the falls you use (table above);
- ERA5 and the terrain with their attributions (in `data/<fall>/README.md` and [terrain.md](terrain.md#attribution)),
  and GMN or UKMON if a trajectory came from them.

## Sources of the README Figures

- **Five strewn fields** (`docs/figures/readme_falls.png`, drawn by `scripts/readme_figures.py`): model stones from
  `results/<fall>/results.npz` (MeteorFall, ERA5, AWS Terrain Tiles); finds from the fall papers in the table above.
- **Approach animation** (`docs/figures/readme_approach.gif`): Hamburg 2018, from `results/hamburg_2018/figures/approach.gif`.
  Planets from JPL DE440s, the orbit and the stones from MeteorFall, the finds from Brown et al. (2019).
