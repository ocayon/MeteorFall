# Terrain

## Overview

Stones land where their path meets the ground. The thesis used a flat ground at one height per fall (260 m for Hamburg). MeteorFall can instead use the real terrain under the strewn field: `mf.TerrainGrid`, passed as `terrain=` to `simulate_fall` and `run_monte_carlo`. Both solvers then stop each stone when its height equals the terrain height under it (bilinear on the grid, constant beyond its edges).

## Source and Heights

- **Data:** AWS Terrain Tiles (Tilezen/Mapzen "terrarium" PNG tiles), public and without an account. They hold USGS 3DEP (about 10 m) in the United States, EU-DEM (25 m) in Europe, and SRTM and GMTED2010 elsewhere. `mf.fetch_terrain` downloads the tiles over a box at zoom 12 (about 28 m pixels at 45° latitude) and samples them on a regular grid of 0.001° (about 100 m). Tiles are cached in `~/.cache/meteorfall/terrain`, and the grid in `data/<fall>/terrain.npz`.
- **Vertical datum:** the tiles give heights above the EGM96 geoid (mean sea level). The model works with heights above the WGS84 ellipsoid, so the geoid height N of the site is added: $h_\text{ellipsoid} = h_\text{geoid} + N$. N changes by less than a metre over a strewn field, so one value per fall is used. The values come from GeographicLib's GeoidEval:

| Fall | EGM96 geoid height N | Terrain under the field |
|---|---|---|
| Hamburg 2018 | −34.25 m | 235–339 m above sea level (260 m under the end point) |
| Novo Mesto 2020 | +46.83 m | 151–1085 m above sea level (finds at 198, 245 and 217 m) |

The thesis's 260 m for Hamburg is the height above sea level under the end point, 226 m above the ellipsoid.

## Effect

| Fall | Change from a flat 260 m ground to the terrain |
|---|---|
| Hamburg (calibrated, ERA5, 1000 runs) | Median along-track position of 1–110 g stones −3.911 → −3.913 km; the comparison at the finds is unchanged |
| Novo Mesto (dark flight from the common release) | Landing points move by 5–15 m |

The terrain matters little for these two falls. A stone's final descent is steep, about 10 s for the last 300 m, and both fields lie on ground near the flat level that was assumed. It matters more for falls in hills or mountains, and for the figures, which show where stones land on the real ground.

## Limits

- **Resolution:** a 100 m grid; slopes steeper than that resolves are smoothed.
- **Winds over terrain:** ERA5 (about 30 km) does not resolve valleys and ridges, and the model does not model them.
- **ERA5 ground:** the ERA5 near-surface winds sit above the ERA5 model ground (Hamburg 280 m, Novo Mesto 462 m), not the real terrain; the difference is a few tens of metres in the lowest wind ([wind.md](wind.md)).

## Attribution

The terrain data providers require this attribution (from the [Tilezen Joerd documentation](https://github.com/tilezen/joerd/blob/master/docs/attribution.md)); it is also stored in each `terrain.npz`:

> ArcticDEM terrain data DEM(s) were created from DigitalGlobe, Inc., imagery and funded under National Science Foundation awards 1043681, 1559691, and 1542736; Australia terrain data © Commonwealth of Australia (Geoscience Australia) 2017; Austria terrain data © offene Daten Österreichs – Digitales Geländemodell (DGM) Österreich; Canada terrain data contains information licensed under the Open Government Licence – Canada; Europe terrain data produced using Copernicus data and information funded by the European Union - EU-DEM layers; Global ETOPO1 terrain data U.S. National Oceanic and Atmospheric Administration; Mexico terrain data source: INEGI, Continental relief, 2016; New Zealand terrain data Copyright 2011 Crown copyright (c) Land Information New Zealand and the New Zealand Government (All rights reserved); Norway terrain data © Kartverket; United Kingdom terrain data © Environment Agency copyright and/or database right 2015. All rights reserved; United States 3DEP (formerly NED) and global GMTED2010 and SRTM terrain data courtesy of the U.S. Geological Survey.
