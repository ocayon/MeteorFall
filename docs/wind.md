# Wind: ERA5

The dark flight needs the wind from the end of the luminous trajectory (about 20 km for Hamburg) down to the ground. The thesis used two GFS 0.5° analyses at 00 and 06 UT ([model.md](model.md#wind)). ERA5 replaces them as the single automated wind source (`meteorfall.era5`); the GFS path (`meteorfall.wind`) stays for reproducing the thesis. This is item 7 of the plan in [review.md](review.md).

## Source choice

| | GFS analysis (thesis) | ERA5 reanalysis |
|---|---|---|
| System | Operational analysis; the model changes over the years | One frozen system (IFS Cy41r2) for 1940 to the present |
| Grid | 0.5° | 0.25° |
| Time step | 6 h (00, 06, 12, 18 UT) | 1 h |
| Levels | 31 for $u, v$ (1–1000 hPa); ω only 100–1000 hPa | 37 for all variables (1–1000 hPa, top ≈ 48 km) |
| Level heights | Not in the subset: US Standard Atmosphere 1976 | Geopotential on every level |
| Vertical wind | ω converted with the US76 density | ω converted with the ERA5 temperature and pressure |
| Uncertainty | None | 10-member ensemble (EDA), 3-hourly, 0.5° (not used yet; the Monte Carlo draws an assumed [error](#wind-error)) |
| Access | Archived files, fetched by hand in the thesis | Anonymous cloud store (ARCO-ERA5) or the CDS API |

Hourly fields matter because the wind changes within hours (Hamburg below: up to 3.4 m/s between 01 and 02 UT at 9 km), and Brown et al. (2019) saw the 5–15 km winds change between the 00 and 12 UT soundings. Heights from the geopotential matter because a winter atmosphere is far from US76: for Hamburg, the ERA5 levels are 240–350 m below their US76 heights from 500 to 200 hPa and 950 m below at 10 hPa.

**Independent check: radiosondes.** IGRA2 (Integrated Global Radiosonde Archive v2, NOAA NCEI) has the soundings of Detroit/White Lake, MI (DTX, WMO 72632), about 40 km north-east of the Hamburg end point, at 00 and 12 UT. Brown et al. used these soundings, interpolated to 03 UT, for their dark flight. Radiosondes are assimilated into ERA5, so they test the reanalysis at one place and time rather than independently of it. They are still the only measured profile, and the check against them is planned but not implemented.

## Access routes

### ARCO-ERA5 (default, no account)

The Analysis-Ready, Cloud-Optimized ERA5 (Carver et al. 2023) is a public Google Cloud dataset read anonymously with xarray, zarr and gcsfs. The model uses the pressure-level store:

- **Store:** `gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3`
- **Variables:** `u_component_of_wind`, `v_component_of_wind`, `vertical_velocity` (ω, Pa s⁻¹), `temperature`, `geopotential` (m² s⁻²), with dimensions `(time, level, latitude, longitude)`. `level` is in hPa (the 37 levels, ascending), latitude runs from 90 to −90, longitude from 0 to 359.75.
- **Coverage:** given by the store attributes. On 2026-12-03 these were `valid_time_start` = 1940-01-01, `valid_time_stop` = 2026-08-31 (final ERA5, updated monthly with a lag of about 3 months), and `valid_time_stop_era5t` = 2026-11-27 (preliminary ERA5T, about one week behind). `fetch_arco_era5` checks the hours against these attributes. A subset from ERA5T says so in its `source`, because ERA5T can still be revised.
- **Chunking and download size:** each chunk is one hour of one variable on the whole globe at all 37 levels (`[1, 37, 721, 1440]`, Blosc-LZ4, 80–127 MB compressed). Reading a 2° box with plain xarray therefore downloads whole chunks. For the two Hamburg hours that is 10 chunks, about 1.06 GB and 6 minutes here (37 s per chunk). Instead, `fetch_arco_era5` reads the Blosc block table of each chunk and fetches only the 512 kB blocks that hold the box rows (41 of 294 per chunk). These are repacked into a small valid Blosc frame and decompressed with numcodecs. For Hamburg this is about 170 MB and 45 s, and the result is bit-identical to the xarray read (checked for all five variables). If this block reader fails, the code warns and reads whole chunks with xarray.

### Copernicus CDS API (fallback)

`fetch_cds_era5` requests the dataset `reanalysis-era5-pressure-levels` (doi:10.24381/cds.bd0915c6) from the Climate Data Store with `cdsapi`. The request covers the five variables, the 37 levels and the two hours, over an area snapped outward to the 0.25° grid, as NetCDF. `fetch_era5` uses it when ARCO fails or the date is outside the ARCO coverage, for example the last days before ERA5T reaches the store. Requests wait in the CDS queue, from seconds to hours. This route needs an account (see below). It has not been run here, because no CDS key was set up.

### ERA5 ensemble (follow-up)

The same CDS dataset has `product_type` `ensemble_members` and `ensemble_spread`: the 10-member ERA5 data assimilation ensemble, 3-hourly at 0.5°. It is not in ARCO-ERA5, so it needs the CDS route and an account, which is not set up here. Running the dark flight once per member would give the wind's share of the strewn-field uncertainty from the reanalysis itself. Until then the Monte Carlo draws an assumed [wind error](#wind-error) instead.

## Profile construction

`profile_from_era5(subset, lat, lon)` builds the same `WindProfile` as the GFS path (uniform altitude grid, ECEF velocity, `velocity_at(h)`), at one site:

1. **Horizontal and time interpolation.** On each pressure level, $u$, $v$, ω, $T$ and the geopotential Φ are interpolated bilinearly in (latitude, longitude). They are then interpolated linearly in time between the two whole hours that bracket the event (01 and 02 UT for Hamburg).
2. **Heights from the geopotential.** The geopotential height is $Z = \Phi/g_0$ ($g_0$ = 9.80665 m s⁻²), and the geometric height above mean sea level is $h = R Z/(R - Z)$, with $R$ = 6 371 229 m, the mean radius used by ECMWF (IFS and earthkit-meteo). This inverts $\Phi = \int_0^h g\,dh$ with $g = g_0 (R/(R+h))^2$. $h - Z$ is 16 m at 10 km and 142 m at 30 km. The latitude dependence of gravity is neglected (11 m at 30 km). The model works above the WGS84 ellipsoid, so a case raises its profiles by the geoid height N of its terrain grid (`Case.winds`, `WindProfile.raised`; −34 m at Hamburg, +47 m at Novo Mesto; issue #16). Without a terrain grid N is not known and the profile stays above mean sea level.
3. **Vertical wind.** $w = -\omega/(\rho\, g(h))$, with $\rho = p/(R_d T)$, $R_d$ = 287.0597 J kg⁻¹ K⁻¹, the level pressure and the ERA5 temperature. Moisture (virtual temperature) is neglected.
4. **Vertical interpolation and the top.** The level values are interpolated linearly in $h$ onto the altitude grid. By default the grid runs every 500 m from 0 km up to the top ERA5 level (1 hPa, about 48 km), taken from the data: it ends at the highest multiple of 500 m at or below the height of that level at the site (`era5.default_altitude_grid`). Its nodes below 30 km are those of the former 0–30 km grid, so the winds there are unchanged. Above the top of the grid the wind does not stop in one step: `WindProfile.velocity_at` lowers it linearly from its top value to zero over `taper_m` = 5 km (`wind.DEFAULT_TAPER_M`), and it is zero above that (issue #40).
   - *Why.* Until issue #40 the grid stopped at 30 km, the top of the thesis GFS profile, and the wind dropped from its 30 km value (about 60 m/s at Hamburg) to zero in one step. Below the old top the winds of the five falls are unchanged (largest difference 0 m/s). Hamburg, Novo Mesto and Saint-Pierre-le-Viger release their stones below 30 km, and Košice's main body is still hypersonic there (Košice, 100 runs, same seed: the same medians to 10 m). Žďár nad Sázavou does change: its published fragmentation events are at 40.2, 36.8 and 34.2 km, so its fragments now drift in the wind above 30 km. With 100 runs and the old fragment drag, its stones move 0.1 km further across the track (mean +0.70 → +0.81 km) and 0.2 km up-track (median −9.89 → −10.07 km), and the 39 g find, at the edge of the field, is no longer reached by any run (12 of 100 runs before). It matters most for falls whose stones leave the luminous flight above 30 km (slow or shallow entries, weak bodies, the wide-prior and screening cases), where a gram-sized stone can spend minutes between 48 and 30 km in winds of 30–60 m/s. DFN_darkflight and Moscati et al. (2026) also use their wind data up to its top.
   - *Assumption.* Above 1 hPa there are no data. The true wind does not vanish there (it can grow towards the stratopause), so the taper is only a way to avoid a step; its 5 km length is not fitted to anything. The air above 48 km is thin (about 1 g/m³), so it acts on a stone only briefly.
   - The GFS profile keeps the thesis grid (0–30 km) and its zero wind above the top (`taper_m` = 0), so the thesis is still reproduced ([reproduction.md](reproduction.md)). A sounding keeps its grid (default 0–30 km) and gets the default 5 km taper. If the sounding ends below the grid top, the wind is zero above its last level, as before, and the taper starts from zero, so nothing changes. If it reaches above the grid top, the wind now falls from its value at the grid top to zero over the next 5 km (30–35 km by default) instead of stepping to zero.
5. **Near the ground.** The pressure levels end at 1000 hPa, which can lie below the ground (ECMWF extrapolates values there; Hamburg: surface pressure 996 hPa; Novo Mesto: 958 hPa, so 1000 and 975 hPa are both underground) or above it on a high-pressure day. With the near-surface fields (`Era5SurfaceSubset`, `fetch_arco_era5_surface`: surface pressure, ground geopotential, wind 10 m and 100 m above the ground), levels at a higher pressure than the surface are dropped and the bottom of the profile is the 10 m and 100 m wind above the ERA5 ground; below 10 m the 10 m wind is kept. The ERA5 ground is the model orography at ~30 km resolution (Hamburg 280 m, Novo Mesto 462 m), not the real terrain. Without these fields, the lowest level's wind is kept down to the ground.
6. **Rotation.** The ENU wind is rotated to ECEF at the site, as in `wind.py`.

The subset (`Era5WindSubset`) holds a box of grid points within `box_deg` (default 1°) of the site, at the two hours. Its fields have shape (time, level, lat, lon), and it records the event time, its source and the licence attribution. `save` and `load` use a compressed `.npz` file (float32, nothing pickled), so a cached subset needs only NumPy. The Hamburg subset is 85 kB.

## Wind error

A reanalysis wind is wrong by a similar amount over a deep layer: a misplaced jet or front shifts the wind over several kilometres, not independently at each level. The Monte Carlo therefore draws **one** error per run and applies it to the whole profile of the run's wind scenario (issue #4). An error drawn per layer, as DFN_darkflight does (±2 m/s on the speed of each layer), is expected to mostly average out over a dark flight of a few minutes (not tested here).

`mf.WindError` holds the ranges and `mf.perturbed_wind` applies one draw. In the east and north axes of the site, the horizontal wind is turned by an angle $\delta$ (clockwise seen from above), scaled by a factor $s$, and shifted by $(\Delta u, \Delta v)$:

$$u' = s\,(u\cos\delta + v\sin\delta) + \Delta u,\qquad v' = s\,(v\cos\delta - u\sin\delta) + \Delta v,\qquad w' = w.$$

Each quantity is drawn uniformly in its range, once per run. The vertical wind and the altitude grid are kept. The offset is added on every level of the profile's grid, including the lowest levels near the ground and levels where the source gives no wind (above the top of a sounding), and stops at the top of the grid like the wind itself. The site is the end of the luminous trajectory for a full flight (where the profiles are built) and the first release point for a dark flight from release points; their axes differ by well under a degree.

**Default (an assumption, not fitted to the finds).** Without `monte_carlo.wind_error` in `case.json`, every fall draws (`meteorfall.case.DEFAULT_WIND_ERROR`):

| Quantity | Range | Source of the size |
|---|---|---|
| Speed factor $s$ | 0.85–1.15 (σ = 0.087) | Moscati et al. (2026): wind ±15 % on GFS 0.25° |
| East and north offset $\Delta u$, $\Delta v$, each | −2 to +2 m/s (σ = 1.15 m/s) | DFN_darkflight (Towner et al. 2022): ±2 m/s, there drawn per layer |
| Turn $\delta$ | not drawn | the offset already turns a weak wind |

Together, for a wind of 20 m/s, this is a vector error of about 2.5 m/s (one sigma), the same for the whole profile.

**A check at Košice.** ERA5 at the fall time against the Poprad radiosonde of 1 March 00 UT (70 km WNW, 1.6 h later; `case.winds("era5")` and `case.winds("sounding")`), 0–20 km every 250 m: the mean difference ERA5 − Poprad is +1.1 m/s east and −0.2 m/s north; the RMS vector difference is 4.2 m/s, most of it changing from layer to layer (standard deviation 3.1 m/s east, 2.7 m/s north); the mean speed is 21 m/s in both. The part common to all heights, which is what moves a stone, is within the range drawn. The sounding is neither at the place nor at the time of the fall, so the difference includes the change of the wind between them.

**Effect at Košice (A/B check, 3 × 100 runs per configuration, same seeds).** The error widens the strewn field: the cross-track standard deviation of the 1 g–2.2 kg stones goes from 0.29 to 0.60 km and the 1σ ellipse from 0.8 to 2.3 km². Every find (76 of 76) now has a model stone within 250 m, and the model mass at the finds drops from 2.7–15× the found mass (unstable: a quarter of the finds sit where only heavy stones land) to 0.8–1.1×. It does **not** move the small stones toward the finds: the error has a mean of zero, and the 1–3 g stones still land 0.65–0.8 km (3–10 g: 0.4–0.5 km) to the right of the finds of their mass, as without it. The finds are now inside the spread, not on its centre. Across runs (a regression over the 300 runs with the error, R² = 0.92), the 1–10 g stones move 0.45 km to the left per +1 m/s of north offset, so the offset seen would need about +1 m/s more northward wind over the whole column than ERA5 gives, within the range drawn.

![Košice with and without the wind error](figures/kosice_wind_error_ab.png)

**Reproducible and off-able.** The error is drawn from the run's own random stream, after all other inputs, so the other inputs of each run are the same with and without it, and the same seed gives the same runs. In the dark flight from release points it has its own stream spawned from the run's seed, so the release offsets and the stones are unchanged too. The drawn values are stored with the other inputs of each run (`wind_speed_factor`, `wind_direction_offset_deg`, `wind_east_offset_m_s`, `wind_north_offset_m_s` in `results.npz`) and the figures re-integrate a run in the wind it drew. To switch it off: `python scripts/analyse.py <fall> --no-wind-error`, `AnalysisOptions(wind_error=False)`, `case.fall_uncertainty(winds, wind_error=False)`, or `"wind_error": null` in the `monte_carlo` section of `case.json`. A case can also set its own ranges:

```json
"monte_carlo": {"wind_error": {"speed_factor": [0.9, 1.1], "direction_offset_deg": [-10, 10], "offset_m_s": [-1, 1], "source": "..."}}
```

**With ensemble members later.** The members would enter as further wind scenarios (`FallUncertainty.winds`, the `winds` of `release_monte_carlo`), of which each run already draws one uniformly. The assumed error would then be switched off or reduced to what the ensemble does not cover (for example the distance between the grid and the fall).

## Setup

**ARCO-ERA5 only (enough for 1940 to about one week ago):**

```bash
./venv/Scripts/python -m pip install xarray zarr gcsfs   # numcodecs comes with zarr
```

**CDS fallback (only if ARCO is not enough):**

1. `./venv/Scripts/python -m pip install cdsapi h5netcdf` (h5netcdf reads the NetCDF4 files of the CDS; netCDF4 also works).
2. Register at <https://cds.climate.copernicus.eu> and log in.
3. On the page of *ERA5 hourly data on pressure levels from 1940 to present*, open the Download tab and accept the licence once. Requests fail until you do.
4. Copy the API token from your user profile into `~/.cdsapirc` (on Windows, `C:\Users\<you>\.cdsapirc`):

   ```
   url: https://cds.climate.copernicus.eu/api
   key: <your-personal-access-token>
   ```

**Use:**

```python
import meteorfall as mf
from meteorfall.era5 import fetch_era5, profile_from_era5

obs = mf.hamburg_2018()
subset = fetch_era5(obs.end_lat_deg, obs.end_lon_deg, obs.epoch_utc)  # cached in ~/.cache/meteorfall/era5
wind = profile_from_era5(subset, obs.end_lat_deg, obs.end_lon_deg)
```

`fetch_era5(..., source="arco" | "cds" | "auto", refresh=True)` picks the route or forces a new download. The command-line version:

```bash
./venv/Scripts/python scripts/fetch_era5.py --hamburg      # writes data/hamburg_2018/era5_wind_subset_20180117.npz
./venv/Scripts/python scripts/fetch_era5.py --time 2018-01-17T01:08:29 --lat 42.451 --lon -83.857
```

Tests: `pytest tests/test_era5.py` runs offline on synthetic data. `pytest -m slow tests/test_era5.py` also fetches Hamburg from ARCO (about 50 s).

## Hamburg: ERA5 against GFS

ERA5 at 01:08:29 UT (between 01 and 02 UT) against the thesis GFS (between 00 and 06 UT, US76 heights), at the end point 42.451° N, 83.857° W (`scripts/fetch_era5.py --hamburg`). Winds are in m/s, and the differences are ERA5 − GFS.

| Altitude [km] | ERA5 E | ERA5 N | GFS E | GFS N | dE | dN | \|dV\| |
|---|---|---|---|---|---|---|---|
| 0 | 2.2 | 0.2 | 0.0 | 0.0 | +2.2 | +0.2 | 2.2 |
| 2 | 0.8 | −4.3 | 0.6 | −5.1 | +0.2 | +0.9 | 0.9 |
| 4 | −1.1 | −11.9 | −0.8 | −10.9 | −0.4 | −1.0 | 1.0 |
| 6 | 1.3 | −9.8 | −0.6 | −9.5 | +1.9 | −0.4 | 1.9 |
| 8 | 9.2 | 0.2 | 6.2 | −3.4 | +3.0 | +3.6 | 4.7 |
| 10 | 12.2 | 3.3 | 11.9 | 2.1 | +0.3 | +1.2 | 1.2 |
| 12 | 16.7 | 3.4 | 16.5 | 4.8 | +0.3 | −1.4 | 1.4 |
| 14 | 17.6 | 1.1 | 17.6 | 2.6 | +0.1 | −1.5 | 1.5 |
| 16 | 13.7 | −0.8 | 16.4 | −0.1 | −2.7 | −0.7 | 2.8 |
| 18 | 15.5 | −0.0 | 14.8 | −0.5 | +0.6 | +0.5 | 0.8 |
| 20 | 17.4 | −1.9 | 16.4 | −1.1 | +1.0 | −0.8 | 1.3 |
| 22 | 24.3 | −1.1 | 22.4 | 0.2 | +1.9 | −1.4 | 2.3 |
| 24 | 31.5 | 0.4 | 28.6 | 1.9 | +2.9 | −1.5 | 3.2 |
| 26 | 36.4 | 2.7 | 37.1 | 3.6 | −0.7 | −0.9 | 1.1 |
| 28 | 48.8 | 6.1 | 46.9 | 6.9 | +1.9 | −0.8 | 2.0 |
| 30 | 61.1 | 9.6 | 55.4 | 10.1 | +5.8 | −0.5 | 5.8 |

On the 500 m grid:

| Band | Max \|dV\| ERA5 − GFS | RMS | ERA5 02 UT − 01 UT, max (RMS) |
|---|---|---|---|
| 0.5–30 km | 5.8 m/s at 30 km (dE +5.8) | 2.3 m/s | 3.4 m/s at 9 km (1.5 m/s) |
| 5–15 km | 4.7 m/s at 8 km (dE +3.0, dN +3.6) | 2.5 m/s | 3.4 m/s at 9 km (2.2 m/s) |

Heights of the pressure levels at the site (ERA5 from the geopotential, against US76):

| Level [hPa] | 1000 | 850 | 700 | 500 | 300 | 250 | 100 | 50 | 20 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| ERA5 [m] | 252 | 1489 | 2925 | 5341 | 8831 | 10042 | 15970 | 20333 | 25991 | 30258 |
| US76 [m] | 111 | 1458 | 3014 | 5579 | 9177 | 10380 | 16221 | 20643 | 26592 | 31207 |
| ERA5 − US76 [m] | +141 | +31 | −88 | −238 | −346 | −338 | −251 | −310 | −601 | −949 |

- The two profiles have the same structure: weak northerly flow at 2–6 km (up to 12 m/s), westerlies of about 17 m/s at 10–15 km, and a westerly wind rising to about 60 m/s at 30 km.
- The largest tropospheric difference is at 8 km, where the wind turns from northerly to westerly and the shear is strongest. There the different times (GFS 00/06 UT against ERA5 01/02 UT), the finer grid and the level heights all count. With US76 heights, GFS places the 500–200 hPa levels 240–350 m too high, which shifts the shear layer upward.
- ERA5 itself changes by up to 3.4 m/s between 01 and 02 UT at 9 km. That is the same size as the ERA5 − GFS difference, and a 6-hourly analysis cannot resolve it.
- At 30 km the GFS levels sit almost 1 km too high (10 hPa: 31.2 km in US76, 30.3 km in ERA5). In this strong shear, that gives the 5.8 m/s difference.
- Upward wind from 0.5 to 30 km: ERA5 −0.04 to +0.03 m/s, GFS −0.02 to +0.01 m/s. Both are negligible.
- At 0 km GFS is zero, because US76 puts 0 m at 1013 hPa, below its 1000 hPa level. ERA5 keeps the 1000 hPa wind. The Hamburg ground (260 m) is just above the ERA5 1000 hPa level (252 m), so this does not affect the fall.

**Effect on the strewn field** (calibrated case, 100 runs, stones of 1–110 g, comparison at the finds as in [review.md](review.md)):

| Wind, fragment drag | Median along [km] | Cross spread [km] | Finds covered | Runs with a stone at a find | Median log₁₀(m_find / m_model) |
|---|---|---|---|---|---|
| GFS, $K$ | −4.33 | 0.35 | 55 % | 19 % | −0.92 |
| ERA5, $K$ | −4.57 | 0.37 | 64 % | 29 % | −0.88 |
| GFS, sphere drag ($K$ × 0.67) | −2.85 | 0.25 | 64 % | 38 % | −0.40 |
| ERA5, sphere drag ($K$ × 0.67) | −3.03 | 0.27 | 68 % | 46 % | −0.39 |

ERA5 puts stones at the finds more often than GFS, but it confirms the headwind: the field stays 4 km up-track of the finds (−0.53 km). The wind source is not what keeps the field there; the drag of the fragments is the larger lever.

## Licence and attribution

ERA5 is produced by ECMWF for the Copernicus Climate Change Service (C3S) and distributed under the CC-BY licence (CC-BY 4.0) of the Climate Data Store. ARCO-ERA5 is a re-chunked copy of the same data under the same terms. The cached ERA5 files in `data/<fall>/` (`era5_wind_subset_*.npz`, `era5_surface_*.npz`) are modified extracts: a 2° box, two hours, the pressure-level or near-surface variables, stored as float32. Wherever it or results from it are shared, include the attribution that is also stored in its `attribution` field:

> Contains modified Copernicus Climate Change Service information 2026: ERA5 hourly data on pressure levels from 1940 to present (Hersbach et al. 2023, doi:10.24381/cds.bd0915c6), licensed under CC-BY 4.0. Neither the European Commission nor ECMWF is responsible for any use that may be made of the Copernicus information or data it contains.

The year is the year of retrieval. Cite Hersbach et al. (2020) for ERA5 and Hersbach et al. (2023) for the dataset, and Carver et al. (2023) when the data came from ARCO-ERA5.

## References

- Brown, P. G. et al. (2019). The Hamburg meteorite fall: Fireball trajectory, orbit, and dynamics. *MAPS* 54(9), 2027–2045. doi:10.1111/maps.13368
- Carver, R. W. & Merose, A. (2023). ARCO-ERA5: An analysis-ready cloud-optimized reanalysis dataset. *22nd Conf. on AI for Environmental Science*, AMS, Denver, 4A.1. Store documentation: <https://github.com/google-research/arco-era5>
- Hersbach, H. et al. (2020). The ERA5 global reanalysis. *Q. J. R. Meteorol. Soc.* 146, 1999–2049. doi:10.1002/qj.3803
- Hersbach, H. et al. (2023). ERA5 hourly data on pressure levels from 1940 to present. Copernicus Climate Change Service (C3S) Climate Data Store (CDS). doi:10.24381/cds.bd0915c6
- Moscati, A. et al. (2026). From orbit to ground: pre-impact meteorite strewn field predictions for imminent impactors and meteorite recovery. arXiv:2609.01722.
- Towner, M. C., Jansen-Sturgeon, T., Cupák, M., et al. (2022). Dark-flight estimates of meteorite fall positions: issues and a case study using the Murrili meteorite fall. *PSJ* 3, 44. doi:10.3847/PSJ/ac3df5. Code: DFN_darkflight, <https://github.com/desertfireballnetwork>
- Durre, I., Yin, X., Vose, R. S., Applequist, S. & Arnfield, J. (2018). Enhancing the data coverage in the Integrated Global Radiosonde Archive. *J. Atmos. Oceanic Technol.* 35, 1753–1770. doi:10.1175/JTECH-D-17-0223.1
