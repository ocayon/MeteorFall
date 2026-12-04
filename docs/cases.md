# Falls as Data

## Overview

Each meteorite fall is a folder `data/<fall>/`. Its `case.json` holds every value the model needs, each with its source. The other files hold the finds and the cached inputs. Adding a fall means adding a folder; no code changes.

```python
import meteorfall as mf

mf.list_cases()                       # ['hamburg_2018', 'kosice_2010', 'novo_mesto_2020', ...]
case = mf.load_case("hamburg_2018")
case.observation                      # FallObservation: the luminous trajectory
case.meteoroid("calibrated")          # MeteoroidProperties with its fragmentation events
case.winds("era5")                    # one WindProfile per wind time
case.fall_uncertainty(winds)          # FallUncertainty: what each Monte Carlo run draws
case.terrain                          # TerrainGrid, or None for a flat ground
case.recoveries                       # the finds
case.results_dir                      # results/hamburg_2018/
```

```bash
python scripts/analyse.py hamburg_2018    # downloads missing winds and terrain, runs, writes results/hamburg_2018/
```

## Inputs: the Minimum and What Can Be Added

| | Input | What it gives |
|---|---|---|
| **Required** | `title`; `observation`: `epoch_utc`, `start` and `end` of the luminous trajectory, `entry_speed_m_s` | The orbit and the source-region labels. With these alone (and no `meteoroid` or `dark_flight_release`) the analysis is **orbit only**: no strewn field, and no winds or terrain are downloaded |
| Optional | `trajectory_uncertainty` | Orbit clones (uncertainty of the orbit and of T_J), and trajectory errors drawn in the Monte Carlo |
| Optional | `meteoroid` (mass, drag, ablation, density, strength, fragmentation `events`) | The full flight, the luminous end, the strewn field |
| Optional | `dark_flight_release`: one or more points where the stones left the luminous flight, each with errors and a stone mass range | The strewn field from the dark flight alone, when no fragmentation model is published |
| Optional | `recoveries` | Comparison of the strewn field with each find |
| Optional | `reference_orbit` | Comparison of the orbit with the published one |
| Optional | `material` (class, exposure age, density, notes) | The material section of the report; the class also sets the defaults of density, ablation and strength not given elsewhere ([materials.md](materials.md)) |
| Optional | `monte_carlo` (`event_height_offset_m`, `event_pressure_factor`, `fragment_drag_factor_sphere`, `mass_factor`, `strength_factor`, `wind_error`) | Inputs drawn for each run; `mass_factor` and `strength_factor` let a fall with an unknown mass or strength be run over a range of them; `wind_error` replaces the default error of the wind (or switches it off with `null`) |
| Optional | `wind.times_utc`, `wind.sounding` | Wind scenarios (default: the fall time only); a radiosonde-format profile |
| Fetched if missing (only with a strewn field) | ERA5 pressure levels and near-surface fields for the wind times; the terrain over the end point and 25 km of ground track before it, with the geoid height | The wind (default source) and the ground |

`mf.check_inputs(case)` (in `meteorfall.case`) stops on a missing required input and lists the optional ones that are absent; the report repeats that list.

## The Folder

| File | Content |
|---|---|
| `case.json` | The values of the fall (below) |
| `recovered_meteorites.csv` | Finds: `date, lat_deg, lon_deg, mass_g, note` (no finder names; leave `date` empty if it is not published) |
| `era5_wind_subset_*.npz` | ERA5 pressure levels, two hours each (`scripts/fetch_era5.py`) |
| `era5_surface_*.npz` | ERA5 near-surface fields for the same hours (`mf.fetch_arco_era5_surface`) |
| `gfs_wind_subset_*.npz` | GFS analyses (optional) |
| `terrain.npz` | Ground heights above the ellipsoid (`mf.fetch_terrain`; [terrain.md](terrain.md)) |
| `README.md` | Sources and the attribution the data require |

ERA5 subsets are matched to the wind times by their hours; a wind time not covered by any subset is an error.

## `case.json`

| Key | Content |
|---|---|
| `title`, `short_reference`, `animation_title`, `site` | Labels for tables, legends and the animation |
| `description`, `references` | What the fall is, and where the data come from |
| `observation` | `epoch_utc`, `start` and `end` (`lat_deg`, `lon_deg`, `height_m` above the WGS84 ellipsoid), `entry_speed_m_s`, `ground_height_m` (flat ground where there is no terrain; default 0); optional `radiant`, either `apparent_ra_deg`, `apparent_dec_deg` (J2000) or `azimuth_deg`, `elevation_deg` (apparent, ground-fixed) with `at` (`start` or `end`, the point whose horizon they refer to; WMPL's reports give them at the start): the trajectory is then put on that radiant through the end point, instead of the chord between the two points, which is off the radiant when the published trajectory is curved |
| `trajectory_uncertainty` | One-sigma `slope_deg`, `azimuth_deg` (of the radiant) and `speed_m_s` |
| `reference_orbit` (optional) | Published elements as `[value, sigma]`: `a`, `e`, `i`, `raan`, `argp`, `q`, `Q`, `T_J` |
| `meteoroid` (optional) | Named variants: `mass_kg`, `shape_density_coefficient`, `ablation_coefficient`, `bulk_density_kg_m3`, `strength_pa`, `strength_scaling_exponent`, and `events`. Each event has `height_m` and/or `dynamic_pressure_pa`, `dust_fraction` and `fragment_fraction` ranges, `n_fragments`, optionally `mass_index` and `terminal`. Without events the thesis cascade runs. |
| `monte_carlo` (optional) | Ranges drawn for each run: `event_height_offset_m`, `event_pressure_factor`, `fragment_drag_factor_sphere` (uniform; each fragment's or stone's drag in units of a sphere's $K$ at the case density, standard 1.0–2.0, [materials.md](materials.md); the older `fragment_drag_factor`, a factor on the case's own $K$, is still read with a warning); `mass_factor` (on the entry mass) and `strength_factor` (on the strength of the thesis cascade), both log-uniform; `wind_error`: one error of the whole wind profile per run, with ranges `speed_factor`, `direction_offset_deg`, `offset_m_s` (east and north, each) and a `source`; absent: the default (speed × 0.85–1.15, offsets ±2 m/s), `null`: none ([wind.md](wind.md#wind-error)) |
| `dark_flight_release` (optional) | One published release point or a list of them (e.g. the main mass and fragments seen separating earlier), each with `label`, position, speed, radiant direction, `uncertainty` and `stones` (mass range, stones per run, density) |
| `wind` | `times_utc` of the wind scenarios; optionally `sounding`, a radiosonde-format file |
| `recoveries` | Name of the finds file |

Every block has a `source` entry, and notes where a value needs explaining.

## Adding a Fall

1. Create `data/<fall>/case.json`, starting from `hamburg_2018` or `novo_mesto_2020`, with the trajectory and its uncertainties from the paper. Add the fragmentation events of the light curve if they are published. If the fall has a WMPL trajectory report (`*_report.txt`, given in many fall papers or on request by the network that observed it), `python scripts/import_wmpl.py <report> <fall> --title "..."` writes the trajectory, the radiant, their errors and WMPL's orbit into the case and copies the report as its source. For a fireball of the Global Meteor Network, see [below](#a-fireball-from-the-global-meteor-network). **Heights:** WMPL gives them above the EGM96 geoid (mean sea level) since May 2019, and MeteorFall works above the WGS84 ellipsoid. The import uses a report's `Ht WGS84` where it has one (reports since April 2024), and otherwise adds the geoid height N of each point (GeographicLib's GeoidEval, so it needs the network), recording N in the source note. Heights taken by hand from a paper need the same check: other values in a WMPL solution (release points, fragmentation heights, light-curve heights) are above the geoid too.
2. Write the finds to `recovered_meteorites.csv` (dates, coordinates and masses only).
3. Fetch the winds: `python scripts/fetch_era5.py --time <ISO time> --lat <deg> --lon <deg> --output data/<fall>/era5_wind_subset_<date>.npz`. Save the matching near-surface fields with `mf.fetch_arco_era5_surface(...).save(...)`. Fetch one pair of files per pair of hours spanned by the wind times.
4. Fetch the terrain over the strewn field: `mf.fetch_terrain((lat_s, lat_n), (lon_w, lon_e), geoid_height_m).save("data/<fall>/terrain.npz")`, with the EGM96 geoid height of the site from GeographicLib's GeoidEval.
5. Write `data/<fall>/README.md` with the sources and attributions, and run `python scripts/analyse.py <fall>`.

Steps 3 and 4 are optional: `scripts/analyse.py` fetches the ERA5 subsets and the terrain it does not find (`ensure_inputs`).

The candidates and their data are listed in [validation_data.md](validation_data.md).

## A Candidate from the Fireball Screen

`python scripts/screen_fireballs.py --month YYYY-MM --cases` writes a case for each CNEOS fireball that peaked low and slowly over land: the CNEOS trajectory with assumed errors and a meteoroid with wide priors ([screening.md](screening.md)). If cameras caught the same fireball, their trajectory is better: import it into the same folder (below).

## A Fireball from the Global Meteor Network

The Global Meteor Network (GMN) solves its multi-station meteors with WMPL, but publishes no per-event reports. It publishes **trajectory summaries**: one row per meteor, with the begin and end points, the radiant, the initial speed, the orbit and their errors (`globalmeteornetwork.org/data/traj_summary_data/`: `daily/`, `monthly/` and yearly files, updated every 6 h, CC BY 4.0; cite Vida et al. 2021). One row is enough for a case:

```bash
curl -o traj_summary_monthly_202611.txt https://globalmeteornetwork.org/data/traj_summary_data/monthly/traj_summary_monthly_202611.txt
python scripts/import_wmpl.py traj_summary_monthly_202611.txt gmn_20261114 --gmn-id 20261114002748_QGcmG --title "GMN fireball 2026-11-14 (France)"
python scripts/analyse.py gmn_20261114
```

`--gmn-id` is the row's first column, its unique trajectory identifier. The folder keeps the summary's header and that row as `gmn_<id>.txt`, not the whole file (a monthly file is about 80 MB).

**Choosing an event.** The columns that matter:

| Column | Meaning | A meteorite dropper | A well-measured orbit |
|---|---|---|---|
| `Peak AbsMag` | Peak absolute magnitude | Very bright | – |
| `HtEnd` | End of the luminous flight [km] | Low: below about 30–35 km (rule of thumb) | – |
| `Vinit` | Initial speed [km/s] | Slow: below about 20 km/s (rule of thumb) | 15–40 km/s for the analytic method ([origin.md](origin.md)) |
| `Mass kg` | Photometric mass, for a luminous efficiency of 0.7 % | Kilograms or more | – |
| sigmas of `Azim`, `Elev`, `Vinit` | Errors of the radiant and speed | – | Small: a tight cloud of orbit clones |
| `Num stat` | Stations that saw it | – | More is sturdier |
| `TisserandJ` | Above 3 asteroidal, below 3 comet-like | – | – |

Most GMN meteors burn up high: in November 2026, the 58 events of magnitude −5 or brighter seen by 3 or more stations all ended above 58 km, with photometric masses of 17 g or less. For these the result is the orbit and its origin; a strewn field needs a meteoroid model (`mass_kg` at least) and makes sense only for a low, slow, bright event. The same fireball sometimes appears in two rows, solved from different station sets (identical begin times, different identifiers); use the one with more stations.

**What the summary does not state.** The datum of the heights and whether `Azim`/`Elev` are the ground-fixed radiant. The heights are taken as above the EGM96 geoid, as WMPL gives them since 2019, and moved to the ellipsoid like a report's (below); the angles are used as a report's; the case's source notes say so. On `20261114002748_QGcmG` MeteorFall reproduces the GMN orbit to 0.0001 AU in a, 10⁻⁶ in e and 0.003° in i; Ω differs by 0.023°, the usual offset of the analytic method ([status.md](status.md)).

## The Falls

| Fall | Model | Use |
|---|---|---|
| `hamburg_2018` | Full flight: the flares observed by Brown et al. (2019) at their heights; thesis cascade as variant `thesis` | Calibration and the main comparison with finds ([review.md](review.md)) |
| `kosice_2010` | Full flight: 8 published fragmentation events | Comparison with 76 finds |
| `zdar_nad_sazavou_2014` | Full flight: 4 published fragmentation events | Comparison with 3 finds |
| `novo_mesto_2020` | Dark flight from 4 published release points (no meteoroid model yet) | Independent test of the dark flight ([novo_mesto.md](novo_mesto.md)); `scripts/studies/novo_mesto_dark_flight.py` |
| `saint_pierre_le_viger_2023` | Dark flight from 2 published release points | Comparison with 93 finds; orbit against the telescopic orbit of 2023 CX1 |

Accuracy per fall: [status.md](status.md).
