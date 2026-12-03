# Figures and Animation

## Overview

`meteorfall.plotting` draws the results of the model with plain matplotlib. Every function takes its data as arguments and returns a `Figure` (the animation returns a `FuncAnimation`), so the same functions work for any fall. `scripts/analyse.py <fall>` builds the full set for a fall in `data/<fall>/` into `results/<fall>/figures/` (not under version control), together with the report (`meteorfall.analysis`).

```
python scripts/analyse.py hamburg_2018                  # best configuration, 1000 runs, a few minutes
python scripts/analyse.py hamburg_2018 --meteoroid thesis --wind gfs --flat --runs 33
python scripts/analyse.py hamburg_2018 --quick          # 4 runs and a 42-frame animation, for a fast check
python scripts/analyse.py hamburg_2018 --no-animation
```

| Option | Default | Effect |
|---|---|---|
| `fall` | hamburg_2018 | Folder under `data/` |
| `--meteoroid` | first variant | Meteoroid variant of the fall's `case.json`; for Hamburg `calibrated` (the observed flares at their heights, with the sampled inputs of `Case.fall_uncertainty`) or `thesis` (the thesis cascade) |
| `--wind` | era5 | `era5`, `gfs` or `sounding` |
| `--flat` | off | Flat ground instead of the terrain |
| `--runs` | 1000 | Monte Carlo falls behind the strewn field |
| `--seed` | 2020 | Root random seed of the Monte Carlo set |
| `--quick` | off | 2 runs and a short animation |
| `--no-animation` | off | Static figures only |

**Which run is drawn.** The strewn field and the last stage of the animation show all runs. The atmospheric-flight figure and the falling fragments of the animation show one run: `mf.representative_run` picks the run whose median along-track position of 1–110 g stones is closest to the median of all runs. This is a typical run, not the one closest to the finds. The captions name the run and the configuration.

The planets come from the kernel in `$METEORFALL_SPK` (DE430 or DE440) or, if it is not set, from JPL DE440s downloaded once to the astropy cache. Nothing is hard-coded from a model run: the orbit and the strewn field are recomputed every time.

## Static Figures

| File | Function | What it shows |
|---|---|---|
| `strewn_field.png` | `plot_strewn_field` | Ground fragments of all runs in the track frame, coloured by mass, with the recovered meteorites (sized by mass) and the ground projection of the luminous trajectory. A second panel shows mass against along-track position for the model and the recoveries, with the model's 1 g cut-off. |
| `atmospheric_trajectory.png` | `plot_atmospheric_trajectory` | The fragment tree of the first run: height against along-track distance and against time (linear to 10 s, logarithmic after), coloured by mass, breakups as dots, the observed trajectory underneath. |
| `heliocentric_orbit.png` | `plot_heliocentric_orbit` | Top view of the J2000 ecliptic with the Sun, the orbits of Mercury to Jupiter, the main belt (2.1–3.3 AU), the model orbit, the Brown et al. (2019) orbit and the Earth at impact. A side view (z against x, vertical scale stretched) shows the inclination. |
| `source_region.png` | `plot_source_region` | (a, e) and (a, i) diagrams with the Jupiter resonances (4:1, 3:1, 5:2, 7:3, 2:1), ν6, the NEO boundaries q = 1.017 AU, q = 1.3 AU and Q = 0.983 AU, and T<sub>J</sub> = 3 at i = 0. The model and Brown et al. orbits are marked with their T<sub>J</sub>. |

The fragment records keep only start and end states, so `reintegrate_fragments` integrates each record again from its start state to its recorded end time with the same equations of motion, for drawing only. The breakup event is switched off, since child strengths are not stored; stopping at the recorded end time reproduces the breakup.

Colours follow one rule across the figures: model results are blue, observations and published values (recoveries, the observed trajectory, Brown et al.) are orange, and context (planets, resonances, boundaries) is grey. Fragment mass uses a single-hue blue ramp. Where the model and a reference coincide, the reference is drawn as a wide translucent band under the model line, or as a larger marker under the model marker.

`orbit_uncertainty.png` is a close-up of the orbit Monte Carlo clones in (a, e) and (a, i), with T_J = 3 and the resonances on either side; `source_region.png` shows the same clones as a cloud.

## Animation

`approach.gif` (about 300 frames at 20 frames per second, 600 × 600 pixels) is one continuous camera move. `approach_<stage>.png` holds one still per stage, and `approach.mp4` is written as well when ffmpeg is on the path.

| Stage | Time | View |
|---|---|---|
| Heliocentric | 700 to 30 days before entry | Top view of the ecliptic. Mercury to Jupiter move on their ephemeris orbits; the meteoroid moves on its orbit with a fading trail. |
| Zoom | 30 to 2 days | The view shrinks onto the Earth; the frame of reference moves from the Sun to the Earth. |
| Geocentric | 2 days to 30 min | The Moon's orbit and the meteoroid approaching from its radiant. The Earth is a shaded sphere with a day-night terminator and a 30° graticule. |
| Descent | 30 min to 2 s | The camera turns from the ecliptic view to a side view of the fall site. |
| Fall | 2 s before to the last landing | The meteoroid reaches 83 km, the observed luminous trajectory lights up, and the fragments of one run fall to the ground (linear clock to 6 s, logarithmic after). |
| Strewn field | after landing | The camera turns to look straight down; the fragments of all runs and the recovered meteorites fade in. |

The animation is built in two steps, so stills and tests can use the same code:

```python
scene = build_approach_scene(observation, elements, PlanetEphemeris.default(), fragment_paths,
                             impact_points, impact_masses, n_runs, recoveries, Storyboard())
animate_approach(scene).save("approach.gif", writer=PillowWriter(fps=20), dpi=100)
```

`Storyboard` sets the frame count of each stage and the times at which they change.

## Assumptions

- **Two-body orbit.** The meteoroid moves on the fixed Keplerian ellipse of its elements (`kepler.propagate_two_body`), not on an N-body trajectory. Earth's gravity is ignored, so the final approach is a straight line at the geocentric speed instead of a hyperbola.
- **Anchoring.** The ellipse is translated by a constant so that it meets the first observed point at the epoch. The script prints the size of this shift; with the current orbit it is below a kilometre. A shift of about 10⁶ km would mean that the elements were computed with a barycentric instead of a heliocentric Earth state.
- **Earth.** A sphere through the fall site, without coastlines (no map data are bundled). Earth-fixed objects turn with the Earth until the epoch and then stay fixed while the fragments fall.
- **Fragments.** The side view shows one run; the map view pools all runs.

## Kepler and Ephemeris Helpers

| Function | Purpose |
|---|---|
| `kepler.elements_to_state` | Inverse of `state_to_elements` (any conic) |
| `kepler.positions_at_true_anomalies` | Points on an orbit, for drawing it |
| `kepler.propagate_two_body` | Position at times before or after the epoch (ellipse, Kepler's equation) |
| `ephemeris.PlanetEphemeris` | Heliocentric and geocentric ecliptic positions of Mercury to Jupiter, the Earth and the Moon; one sampled orbit per planet |

The Kepler helpers are tested against `state_to_elements` (round trip) and against a numerical two-body integration in `tests/test_kepler.py`.
