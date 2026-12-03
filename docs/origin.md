# Where a Meteoroid Came From

## Overview

MeteorFall traces a meteoroid back from its fireball to the region of the Solar System it most likely came from. The chain has six steps. The first four are implemented; the fifth is planned; the sixth is outside the model.

| Step | From → to | Status |
|---|---|---|
| 1 | Fireball trajectory → geocentric radiant and speed | Implemented (`geocentric_radiant`) |
| 2 | Geocentric radiant → heliocentric orbit | Implemented, analytic (`orbit_from_entry`); numerical planned |
| 3 | Trajectory errors → cloud of possible orbits | Implemented (`orbit_monte_carlo`) |
| 4 | Orbit cloud → dynamical labels (NEO group, $T_J$, resonances) | Implemented (`source_region`) |
| 5 | Orbit cloud → escape-route probabilities | Planned (NEO population models) |
| 6 | Escape route → parent asteroid family | Outside the model (needs composition and ages) |

The answer is always a probability over regions, not a single parent body. For Hamburg (2018) the steps give: an Apollo orbit with $a$ = 2.73 AU, $e$ = 0.66, $i$ = 0.6°, whose semi-major axis lies between the 3:1 and 5:2 resonances with Jupiter (the middle main belt), with no single escape route standing out.

[source_region.md](source_region.md) holds the reference values, the models and the references. This page explains the method and its limits.

## Inputs

A trajectory measured by at least two cameras (or other instruments) that see the fireball from different directions:

- the start and end points of the luminous trajectory (latitude, longitude, height);
- the speed before the atmosphere slowed the body down, and its uncertainty;
- the time, to a second;
- the uncertainties of the radiant direction (elevation and azimuth) and the speed.

A meteorite found on the ground, without an observed fall, has no orbit. Nothing in this chain can be done for it.

## Step 1: From the Fireball to a Geocentric Radiant

The radiant is the direction the meteoroid came from. Three corrections turn the observed direction and speed into those the meteoroid had before the Earth affected it (Ceplecha 1987):

1. **Earth rotation.** The cameras rotate with the Earth. Adding the ground speed $\boldsymbol{\omega}_E\times\mathbf{r}$ to the velocity vector gives the velocity in a non-rotating frame.
2. **Earth's gravity, speed.** The meteoroid fell into the Earth's potential and gained speed. Energy conservation removes it: $v_g = \sqrt{v_c^2 - 2GM_E/r}$.
3. **Earth's gravity, direction (zenith attraction).** Gravity also bent the path towards the ground. The radiant is moved away from the zenith by $\Delta z = 2\arctan\left(\frac{v_c-v_g}{v_c+v_g}\tan\frac{z_c}{2}\right)$.

| Hamburg | Value | Brown et al. (2019) |
|---|---|---|
| Observed speed $v_\infty$ | 15.83 km/s | 15.83 ± 0.05 km/s |
| After the rotation correction $v_c$ | 15.71 km/s | – |
| Geocentric speed $v_g$ | 11.11 km/s | 11.1 ± 0.07 km/s |
| Zenith attraction $\Delta z$ | 3.97° (at $z_c$ = 22.8°) | – |
| Geocentric radiant (α, δ) | 74.33°, 24.69° | 74.29 ± 0.39°, 24.71 ± 0.36° |

Hamburg was slow, so gravity changed its speed by 30% and turned its direction by 4°. The thesis code applied the rotation correction to the speed only and skipped the zenith attraction; together these put the inclination at 1.4° instead of 0.6° (review finding R12).

## Step 2: From the Radiant to a Heliocentric Orbit

Before the encounter the meteoroid moved at $v_g$ relative to the Earth, along the geocentric radiant. Adding the Earth's own velocity around the Sun (from the JPL ephemeris DE440) gives the meteoroid's velocity relative to the Sun. The meteoroid is placed at the Earth's position (Ceplecha 1987, Eq. 41), and the position and velocity are converted to Keplerian elements with the Sun's gravitational parameter.

| Hamburg | MeteorFall | Brown et al. (2019) |
|---|---|---|
| $a$ | 2.726 AU | 2.73 ± 0.05 AU |
| $e$ | 0.660 | 0.661 ± 0.006 |
| $i$ | 0.596° | 0.604 ± 0.11° |
| $\Omega$ | 296.413° | 296.421 ± 0.03° |
| $\omega$ | 211.68° | 211.65 ± 0.3° |

This analytic method treats the approach as a two-body problem: Sun and meteoroid, with the Earth's gravity removed in step 1. It ignores the Moon, and the Sun's pull during the hours to days the meteoroid spent near the Earth. The planned numerical method integrates the state backwards with the Sun, planets and Moon (REBOUND/ASSIST) for about 30 days, until the Earth no longer matters, and reads the orbit there.

## Step 3: Uncertainty as a Cloud of Orbits

The orbit inherits the errors of the trajectory. `orbit_monte_carlo` draws thousands of clones of the trajectory within its uncertainties, keeping the end point fixed, turning the radiant and changing the speed, and computes the orbit of each one. The clones form a cloud in orbital-element space, and every later step uses the whole cloud.

The speed matters most for the size and shape of the orbit; the direction matters most for its tilt:

| Hamburg, change of the input | $a$ [AU] | $e$ | $i$ [°] | $\Omega$ [°] | $\omega$ [°] |
|---|---|---|---|---|---|
| Speed +0.1 km/s | +0.078 | +0.010 | +0.022 | +0.007 | +0.007 |
| Radiant azimuth +1° | +0.030 | +0.003 | −0.088 | −0.035 | −0.280 |
| Radiant elevation +0.3° | +0.017 | +0.002 | +0.082 | +0.025 | −0.213 |

With Brown et al.'s uncertainties (±0.05 km/s, ±1.2°, ±0.29°), 10000 clones give $a$ = 2.725 ± 0.055 AU, $e$ = 0.660 ± 0.007 and $i$ = 0.60 ± 0.13°, the same spread as Brown et al. report. Because the speed moves $a$ and $e$ together, the cloud is a thin line in the $(a, e)$ plane (`orbit_uncertainty.png` from `scripts/make_figures.py`).

## Step 4: Reading the Orbit

Three labels place each clone among the known populations ([source_region.py](../src/meteorfall/source_region.py)):

- **Near-Earth object group.** Apollo ($a$ > 1 AU and perihelion $q$ < 1.017 AU) means the orbit crosses the Earth's. Every Hamburg clone is an Apollo.
- **Tisserand parameter with respect to Jupiter**, $T_J = a_J/a + 2\cos i\,\sqrt{a/a_J\,(1-e^2)}$. It stays roughly constant through encounters with Jupiter, so it separates the populations Jupiter has shaped: $T_J$ > 3 for asteroids, 2–3 for Jupiter-family comets, below 2 for long-period and Halley-type comets. Hamburg has $T_J$ = 2.997 ± 0.036, and 54% of the clones fall below 3. The orbit alone cannot say whether it is asteroidal or cometary; the meteorite (an H4 ordinary chondrite) says asteroidal.
- **Resonances and belt zones.** The main belt loses bodies through resonances with Jupiter: the 3:1 at 2.50 AU, the 5:2 at 2.82 AU, the 2:1 at 3.28 AU, and the ν6 secular resonance at its inner edge (~2.1 AU). A body that drifts into a resonance has its eccentricity pumped up at nearly constant $a$ until it crosses the orbits of Mars and the Earth. The present $a$ of Hamburg lies between the 3:1 and the 5:2 in 96% of the clones, the middle belt.

The belt zone of the present $a$ is a hint, not an origin. After leaving the resonance, close encounters with the terrestrial planets change $a$, so a body from the 3:1 can end up at 2.7 AU, and one from ν6 at 2.5 AU.

## Step 5: Escape-Route Probabilities (Planned)

A NEO population model answers the real question: given an orbit $(a, e, i)$ and a size, how likely is each escape route? These models follow millions of test bodies from each route in the main belt (and from the Jupiter-family comets) into near-Earth space, and record where in $(a, e, i)$ each route's bodies spend their time. Querying the model with every clone, and averaging, gives route probabilities that include the orbit uncertainty.

The models are calibrated for different sizes ([source_region.md](source_region.md#escape-route-probabilities)). Meteorite-dropping meteoroids are 0.1–1 m across, far smaller than the telescopic NEOs behind Granvik et al. (2018) and NEOMOD. Deam et al. (2025) is calibrated on fireballs of this size and is the planned primary model; Granvik et al. (2018) is kept for comparison with published results. For Hamburg, Brown et al. found 3:1 36%, Jupiter-family comets 35%, 5:2 16% and ν6 12% with the Granvik et al. (2016) model.

## Step 6: From an Escape Route to a Parent Body

An escape route is a door, not a house: the 3:1 resonance is fed by many asteroid families. Narrowing the route down to a family needs information the orbit does not carry:

- the meteorite class (Hamburg is an H4 chondrite), compared with the spectra of the families near the route;
- the cosmic-ray exposure age (about 12 million years for Hamburg), compared with the ages of families;
- family-resolved delivery models such as METEOMOD (Brož et al. 2024), which are not public.

MeteorFall supplies the orbit cloud that such studies start from; it does not attempt this step.

## Does This Work for Any Meteoroid?

For any meteoroid with an instrumentally measured trajectory, steps 1–4 run and give an orbit with honest uncertainties. How sharp the final answer is depends on the case. The table summarises when the method works well and where it needs care.

| Case | Orbit | Origin |
|---|---|---|
| Fall not observed (meteorite found by chance) | None | None |
| One camera, or casual videos only | Very uncertain radiant and speed: a wide cloud | Rarely informative |
| Typical network fireball: $v_g$ 15–40 km/s, $i$ of several degrees | Analytic method reliable | Depends on where the orbit lies (below) |
| Slow ($v_g$ ≲ 12 km/s), like Hamburg | Analytic method less accurate: gravity, Moon and Sun act for days on the approach. Numerical method needed | As below, once the orbit is numerical |
| Very slow ($v_g$ of a few km/s) or temporarily captured by the Earth | Analytic method fails | Numerical method only |
| Low inclination ($i$ ≲ 1°), like Hamburg | $a$, $e$, $i$ fine; $\Omega$ and $\omega$ ill-conditioned (±0.1° from conventions alone, finding R16) | Little affected: route models use $a$, $e$, $i$ |
| Strong deceleration before the first measured point | The speed before the atmosphere must be modelled; $a$ is most sensitive to speed | Wider cloud |
| Near-parabolic ($e$ ≈ 1) or apparently hyperbolic | $a$ is unstable; report $q$ and $1/a$. Hyperbolic results usually come from speed errors | Long-period comet region, not covered by the asteroid route models |
| Fast, retrograde, $T_J$ < 2 | Analytic method reliable (gravity matters little) | Cometary; such meteoroids almost never drop meteorites |
| Orbit in the densest NEO region ($a$ ≈ 2–3 AU, low $i$, $q$ < 1 AU), like Hamburg | – | Several routes deliver similar orbits: probabilities stay spread |
| Orbit at the edge of the NEO distribution (e.g. high $i$, or $a$ near a single route) | – | One route can dominate: a sharp answer |

Three limits hold for every case:

- **Size.** Route models are built for particular size ranges. Small bodies drift faster under the Yarkovsky effect and break up sooner, so the mix of routes differs between metre-sized meteoroids and kilometre-sized asteroids. Using a model outside its size range biases the answer.
- **Composition is not in the orbit.** The models know only dynamics. A stony meteorite on an orbit with $T_J$ < 3 gets a large Jupiter-family-comet probability that is almost certainly wrong. The meteorite class must be used as a prior.
- **The answer is a probability.** Even with a perfect orbit, the routes overlap in orbital space. The method narrows the origin to a few routes, sometimes to one; it does not identify a parent asteroid.

## Status in the Code

| Function | Module |
|---|---|
| `geocentric_radiant`, `orbit_from_entry`, `orbit_monte_carlo`, `OrbitSamples` | `meteorfall.orbit` |
| `FallObservation.with_offsets`, `TrajectoryUncertainty` | `meteorfall.cases` |
| `neo_group`, `tisserand_jupiter`, `belt_zone`, `SourceRegionSummary` | `meteorfall.source_region` |
| Orbit figures: `plot_heliocentric_orbit`, `plot_source_region`, `plot_orbit_samples` | `meteorfall.plotting` |

Next: the numerical orbit (REBOUND/ASSIST) and the escape-route probabilities, validated on Hamburg and on other falls with published orbits.

## References

See [source_region.md](source_region.md#references). The method of steps 1–2 is Ceplecha, Z. (1987), *Bull. Astron. Inst. Czechosl.* 38, 222, Sec. 11.
