# Orbit and Source Region

## Overview

This page covers the second goal of the model: tracing a meteorite back to the part of the asteroid belt, or the comet population, that it came from. The chain is:

```
fireball trajectory ──► pre-encounter heliocentric orbit (a, e, i, Ω, ω) ± covariance
                    ──► NEO group, Tisserand parameter, nearby resonances
                    ──► escape-route probabilities (ν6, 3:1, 5:2, 2:1, Hungaria, Phocaea, JFC, ...)
```

The thesis did the first arrow only, and with the errors listed in [review.md](review.md) (R12–R15). This page sets the reference values for Hamburg and the method to implement.

## Hamburg Reference Orbit

Brown et al. (2019), Table 3, J2000. The orbit was computed with the Ceplecha (1987) analytic method from a Monte Carlo trajectory solution (1000 clones).

| Quantity | Value |
|---|---|
| Apparent radiant (α, δ) | 72.83 ± 0.34°, 27.37 ± 0.30° |
| Geocentric radiant (α_g, δ_g) | 74.29 ± 0.39°, 24.71 ± 0.36° |
| $v_\infty$ / $v_g$ | 15.83 ± 0.05 / 11.1 ± 0.07 km/s |
| $a$ | 2.73 ± 0.05 AU |
| $e$ | 0.661 ± 0.006 |
| $i$ | 0.604 ± 0.11° |
| $\omega$ | 211.65 ± 0.3° |
| $\Omega$ | 296.421 ± 0.03° |
| $q$ / $Q$ | 0.926 ± 0.001 / 4.5 ± 0.1 AU |
| $T_J$ | 2.99 |

Classification: Apollo, H4 chondrite. The cosmic-ray exposure age is about 12 Ma (Heck et al. 2020).

Two points about the trajectory inputs:

- The slope of 66.14° is the **elevation** of the trajectory, so the radiant is about 24° from the zenith. The abstract of Brown et al. calls it a "zenith angle", but their conclusions and the endpoint geometry give elevation.
- The Ω uncertainty of ±0.03° probably understates the real error. For low-inclination, slow meteoroids the analytic method can differ from a numerical integration by up to about 0.15° in Ω (Clark & Wiegert 2011; Jansen-Sturgeon et al. 2019). Within the analytic method alone, placing the meteoroid at the trajectory start point instead of at the Earth moves Ω by 0.09° (review finding R16).

## Orbit Determination Method

Two methods will be implemented and compared.

**1. Analytic (Ceplecha 1987)**, for reproduction and as a cross-check:

1. $\mathbf{v}_\text{inertial} = \mathbf{v}_\text{ECEF} + \boldsymbol{\Omega}_E\times\mathbf{r}$, applied to the vector, not only its magnitude.
2. $v_g = \sqrt{v_\infty^2 - 2GM_E/|\mathbf{r}|}$, using the $\mathbf{r}$ at which $v_\infty$ was measured.
3. Correct the zenith distance of the radiant for zenith attraction: $z_g = z_c + 2\arctan\!\left(\frac{v_c-v_g}{v_c+v_g}\tan\frac{z_c}{2}\right)$.
4. Heliocentric state = Earth's heliocentric state (relative to the Sun, from DE440) + $v_g\,\hat{\mathbf{u}}_g$. Convert to elements with $\mu_\odot$.

WMPL's `wmpl.Trajectory.Orbit.calcOrbit` implements this method and is MIT licensed. WMPL is not on PyPI, so it will be used only as an external reference, not as a dependency.

**2. Numerical (default)**:

1. Start from the ECEF state at the top of the luminous trajectory and convert it to ICRS. Integrate backwards through the upper atmosphere (drag above ~90 km is negligible for Hamburg; check this).
2. Integrate backwards with REBOUND + ASSIST (DE440, Sun, planets, Moon, GR) for about 30 days, well outside Earth's Hill sphere.
3. Take the heliocentric osculating elements there.
4. Repeat for Monte Carlo clones drawn from the trajectory uncertainty ($v_\infty$, radiant, start point) to get element distributions.

`assist` installs from PyPI. `reboundx` does not build on native Windows, but ASSIST already includes GR and Earth harmonics, so it is not needed.

## Classification

### NEO Group (CNEOS)

| Group | Condition |
|---|---|
| Atira | $a<1$ AU, $Q<0.983$ AU |
| Aten | $a<1$ AU, $Q>0.983$ AU |
| Apollo | $a>1$ AU, $q<1.017$ AU |
| Amor | $a>1$ AU, $1.017<q<1.3$ AU |

### Tisserand Parameter with Respect to Jupiter

$$
T_J = \frac{a_J}{a} + 2\cos i\,\sqrt{\frac{a}{a_J}\,(1-e^2)},\qquad a_J = 5.2026\ \text{AU}
$$

$T_J>3$ means an asteroidal orbit, and $2<T_J<3$ a Jupiter-family comet orbit. Hamburg has $T_J = 2.99$: dynamically on the boundary, compositionally an ordinary chondrite. This is why population models assign it a large "JFC" probability even though it is almost certainly asteroidal. The classification should report the composition prior alongside the dynamical result.

### Resonances

The main-belt escape routes in semi-major axis, from $a = a_J (p/q)^{2/3}$ for the Jupiter mean-motion resonances:

| Resonance | $a$ [AU] | Notes |
|---|---|---|
| ν6 secular | ~2.1 at low $i$ | Inner-belt edge; main source of ordinary chondrites |
| 4:1 | 2.065 | Inner edge, near ν6 |
| 3:1 | 2.501 | Kirkwood gap; inner/middle belt boundary |
| 5:2 | 2.824 | Middle/outer belt boundary |
| 7:3 | 2.957 | Outer belt |
| 2:1 | 3.277 | Hecuba gap; outer edge |

A delivered meteoroid has been pumped to high $e$ inside the resonance and then drifted. Its current $a$ (2.73 for Hamburg, between the 3:1 and the 5:2) is suggestive but does not settle the question. The probabilistic models below do that.

### Escape-Route Probabilities

| Model | Size range | Sources | Availability |
|---|---|---|---|
| Granvik et al. (2016, 2018) | 17 < H < 25 | ν6, 3:1, 5:2, 2:1, Hungaria, Phocaea, JFC | Lookup grid (Δa 0.1 AU, Δe 0.04, Δi 4°, ΔH 0.25) at mv.helsinki.fi/home/mgranvik/data/Granvik+_2018_Icarus/ |
| NEOMOD 2/3 (Nesvorný et al. 2023–24) | 15 < H < 28 | 12 sources, adds 7:3, 8:3, 9:4, 11:5, inner belt | `input_neomod2.dat` + Fortran query, boulder.swri.edu/~davidn/NEOMOD_Simulator/ |
| Deam et al. (2025, accepted in AJ) | ~1 cm to 0.5 m (H ≈ 34.5–41.5) | ν6, 3:1, 5:2, 2:1, inner belt, JFC | Python `query_source.py` + `prediction_grid.csv`, doi:10.5281/zenodo.17809512 |
| METEOMOD (Brož et al. 2024) | ~1 m | 52 asteroid families | No public data |

Hamburg was 0.3–0.5 m across, so H ≈ 34–35. This is outside the Granvik and NEOMOD grids, which have to be extrapolated. The Deam et al. model is calibrated on 1202 Global Fireball Observatory fireballs in exactly this size range, so it is the primary choice. Granvik 2018 and NEOMOD are used for comparison with published results. Granvik & Brown (2018) show that the result is driven by the smallest bodies in the model, and that speed precision better than ~0.1 km/s does not sharpen it.

Published Hamburg values for checking (Brown et al. 2019):

| Model | 3:1 | JFC | 5:2 | ν6 | Others |
|---|---|---|---|---|---|
| Granvik et al. (2016) | 36 ± 8 % | 35 ± 14 % | 16 ± 8 % | 12 ± 3 % | ≪ 1 % |
| Granvik et al. (2018) | ≈ unchanged | 56 ± 8 % | ≈ 1 % | ≈ unchanged | ≪ 1 % |

Brown et al. conclude that Hamburg most likely came from the middle-to-outer belt, with no single dominant escape route. A link to (6) Hebe is possible but "problematic".

## Orbit Monte Carlo (analytic method)

`mf.orbit_monte_carlo` draws clones of the trajectory: the end point stays fixed, the radiant is turned by Gaussian offsets in elevation and azimuth, and the entry speed changes. Each clone is reduced with the Ceplecha (1987) method. With Brown et al.'s best-estimate errors (±0.29°, ±1.2°, ±0.05 km/s), 10000 clones (`scripts/studies/hamburg_summary.py`, figure `orbit_uncertainty.png`) give:

| | Clones, median ± sd | Brown et al. 2019 |
|---|---|---|
| $a$ [AU] | 2.725 ± 0.055 | 2.73 ± 0.05 |
| $e$ | 0.660 ± 0.007 | 0.661 ± 0.006 |
| $i$ [°] | 0.60 ± 0.13 | 0.604 ± 0.11 |
| $\Omega$ [°] | 296.414 ± 0.060 | 296.421 ± 0.03 |
| $\omega$ [°] | 211.69 ± 0.40 | 211.65 ± 0.3 |
| $q$ / $Q$ [AU] | 0.926 ± 0.001 / 4.52 ± 0.11 | 0.926 ± 0.001 / 4.5 ± 0.1 |
| $T_J$ | 2.997 ± 0.036 | 2.99 ± 0.003 |

- The trajectory errors reproduce Brown et al.'s element errors, except $\Omega$ (twice as wide) and $T_J$ (ten times as wide). $T_J$ follows $a$ ($\partial T_J/\partial a \approx -0.5$), so ±0.05 AU in $a$ cannot give ±0.003 in $T_J$.
- The speed moves $a$ and $e$ together; the azimuth drives $i$ and $\Omega$.
- All clones are Apollos. 54% have $T_J < 3$, so the orbit cannot be called asteroidal or cometary from $T_J$ alone.
- The present $a$ lies between the 3:1 (−0.22 AU) and 5:2 (+0.10 AU) resonances in 96% of the clones (mid belt). That is a label, not an origin: escape-route probabilities need the NEO model (next section). Brown et al. give 3:1 36%, JFC 35%, 5:2 16%, ν6 12%.

## Planned Output

For each fall:

- **Elements** with their Monte Carlo distribution, compared with the published values.
- **NEO group and $T_J$.**
- **$(a,e)$ and $(a,i)$ maps** with the main belt, the Kirkwood gaps, the ν6 boundary, the $q = 1.017$ AU Apollo line and the $T_J = 3$ curve, showing the meteoroid's orbit cloud.
- **Escape-route probabilities** from each model, propagated through the orbit uncertainty by querying every clone.

## References

- Brown, P. G. et al. (2019). The Hamburg meteorite fall: Fireball trajectory, orbit, and dynamics. *MAPS* 54(9), 2027–2045. doi:10.1111/maps.13368
- Brož, M. et al. (2024). Young asteroid families as the primary source of meteorites. *Nature* 634, 566.
- Ceplecha, Z. (1987). *Bull. Astron. Inst. Czechosl.* 38, 222.
- Clark, D. L. & Wiegert, P. A. (2011). A numerical comparison with the Ceplecha analytical meteoroid orbit determination method. *MAPS* 46, 1217–1225. doi:10.1111/j.1945-5100.2011.01226.x
- Deam, S. et al. (2025). arXiv:2512.17191 (accepted in *AJ*). Code: doi:10.5281/zenodo.17809512
- Dmitriev, V., Lupovka, V. & Gritsevich, M. (2015). *PSS* 117, 223–235. doi:10.1016/j.pss.2015.06.015
- Granvik, M. et al. (2016). Super-catastrophic disruption of asteroids at small perihelion distances. *Nature* 530, 303.
- Granvik, M. et al. (2018). Debiased orbit and absolute-magnitude distributions for near-Earth objects. *Icarus* 312, 181–207. doi:10.1016/j.icarus.2018.04.018
- Granvik, M. & Brown, P. G. (2018). Identification of meteorite source regions in the Solar System. *Icarus* 311, 271–287. doi:10.1016/j.icarus.2018.04.012
- Heck, P. R. et al. (2020). *MAPS* 55(11), 2341–2359. doi:10.1111/maps.13584
- Jansen-Sturgeon, T., Sansom, E. K. & Bland, P. A. (2019). *MAPS* 54, 2149–2162. doi:10.1111/maps.13376
- Nesvorný, D. et al. (2023). NEOMOD. *AJ* 166, 55.
- Vida, D. et al. (2020). *MNRAS* 491, 2688. doi:10.1093/mnras/stz3160 (WMPL)
