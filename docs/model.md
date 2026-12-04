# Model Summary

## Overview

This is a condensed version of the model in the bachelor thesis *Numerical model of the trajectory of meteoroids* (O. Cayon, ESEIAAT-UPC, January 2020), whose MATLAB code has two parts: `HamburgMeteorite` (trajectory) and `Orbit_calculation` (backward-integration orbit).

The model does two separate jobs:

1. **Dark-flight / strewn-field model.** It integrates a point-mass meteoroid through the atmosphere in the Earth-fixed frame, using the single-body drag and ablation equations. It also includes discrete fragmentation, a wind profile and an atmosphere model. The output is the ground-impact location, mass and speed of every surviving fragment.
2. **Orbit model.** It converts the observed entry state (position, velocity, epoch) into heliocentric Keplerian elements of the pre-encounter orbit, using a two-body Sun–meteoroid approximation.

Validation case: the Hamburg (Michigan) fall, 2018-01-17 01:08:29 UT, against Brown et al. (2019).

Where the code differs from the thesis text, this page describes the **code**, because the code produced the reported results. Each such difference is marked with ⚠ and covered in [review.md](review.md). The ⚠ items have since been fixed in MeteorFall, one commit per finding; the [Fix Log](review.md#fix-log) lists each change and its effect. The thesis code as described here is preserved by the tag `thesis-reproduction`.

## Pipeline

```
observed entry state ──► ECEF initial state ──► integrate fragment (RK45, events)
   (t0, P1, P2, v0)                                     │
                                                        ├─ m < 1 g ............ drop fragment
                                                        ├─ h = h_ground ........ store impact
                                                        └─ ρa v² = S_frag ...... fragmentation event
                                                                │
                                                                └─► child fragments ──► recurse
observed entry state ──► Earth-rotation + gravity correction ──► ECI ──► ecliptic
                     ──► + Earth state (DE430) ──► Keplerian elements
```

## Reference Frames

| Frame | Use | Definition |
|---|---|---|
| ECEF | Trajectory integration | Origin at Earth centre, z to North pole, x to Greenwich meridian, co-rotating |
| Geodetic (WGS 84) | Input / output coordinates | Latitude φ, longitude λ, height h |
| ENU | Wind | Local East–North–Up tangent frame |
| ECI (equatorial, J2000) | Orbit | x to vernal equinox, z to celestial North pole |
| ECI (ecliptic, J2000) | Orbit | ECI rotated about x by the obliquity ε |
| Heliocentric ecliptic | Orbit | Ecliptic axes, origin at the Sun (⚠ the code uses the Solar System Barycentre) |

Equatorial-to-ecliptic rotation (passive):

$$
\mathbf{r}_\text{ecl} = R_x(\varepsilon)\,\mathbf{r}_\text{eq},\qquad
R_x(\varepsilon)=\begin{bmatrix}1&0&0\\0&\cos\varepsilon&\sin\varepsilon\\0&-\sin\varepsilon&\cos\varepsilon\end{bmatrix},\quad \varepsilon=\varepsilon_{J2000}\approx 23.439^\circ
$$

## Equations of Motion

The state is $\mathbf{y} = [\mathbf{r}, \mathbf{v}, m]$ in ECEF, where $\mathbf{v}$ is the velocity relative to the ground and $\boldsymbol{\Omega}_E = \omega_E\hat{\mathbf{z}}$.

$$
\frac{d\mathbf{r}}{dt} = \mathbf{v}
$$

$$
\frac{d\mathbf{v}}{dt} =
\underbrace{-K\rho_a m^{-1/3}\,|\mathbf{v}_r|\,\mathbf{v}_r}_{\text{drag}}
\;\underbrace{-\,\frac{GM_E}{|\mathbf{r}|^3}\mathbf{r}}_{\text{gravity}}
\;\underbrace{-\,2\boldsymbol{\Omega}_E\times\mathbf{v}}_{\text{Coriolis}}
\;\underbrace{-\,\boldsymbol{\Omega}_E\times(\boldsymbol{\Omega}_E\times\mathbf{r})}_{\text{centrifugal}}
$$

$$
\frac{dm}{dt} = -K\sigma\rho_a\, m^{2/3}\,|\mathbf{v}_r|^3
$$

Here $\mathbf{v}_r = \mathbf{v} - \mathbf{w}$ is the velocity relative to the air and $\mathbf{w}$ is the wind in ECEF.

⚠ The code subtracts the wind from the state before it builds the derivative. As a result, the **position** also advances with $\mathbf{v}-\mathbf{w}$, and the drag magnitude uses $|\mathbf{v}|$ instead of $|\mathbf{v}_r|$ (review finding R1).

### Coefficients

The drag and mass-loss equations come from momentum and energy balances on the swept air column. The cross-section is $S = A\,(m/\rho_m)^{2/3}$, where $A$ is a shape factor (1.21 for a sphere).

$$
m\frac{dv}{dt} = -\Gamma\rho_a S v^2,\qquad
\frac{dm}{dt} = -\frac{\Lambda}{2Q}\rho_a S v^3
$$

These collapse into the two observable coefficients of Ceplecha & ReVelle:

| Symbol | Definition | Name | Hamburg value |
|---|---|---|---|
| $K$ | $\Gamma A \rho_m^{-2/3}$, with $\Gamma = C_D/2$ | Shape–density coefficient | 0.0046 (SI) |
| $\sigma$ | $\Lambda / (2Q\Gamma)$ | Ablation coefficient | 0.004 s² km⁻² = 4×10⁻⁹ s² m⁻² |

The ablation equation assumes that radiation and heat conduction are negligible below the height of intensive evaporation (~110–130 km), so all incoming energy goes into ablation. The mass is the *dynamic* mass of the leading fragment. Continuous fragmentation (spallation) is folded into $\sigma$.

### Constants (as coded)

| Quantity | Value | Note |
|---|---|---|
| $G$, $M_E$ | 6.67×10⁻¹¹, 5.9722×10²⁴ kg | Point-mass gravity, no J2 |
| $\omega_E$ | $2\pi/86400$ rad s⁻¹ | ⚠ Solar day, not sidereal (R7) |
| Ground altitude | 260 m | Event at $h=260$ m |
| Minimum fragment mass | 1 g | Smaller fragments are dropped |

## Atmosphere

Three models were compared from 0 to 120 km: US Standard Atmosphere 1976 (COESA), ISA and NRLMSISE-00. COESA and NRLMSISE-00 give nearly the same density, but NRLMSISE-00 gives a more realistic temperature above 84 km. The model uses **NRLMSISE-00 total mass density**, evaluated at the local position for the fall date and time.

⚠ The thesis says solar and geomagnetic indices were downloaded automatically. However, the MATLAB call passes none, so the defaults F10.7 = 150 and Ap = 4 apply (R6).

## Wind

The thesis model is described below. The Python port adds ERA5 (hourly, 0.25°, heights from the geopotential) as the automated wind source: see [wind.md](wind.md). The Monte Carlo also draws one error of the whole profile per run (speed factor and east/north offset; [wind.md](wind.md#wind-error)).

- **Source:** NOAA GFS 0.5° analyses from NOMADS, on pressure levels (1–1000 hPa for $u, v$ and 100–1000 hPa for the vertical component), at 00 and 06 UT on the fall date.
- **Profile:** a single vertical profile at the observed **end point** of the luminous trajectory (42.451° N, 83.857° W). It is sampled every 500 m from 0 to 30 km. Each altitude maps to pressure through COESA $p(z)$, the profile is interpolated linearly in space (`interp3`) and in time between the two analyses, and then rotated from ENU to ECEF.
- **Above 30 km** the wind is zero. The argument is that drag only couples strongly to the wind once $v \lesssim 100$ m/s, which happens below ~25–30 km. (The ERA5 profile of the port goes up to the 1 hPa level, about 48 km, and tapers the wind to zero above it: [wind.md](wind.md), issue #40. The GFS path keeps the thesis top.)
- A per-time-step interpolation along the actual path was tested. It was more than twice as slow, and the 0.5° grid gives almost no spatial variation over the path anyway.

⚠ The GFS vertical component is pressure velocity ω in Pa s⁻¹, but it is used as m s⁻¹ (R5, small effect).

## Fragmentation

The model is a **hybrid discrete fragmentation model**. At each breakup the parent splits into discrete child fragments plus a dust cloud. The children are integrated individually. The dust is not integrated (it is assumed to ablate completely).

**Breakup criterion.** Integration stops when the stagnation (dynamic) pressure reaches the fragment's aerodynamic strength:

$$
\rho_a v^2 \ge S_\text{frag}
$$

Only a rising pressure triggers it (a falling height for a breakup at an observed height). A fragment that starts with its pressure already at or above its strength, or below its trigger height, breaks at once. It does not fly on until the pressure falls back below its strength.

**Strength scaling** (Weibull). Smaller pieces have smaller cracks, so they are stronger:

$$
S_c = S_p\left(\frac{m_p}{m_c}\right)^{\alpha},\qquad \alpha \in [0.1, 0.5]\ \text{(stony bodies)}
$$

**Mass split.** Two variants are coded:

| Variant | File | Rule |
|---|---|---|
| Two fragments (thesis Sec. 4.9) | `fragmentationevent.m` | $m_1 \sim U(0.5,1)\,m_p$; $m_2 \sim U(0,1)(m_p - m_1)$; dust gets the rest |
| $n_f$ fragments (sensitivity study) | `fragmentationeventmf.m` | Draw $m_i \sim U(0,1)\,(m_p - \sum_{j<i} m_j)$ in sequence with a 1.1 g floor; dust gets the rest |

⚠ The final `propagate_all.m` calls the $n_f$ variant with $n_f = 2$. The 2-fragment variant appears to be the one behind the thesis baseline (R8).

**Separation velocity.** The secondary fragments receive a lateral velocity perpendicular to the parent velocity. It follows the Passey & Melosh (1980) scaling:

$$
V_T = \sqrt{C\,\frac{r_1}{r_2}\,\frac{\rho_a}{\rho_m}}\;V
$$

$C$ comes from the normalised separation velocities of Laurence & Deiterding (2011), which show the "shock-wave surfing" peak at radius ratio $r_2/r_1 \approx 0.45$–0.5. The data are tabulated for Ma = 4, 6, 10 and 25 and interpolated linearly in Mach number. Outside the tabulated ratio range $V_T = 0$. The azimuth of $V_T$ in the perpendicular plane is random. The largest fragment's velocity follows from conservation of momentum, with the dust kept at the parent velocity:

$$
m_1\mathbf{V}_1 + \sum_{i\ge 2} m_i\mathbf{V}_i + m_\text{dust}\mathbf{V}_p = m_p\mathbf{V}_p
$$

⚠ The code uses $V_T=\sqrt{C_\text{tab}}\sqrt{\rho_a/\rho_m}\,V$, drops $r_1/r_2$, looks up the table by **mass** ratio rather than radius ratio, and draws the azimuth from a biased distribution (R3, R4).

**Dispersion floor (MeteorFall, [#3](https://github.com/ocayon/MeteorFall/issues/3)).** The Laurence & Deiterding tables describe two touching spheres. Below a radius ratio of 0.2 (Mach 10 and 25 tables; 0.4 at Mach 4–6) they give no speed at all: the smaller sphere stays in the larger one's shock layer. At meteor speeds that covers every fragment under about 1 % of the main body's mass ($0.2^3$), so most fragments of a power-law event left with no sideways speed. A breaking meteoroid is a cloud of fragments, though, and the cloud spreads sideways as a whole (Passey & Melosh 1980; Artemieva & Shuvalov 1996, 2001; thesis Sec. 4.9). MeteorFall therefore gives each fragment the larger of the two-sphere value and the equal-size Passey–Melosh speed:

$$
V_T = \max\!\left(\hat V_\text{LD}\!\left(\tfrac{r_2}{r_1}, \text{Ma}\right),\ \sqrt{C}\right)\sqrt{\frac{\rho_a}{\rho_m}}\;V,\qquad C \sim U(0.02,\ 0.1)\ \text{per fragment}
$$

The floor is **an assumption**. The range of $C$ is the literature range for fragment clouds, and the uniform draw within it is our choice. The floor leaves out the factor $r_1/r_2$ of the thesis form, so small fragments get the same floor as large ones and the floor errs on the low side. For a stony body at 30 km and 15 km/s the floor is 5–11 m/s, and at 50 km it is 1–3 m/s. Each fragment draws $C$ after its azimuth, so a binary split now draws four numbers and an event fragment draws two.

$V$, the Mach number and the direction of $V_T$ come from the parent's velocity **relative to the air** ($\mathbf{v}-\mathbf{w}$), as in the drag. $V_T$ is perpendicular to it, and the kick is added to the ground-relative velocity. The tables and the two-sphere law are kept as they are.

Egal et al. (2025) explain the small Saint-Pierre-le-Viger finds north of the band with ejection angles up to 5° at the flare. 5° is $V_T \approx 0.09\,V$, about 1 km/s at 12 km/s. With the law above that needs $C \sim 10^3$ at 30 km, far outside the range found for fragment clouds, so MeteorFall does not use the 5° ejection angle.

**Eroding fragments** (MeteorFall, not in the thesis; [#2](https://github.com/ocayon/MeteorFall/issues/2)). An observed event may also split off eroding fragments, as MetSim's "EF" entries do (the erosion model of Borovička et al. 2007). An eroding fragment flies like any other, but it loses mass with the ablation coefficient plus an erosion coefficient $\eta$:

$$
\frac{dm}{dt} = -K(\sigma + \eta)\,\rho_a\,m^{2/3}\,|v_r|^3
$$

The share $\sigma/(\sigma+\eta)$ is vapour and gives the fragment's own light. The share $\eta/(\sigma+\eta)$ is shed as grains, which glow on their own. In the light curve the grains of erosion and the dust of a breakup are treated alike: either as a short flare (0.05 s, the default) or as grains that fly and slow down as single bodies, as MetSim's do (`grains="flight"`, `meteorfall.grains`). Grains shed at 70 km glow for about 1.3 s; at 35 km for 0.05 s. The mass budget counts the eroded mass separately (`MassBudget.eroded`).

## Numerical Scheme

- **Integrator:** Dormand–Prince RK45 (`ode45`) with `RelTol = AbsTol = 1e-8`. This was chosen from a convergence study without fragmentation. Each fragment gets a window of up to 1000 s.
- **Events:** ground ($h = 260$ m), mass floor ($m = 1$ g), and breakup ($\rho_a v^2 = S_\text{frag}$). All three are terminal.
- **Fragment tree:** a recursive `propagate_all` integrates each child from the breakup state. Fragment IDs encode the lineage (`1`, `11`, `12`, `121`, …), and each ID has its own strength.
- **Monte Carlo:** the mass split and separation azimuth are random. Results are averaged over 100 runs for the baseline and 10 runs per sensitivity point.
- **Outputs per run:** impact latitude and longitude, mass, speed and time of each fragment reaching the ground, plus the number of breakups.

## Orbit Determination

The model assumes a two-body Sun–meteoroid problem. The geocentric state is reduced to "outside Earth's gravity" by an energy correction, and Earth's heliocentric state is then added to it.

1. **Earth-rotation correction:**

   $$v_E = \frac{2\pi |\mathbf{r}|\cos\varphi}{86400},\qquad \mathbf{v}_c = \mathbf{v} + v_E\,[-\sin\lambda,\ \cos\lambda,\ 0]^T$$

   ⚠ This correction changes only the speed. The direction is still the uncorrected ECEF chord $P_1 \to P_2$ (R12).

2. **Geocentric speed** from energy conservation:

   $$v_g = \sqrt{|\mathbf{v}_c|^2 - \frac{2GM_E}{|\mathbf{r}|}}$$

   ⚠ The code evaluates this at the end point $P_2$ instead of the start point $P_1$ (R13). There is no zenith-attraction correction of the radiant (R12).

3. **Frames:** ECEF → ECI (MATLAB `ecef2eci`) → ecliptic J2000 → add Earth's state from JPL DE430 via SPICE (`ECLIPJ2000`, observer = SSB).

4. **Keplerian elements** from $(\mathbf{r},\mathbf{v})$ with $\mu_\odot = 1.32712440018\times10^{11}$ km³ s⁻² (Curtis, Alg. 4.2): $a, e, i, \Omega, \omega, \nu$.

The model offers two choices for the input state:

- **Initial recording:** the observed state at the first point (83 km).
- **Backward integration:** the trajectory is integrated backwards (no atmosphere above 100 km) to 1000 km altitude, and the same steps are applied to that state. ⚠ This version flips the Coriolis sign and omits the centrifugal term (R14).

## Hamburg Inputs

| Quantity | Value | Source |
|---|---|---|
| Epoch | 2018-01-17 01:08:29 UT | Brown et al. (2019) |
| Start point | 83.02 km, 42.320° N, 83.567° W | Brown et al.; the thesis Table 3 prints 43.320 (typo) |
| End point | 19.73 km, 42.451° N, 83.857° W | Brown et al. |
| Entry speed $v_0$ | 15.83 ± 0.05 km/s | Brown et al. |
| Slope (elevation) / radiant azimuth | 66.14° / 121.56° | Brown et al.; zenith distance ≈ 23.9°. Not used directly: the direction is $P_1\to P_2$ |
| $K$, $\sigma$ | 0.0046 SI, 0.004 s² km⁻² | Brown et al. |
| $\rho_m$ | 3400 kg/m³ | H chondrite |
| $\alpha$ | 0.25 | Range 0.1–0.5 |
| Initial mass $m_0$ | 60–225 kg | ⚠ 150 kg (Sec. 7.1), 60 kg (Table 7), 80 kg (`main.m`) |
| Initial strength $S_1$ | 0.3–0.7 MPa | ⚠ 0.3 MPa (Sec. 7.1), 0.5 MPa (Table 7), 0.53 MPa (`main.m`) |

## Thesis Results

**Strewn field** (100 runs; the 96 saved runs in `results/no_sens` reproduce these numbers exactly):

| Quantity | Simulated | Observed |
|---|---|---|
| Mean impact point | 42.448° N, 83.848° W | 26 recovered fragments, mostly on frozen lakes |
| Fragments reaching ground | 182 per run | 26 recovered |
| Mean fragment mass | 94 g (largest ~0.3 kg) | Largest 102 g, total < 1 kg |
| Total ground mass | ~17 kg per run | ≥ 1 kg (recovery-limited) |

The fragments sort by mass along track: heavier pieces travel further. The thesis reports that recovered fragments of about 100 g fall within ~200 m of the predicted mass–distance line, and that the error grows for lighter pieces. It attributes this to the wind.

**Orbit** (Table 6):

| Element | Backward integration | Initial recording | Brown et al. (2019) |
|---|---|---|---|
| $a$ [AU] | 2.788 | 2.863 | 2.73 ± 0.05 |
| $e$ | 0.6654 | 0.674 | 0.661 ± 0.006 |
| $i$ [°] | 1.238 | 1.41 | 0.604 ± 0.11 |
| $\omega$ [°] | 211.161 | 211.037 | 211.65 ± 0.11 |
| $\Omega$ [°] | 295.997 | 296.041 | 296.421 ± 0.03 |

**Sensitivity** (10 runs per value):

| Parameter (range)             | Effect                                                                                  |
| ----------------------------- | --------------------------------------------------------------------------------------- |
| $\alpha$ (0.1–0.7)            | Strong. Larger α means fewer breakups, heavier fragments and impacts further down-track |
| $S_1$ (0.3–2 MPa)             | Strong, on the number, mass and location of fragments                                   |
| $K$ (0.0025–0.0105)           | Changes fragment number and mass; impact area barely changes                            |
| $\sigma$ (1–8×10⁻⁹ s² m⁻²)    | Changes final mass only; small shift in location                                        |
| $m_0$ (60–225 kg)             | Fragment count doubles; mean mass +~100 g; location almost unchanged                    |
| Dust fraction (10–90 %)       | Changes fragment count only                                                             |
| $n_f$ per breakup (2–8)       | More, smaller fragments; similar footprint                                              |
| Wind ×(0–5), 00 vs 06 UT file | The only parameter that moves the mean ground track; ×4 matched best                    |

## Nomenclature

| Symbol | Meaning | Unit |
|---|---|---|
| $\mathbf{r}, \mathbf{v}$ | ECEF position and ground-relative velocity | m, m/s |
| $\mathbf{w}$ | Wind velocity (ECEF) | m/s |
| $m$, $\rho_m$ | Fragment mass, bulk density | kg, kg/m³ |
| $\rho_a$ | Air density | kg/m³ |
| $\Gamma$, $C_D$ | Drag coefficient ($\Gamma=C_D/2$) | – |
| $\Lambda$, $Q$ | Heat-transfer coefficient, heat of ablation | –, J/kg |
| $A$ | Shape factor $S/V^{2/3}$ | – |
| $K$ | Shape–density coefficient | m² kg⁻²ᐟ³ |
| $\sigma$ | Ablation coefficient | s² m⁻² |
| $S_\text{frag}$ | Aerodynamic (breakup) strength | Pa |
| $\alpha$ | Strength-scaling exponent | – |
| $C$ | Passey–Melosh separation constant | – |
| $v_g$ | Geocentric speed | m/s |
| $a, e, i, \Omega, \omega, \nu$ | Keplerian elements | AU, –, ° |

## References

- Brown, P. G. et al. (2019). The Hamburg meteorite fall: Fireball trajectory, orbit, and dynamics. *Meteoritics & Planetary Science* 54(9).
- Ceplecha, Z. (1987). Geometric, dynamic, orbital and photometric data on meteoroids from photographic fireball networks. *Bull. Astron. Inst. Czechosl.* 38, 222.
- Ceplecha, Z. & ReVelle, D. O. (2005). Fragmentation model of meteoroid motion, mass loss, and radiation in the atmosphere. *Meteoritics & Planetary Science* 40(1).
- Passey, Q. R. & Melosh, H. J. (1980). Effects of atmospheric breakup on crater field formation. *Icarus* 42.
- Laurence, S. J. & Deiterding, R. (2011). Shock-wave surfing. *J. Fluid Mech.* 676.
- Artemieva, N. A. & Shuvalov, V. V. (1996). Interaction of shock waves during the passage of a disrupted meteoroid through the atmosphere. *Shock Waves* 5, 359–367.
- Artemieva, N. A. & Shuvalov, V. V. (2001). Motion of a fragmented meteoroid through the planetary atmosphere. *J. Geophys. Res.* 106(E2), 3297–3309.
- Egal, A. et al. (2025). Catastrophic disruption of asteroid 2023 CX1 and implications for planetary defence. *Nature Astronomy* 9, 1624.
- Wheeler, L. F., Register, P. J. & Mathias, D. L. (2017). A fragment-cloud model for asteroid breakup and atmospheric energy deposition. *Icarus* 295.
- Curtis, H. D. (2010). *Orbital Mechanics for Engineering Students*, Ch. 4. Butterworth-Heinemann.
