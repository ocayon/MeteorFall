# Review of the Thesis Model and MATLAB Code

## Overview

This page reviews the 2020 MATLAB code (`D:\TFG\PROGRAMA\HamburgMeteorite`, with `Orbit_calculation` for the backward-integration orbit) against the thesis text summarised in [model.md](model.md). Findings are ranked by their expected effect on the results. Each one records the file, what goes wrong, the expected effect, and the fix planned for the Python port.

**Reproduction target.** The 96 runs saved in `HamburgMeteorite/results/no_sens/sim_*.mat` reproduce thesis Table 5 exactly: 182 fragments, 0.0938 kg mean fragment mass, mean impact point 42.448° N / 83.848° W. The port reproduced them with the bugs left in (tag `thesis-reproduction`, [reproduction.md](reproduction.md)). The fixes then went in one commit at a time, each measured against the 26 recovered meteorites with `scripts/studies/hamburg_summary.py`.

## Findings: Trajectory Model

### R1. Wind subtraction also changes the position equation (high)

`odefcn.m` overwrites `Y(4:6) = Y(4:6) - v_wind` and *then* returns `dYdt(1:3) = Y(4:6)`. This makes the position advance with the air-relative velocity $\mathbf{v}-\mathbf{w}$ instead of the ground velocity $\mathbf{v}$. The Coriolis term also uses $\mathbf{v}-\mathbf{w}$, and the drag magnitude uses `VM` $=|\mathbf{v}|$ (ground speed) instead of $|\mathbf{v}-\mathbf{w}|$.

- **Effect.** For a uniform wind, $\mathbf{u}=\mathbf{v}-\mathbf{w}$ obeys almost the same equation as the no-wind velocity, and the position integrates $\mathbf{u}$. The wind drift therefore cancels to first order. What wind signal remains comes from vertical shear and the $|\mathbf{v}|$ mismatch. The dark-flight drift should be of order $\bar w\,t_\text{fall}$, which is kilometres for 10–20 m/s winds over several minutes of fall. This is consistent with the thesis finding that "wind × 4" fits the strewn field best, and with the conclusion that the wind is the main error source.
- **Fix.** $\dot{\mathbf{r}}=\mathbf{v}$, drag $\propto|\mathbf{v}_r|\mathbf{v}_r$, Coriolis on $\mathbf{v}$. Check numerically: a no-drag-shear test with a uniform wind must shift the impact point by about $\int w\,dt$.

### R2. Strength scaling causes cascading re-fragmentation (high, model)

The largest child gets $m_1\sim U(0.5,1)\,m_p$, so its new strength is only $(m_p/m_1)^{0.25}\in[1.00,1.19]\,S_p$. The dynamic pressure keeps rising until peak deceleration, so the leading fragment breaks again within fractions of a second, many times over. Every breakup sheds a secondary that survives on its own.

- **Effect.** About 187 breakups and 182 ground fragments per run, with about 17 kg on the ground per run (from the saved runs). Compare 26 recovered fragments totalling < 1 kg, although recovery is incomplete. The thesis blames the dust fraction, but the dominant cause is this cascade.
- **Fix options.** (a) A fragmentation-cloud or Ceplecha–ReVelle style model with prescribed breakup heights or pressures taken from the light curve. Brown et al. report the breakup pressures. (b) Weibull strength scaling on the *largest* fragment with a minimum mass-loss fraction per event. (c) Calibrate against the observed breakup altitudes before predicting the strewn field.

### R3. Separation-velocity law is implemented inconsistently (medium)

`fragmentationevent*.m` look up the Laurence & Deiterding curves with `rel = m2/m1`. Those curves are functions of the **radius** ratio, $r_2/r_1=(m_2/m_1)^{1/3}$. Most mass ratios fall below the first tabulated point (0.2), which forces $C = 0$ (no lateral velocity). The code also uses $V_T = \sqrt{C_\text{tab}}\sqrt{\rho_a/\rho_m}\,V$, while the thesis uses $V_T=\sqrt{C\,(r_1/r_2)\,\rho_a/\rho_m}\,V$. The tabulated quantity is a *normalised velocity*, not $C$.

- **Effect.** The lateral spread of the strewn field is underpredicted for most fragments and overpredicted near the "surfing" peak.
- **Fix.** Look up by radius ratio. Re-read Laurence & Deiterding (2011) for the exact normalisation and apply it once. Add a unit test against their Fig. 20 values.

### R4. Biased separation direction (medium)

The direction is built from `dir(1:2) = rand` (only positive values, in ECEF x/y) and solved for z so that it is perpendicular to $\mathbf{v}_p$. This covers only part of the perpendicular circle, with a non-uniform density, so all secondaries are pushed towards one side.

- **Effect.** A systematic cross-track offset of the strewn field.
- **Fix.** Draw a uniform azimuth $\psi\sim U(0,2\pi)$ in an orthonormal basis perpendicular to $\mathbf{v}_p$.

### R5. Vertical wind units (low)

The GFS vertical component (`wind_vert`, 100–1000 hPa) has values of ~0.01–0.2 at the site. This is pressure velocity ω in Pa s⁻¹, but the code uses it as w in m s⁻¹. The correct conversion is $w\approx-\omega/(\rho g)$, which has the opposite sign and is up to about 7× smaller at mid levels.

- **Fix.** Convert, or ignore vertical wind (its effect is negligible).

### R6. NRLMSISE-00 solar inputs (low)

`atmosnrlmsise00` is called without flux inputs, so F10.7 = F10.7A = 150 and Ap = 4 are used. January 2018 was near solar minimum (F10.7 ≈ 70). This has little effect below 90 km, but the thesis text claims that the NOAA indices were used.

- **Fix.** Use `pymsis` with the actual space-weather file.

### R7. Constants (low)

- $\omega_E = 2\pi/86400$ uses the solar day. The sidereal value is $7.2921\times10^{-5}$ rad/s.
- $G = 6.67\times10^{-11}$ is used with $M_E$. Use $GM_E = 3.986004\times10^{14}$ m³ s⁻² directly.
- The ground is a constant 260 m. Use a DEM or at least the local lake and terrain height.

### R8. Parameter provenance (process)

The baseline parameters disagree between the thesis text, Table 7 and `main.m`:

| Parameter | Sec. 7.1 | Table 7 | `main.m` |
|---|---|---|---|
| $m_0$ | 150 kg | 60 kg | 80 kg |
| $S_1$ | 0.3 MPa | 0.5 MPa | 0.53 MPa |

The final `propagate_all.m` calls `fragmentationeventmf` (the $n_f$ variant), while the baseline results predate it. The port must pin which combination produced `results/no_sens`. Matching the saved fragment-count and mass distributions should be enough to tell them apart.

### R9. Silent loss of fragments and edge cases (low–medium)

- A breakup is detected afterwards with `abs(P_f) < 1e-3` Pa. When the event location is less accurate than that, the fragment is neither split nor recorded.
- Fragments still airborne after the 1000 s window are dropped.
- `C` is undefined for Ma < 4 and at exactly Ma = 4, 6, 10 or 25, so the run errors or reuses a stale value.
- The 1.1 g floor in `fragmentationeventmf` can create mass when the remaining mass is small.

There is no mass budget check (ground + dust + ablated = $m_0$).

- **Fix.** Return the triggering event index from the solver. Track the mass budget and assert that it closes.

### R10. Performance (low)

Symbolic `solve` runs inside every fragmentation event (for three linear equations). NRLMSISE-00 is evaluated on every right-hand-side call, and every fragment is plotted inside the integrator. Together these explain the "several minutes per run".

- **Fix.** Solve in closed form, pre-tabulate $\rho(h)$ on a fine grid for the event (lat/lon variation is negligible over 30 km), and keep plotting outside the solver. Runs should drop to seconds, which makes a proper Monte Carlo practical.

### R11. Statistics of the comparison (method)

- Ten runs per sensitivity point is too few given the run-to-run spread in fragment count.
- The mean impact point is a poor metric for an elongated, mass-sorted strewn field. Compare the **mass vs along-track distance** relation and the cross-track offset against the 26 recovered fragments instead.

### R17. Constant drag coefficient through dark flight (medium)

The drag uses one shape-density coefficient $K = \Gamma A \rho_m^{-2/3}$ from entry to the ground. $K$ (0.0046, Brown et al.'s fit) describes the hypersonic luminous flight. Below Mach 4 the drag coefficient of a body falls: Ceplecha (1987, Sec. 13) tabulates $\Gamma(M)$ from 0.58 at Mach 4 to 0.50 at Mach 1 and 0.33 at Mach 0.2. With the hypersonic value, dark-flight stones fall too slowly (terminal speed ∝ $\Gamma^{-1/2}$) and drift too long in the wind.

- **Fix.** Multiply $K$ by $\Gamma(M)/\Gamma(4)$ from Ceplecha's table, with $M$ from the air-relative speed and the NRLMSISE-00 temperature. Above Mach 4 nothing changes, so the luminous flight and the calibrated flares stay as they are. Ablation does not change either: $\sigma \propto 1/\Gamma$, so $K\sigma$ is independent of $\Gamma$.

## Findings: Orbit Model

### R12. Radiant not corrected for Earth rotation or zenith attraction (high)

`orbit_elem.m` applies the Earth-rotation correction to the speed (`v0 = norm(v_ecef)`). It then takes the direction from `ecef2eci(P2) - ecef2eci(P1)` at the same epoch, which is the uncorrected ground-relative direction. It also never applies the zenith-attraction correction, the bending of the trajectory by Earth's gravity (Ceplecha 1987).

- **Effect.** For Hamburg ($v_\infty$ = 15.83 km/s, $v_g$ = 11.1 km/s, zenith distance ≈ 24°), zenith attraction is estimated at about 4°: $\Delta z = 2\arctan\!\left(\frac{v-v_g}{v+v_g}\tan\frac{z}{2}\right)$. Rotation shifts the direction by up to about 1.2°. Brown et al. (2019, Table 3) give the net result of the full reduction: the apparent radiant (α, δ) = (72.83°, 27.37°) moves to the geocentric radiant (74.29°, 24.71°), a **2.97°** shift that the thesis code never applies. For a near-ecliptic orbit, this explains why $i$ comes out at 1.2–1.4° against 0.60 ± 0.11°, and why $\Omega$ and $\omega$ miss by 0.4–0.5°. $a$ and $e$ depend mostly on $v_g$, which is why they agree to within about 2–5%.
- **Fix.** Either apply the full Ceplecha (1987) reduction (rotation-corrected velocity vector, then $v_g$, then zenith-attraction-corrected radiant), or better, integrate backwards numerically (see below).

### R13. Geocentric speed evaluated at the wrong point (low–medium)

`vg = sqrt(v0^2 - 2GM/|r_ecef2|)` uses the **end** point (19.7 km), but `v0` belongs to the start point (83 km). This changes $v_g$ by about 50 m/s, which matters at the 0.01 AU level in $a$.

### R14. Backward-integration variant has wrong fictitious forces (medium)

`Orbit_calculation/odefcn.m` uses $+2\omega v_y$ / $-2\omega v_x$ with the opposite sign and drops the centrifugal term. Integrating with `tspan = [0, -2000]` does not require changing the right-hand side. It also uses $V_0$ = 15.7 km/s, epoch 01:08:00, $m_0$ = 60 kg and $K$ = 0.006, which differ from the baseline. It stops at 1000 km, still deep in Earth's potential well, and then applies the same R12/R13 reduction to a chord between two output points.

### R15. Barycentre instead of Sun (low)

Earth's state is taken relative to the SSB (`observer = '0'`), but the elements use $\mu_\odot$. The Sun–SSB offset is about 0.005–0.01 AU and about 10 m/s. Use `observer = 'SUN'`.

### R16. Heliocentric position of the meteoroid (low)

The heliocentric position is the Earth's plus the geocentric position of the trajectory start point. Ceplecha (1987, Eqs. 41 and 48), which Brown et al. followed, places the meteoroid at the Earth itself, so that the node is the solar longitude. The velocity is the same in both. The node is ill-conditioned at low inclination: for Hamburg ($i$ = 0.6°) the start point lies 2500 km off the ecliptic plane, which moves $\Omega$ by 0.09°, three times the ±0.03° that Brown et al. quote. Neither position is exact (the meteoroid was nowhere near either while outside the Earth's sphere of influence); the numerical orbit of orbit v2 removes the choice. Use the Earth's position, as the method being compared with does.

### Model assumption to revisit

Thesis Sec. 5 assumes that "the orbit of the meteoroid intersects the orbit of the Earth, meaning that the Earth's gravity does not have a significant effect". That reasoning does not hold: Earth's gravity is exactly what the $v_g$ and zenith-attraction corrections remove. For a slow (~11 km/s geocentric) meteoroid, the Earth–Moon perturbations during the ~1–2 days inside the Hill sphere are not negligible either. The standard modern approach is to integrate the state numerically backwards with Sun, planets and Moon (e.g. REBOUND/ASSIST) for a few days, to well outside the Hill sphere, and to read the osculating heliocentric elements there. Monte Carlo sampling of the trajectory uncertainty then gives element uncertainties to compare with Brown et al.

Hamburg is the worst case for the analytic shortcut. Clark & Wiegert (2011) found that the Ceplecha method can be off in $\Omega$ by up to 0.15°, most strongly at low inclination. Jansen-Sturgeon et al. (2019) found the largest analytic-vs-numerical differences for slow meteoroids. Hamburg is both ($i$ = 0.6°, $v_g$ = 11.1 km/s). Brown et al. used the Ceplecha (1987) analytic method, so their $\Omega$ uncertainty of ±0.03° is probably optimistic. A numerical orbit in the port is therefore a genuine check, not just a reproduction. See [source_region.md](source_region.md).

## Fix Log

Each fix is one commit that starts with its finding number, in the order below. Effects come from `scripts/studies/hamburg_summary.py` (33 runs, seed 2020) and refer to fragments of 1–110 g. The recovered meteorites in that range have a median along-track position of −0.53 km, a mean cross-track position of −0.39 km and a cross-track spread of 0.44 km. Orbit effects are compared with Brown et al. (2019).

| Finding | Change | Effect on the Hamburg results |
|---|---|---|
| R1 | Position advances with the ground velocity; drag, ablation and breakup use the air-relative velocity | Median along-track −1.26 → −5.94 km, mean cross-track −0.17 → −1.11 km, cross-track spread 0.02 → 0.48 km. Unbroken-body wind drift 0.07 → 0.48 km |
| R4 | Lateral direction drawn with a uniform azimuth around the parent velocity | None measurable yet (mean cross-track −1.11 → −1.12 km): with R3 still present almost every secondary gets zero lateral speed |
| R3 | Table looked up by radius ratio; $V_T=\hat V_T\sqrt{\rho_a/\rho_m}\,V$ with the tabulated normalised velocity used once | Secondaries without lateral speed 71 % → 12 %, mean lateral speed 2.9 → 7.6 m/s (one run). Field statistics unchanged within noise (cross-track spread 0.487 → 0.488 km): breakups occur at 34–48 km, where drag damps a few m/s quickly, so the wind dominates the spread |
| R9 | Separation table defined at all Mach numbers; fragments born below 1 g not integrated; 3600 s window with a warning on timeout; mass budget | Ground fragments per run 183.2 → 183.6 (gram-sized fragments that timed out after 1000 s now land); field unchanged. The budget of one run shows where the 150 kg go: 11.5 kg ground, 10.1 kg ablated, 128.4 kg dust (R2) |
| R5 | GFS pressure velocity converted, $w=-\omega/(\rho g)$; pressure levels placed at geometric (not geopotential) height | Vertical wind max 0.16 → 0.02 m/s; horizontal wind changes ≤ 0.66 m/s (27 km). Field unchanged (median along-track −6.01 → −5.99 km) |
| R6 | NRLMSISE-00 driven by the observed indices (F10.7 = 71.1, F10.7A = 71.5, Ap ≈ 1) instead of 150/150/4 | Density −0.33 % below 60 km, +0.9 % at 80 km. Unbroken-body impact +11 m along-track; field unchanged within noise |
| R7 | Sidereal rotation rate and IERS GM⊕ | Impact points move by < 2 m; orbit $a$ −0.002 AU, angles < 0.002°. The ground stays at 260 m: a DEM and the geoid (≈ −35 m in Michigan) are left for the terrain and wind update |
| R15 | Earth's heliocentric state (Earth − Sun) instead of barycentric, with $\mu_\odot$ | $a$ 2.862 → 2.781 AU, $e$ 0.674 → 0.666, $\Omega$ 296.04 → 296.57°, $\omega$ 211.04 → 210.41°, $i$ unchanged. Brown et al.: 2.73, 0.661, 296.42°, 211.65°, 0.60° |
| R13 | $v_g$ evaluated at the start point (83 km), where the entry speed was measured | $v_g$ +54 m/s; $a$ 2.781 → 2.812 AU, $e$ 0.666 → 0.669; angles change < 0.03° |
| R12 | Ceplecha (1987) reduction: rotation correction applied to the velocity vector, zenith attraction (Δz = 3.97°) | Geocentric radiant (74.33°, 24.69°), $v_g$ = 11.105 km/s (Brown: 74.29°, 24.71°, 11.1 km/s). Orbit $a$ 2.812 → 2.726 AU, $e$ 0.669 → 0.660, $i$ 1.414 → 0.596°, $\Omega$ 296.569 → 296.506°, $\omega$ 210.429 → 211.589°: all within Brown et al.'s 1σ except $\Omega$ (0.085° off, ±0.03° quoted) |
| R16 | Meteoroid placed at the Earth's position (Ceplecha 1987, Eq. 41), not at the trajectory start point | $\Omega$ 296.506 → 296.413°, $\omega$ 211.589 → 211.679°; $a$, $e$, $i$ change < 0.001. All five elements now within Brown et al.'s 1σ ($\Omega$ 0.008° off) |
| R17 | Drag coefficient follows Ceplecha's $\Gamma(M)$ below Mach 4 | Calibrated case with GFS wind: median along −5.74 → −4.33 km, mass sorting 3.36 → 2.77 km per decade, cross spread 0.43 → 0.35 km; calm air −0.44 → −0.29 km. The wind drift shrinks by a quarter; flare heights and ground mass are unchanged |

Not fixed as code changes:

- **R2** (cascade) is a modelling choice, not a bug; it is the subject of fragmentation v2 below.
- **R8** (parameters) and **R10** (performance) were settled by the port and the reproduction.
- **R11** (statistics) is addressed by the 33-run sets and the comparison with the recovered meteorites.
- **R14** belongs to the backward-integration code, which was not ported; the numerical orbit of orbit v2 replaces it.

**Where the strewn field stands.** After R1 the 1–110 g fragments land about 5.5 km up-track (east-south-east) of the recoveries. Two causes contribute:

- GFS blows eastwards at 12–34 m/s between 10 and 25 km, against the direction of flight.
- The cascade (R2) releases the fragments at 34–48 km, whereas Brown et al. released them at the endpoint and the flares (19.7–24.1 km).

With radiosonde winds interpolated to 03 UT, Brown et al. matched the 10–100 g finds; only the gram-sized Bass Lake finds lie several km west of their prediction. (The R1 commit message overstates this as "the same offset".) The thesis result was closer to the finds only because R1 cancelled the wind.

A release-height test separates the causes. Single fragments of 5, 20 and 100 g are taken off the unbroken 150 kg body as it passes a given height:

| Release height | Speed at release | 5 g | 20 g | 100 g |
|---|---|---|---|---|
| 38 km (typical cascade breakup) | 15.3 km/s | −11.1 km | −7.9 km | −4.7 km |
| 24 km (first flare) | 11.7 km/s | −6.5 km | −4.6 km | −2.5 km |
| 20 km (endpoint) | 9.0 km/s | −4.5 km | −3.0 km | −1.3 km |

Values are the along-track impact position; the recoveries' median is −0.5 km. The release height accounts for about 5 km of the offset. The rest points to the deceleration: the model body still moves at 9 km/s at the observed endpoint, where Brown et al. released fragments at about 3 km/s (end of luminous flight). Fitting the mass, shape coefficient and breakups to the observed deceleration and flares (fragmentation v2) and better winds come next.

**Calibrated fragmentation (event model).** `mf.hamburg_2018_calibrated()` replaces the cascade with the fragmentation events Brown et al. observed: 225 kg (their best fit); a minor event at 0.3 MPa (48 km, ~1 %); flare 1 at 5.6 MPa (onset 26.5 km, ~50 % to dust); flare 2, terminal, at 6.7 MPa (onset ~24 km against 22.6 km observed, > 90 % to dust). The model body reaches 7 MPa after flare 1 only in some runs, so flare 2 is set slightly below Brown et al.'s "> 7 MPa". 100 runs each, fragments of 1–110 g:

| Fragmentation, wind | Breakups | Ground [kg] | Largest [kg] | Median along [km] | Mean cross [km] | Cross spread [km] | Along per decade [km] |
|---|---|---|---|---|---|---|---|
| Thesis cascade, GFS 01:08 UT | 189 | 17.3 | 0.28 | −5.88 | −1.11 | 0.49 | 4.77 |
| Thesis cascade, GFS 03 UT | 189 | 17.3 | 0.28 | −5.65 | −0.03 | 0.27 | 4.65 |
| Thesis cascade, calm | 189 | 17.4 | 0.28 | −1.16 | −0.05 | 0.01 | 1.82 |
| Calibrated, GFS 01:08 UT | 3 | 2.2 | 0.41 | −5.74 | −0.78 | 0.43 | 3.36 |
| Calibrated, GFS 03 UT | 3 | 2.2 | 0.41 | −5.46 | +0.48 | 0.37 | 3.25 |
| Calibrated, calm | 3 | 2.2 | 0.41 | −0.44 | −0.05 | 0.01 | 0.99 |
| Recovered (Brown et al., Table 4) | | | | −0.53 | −0.39 | 0.44 | 0.72 |

- The calibrated fragmentation matches the flare heights, the end mass (2.2 kg on the ground against Brown et al.'s ~1 kg) and, without wind, the along-track position and the mass sorting of the finds.
- With wind, the field moves 5.3 km up-track. The wind is needed (it gives the observed cross-track spread, and the wind time moves the field across the track as Brown et al. found), but its along-track drift is too large. Brown et al. report the same: "the finds of tens of gram-sized fragments on Bass Lake are several kilometers west of our prediction from the endpoint release".
- What is left is dark flight. R17 (Mach-dependent drag) removes a quarter of the drift: with GFS at 01:08 UT the median moves to −4.33 km (03 UT: −4.12 km; calm: −0.29 km), the mass sorting to 2.77 km per decade. The remaining ~3.8 km points to the wind (GFS, 6-hourly, 0.5°; ERA5 next) and to the fragment shapes (lower-drag shapes fall faster), both to be sampled in the Monte Carlo.

**Comparison at the finds.** The recovered meteorites are not a complete sample: the search covered frozen lakes and some fields, and small stones are rarely found. A model stone where nothing was found is therefore no evidence against the model; the medians above treat the finds as if they were complete. The fairer test asks, for each find of 1 g or more, whether the model puts stones within 250 m of it and of what mass (`mf.compare_finds`, `mf.FindScore`; 100 runs, R17 included):

| Fragmentation, wind | Finds covered | Runs with a stone there | Median log₁₀(m_find / m_model) | Median \|·\| |
|---|---|---|---|---|
| Thesis cascade, GFS 01:08 UT | 32 % | 29 % | −1.21 | 1.21 |
| Thesis cascade, GFS 03 UT | 0 % | 0 % | – | – |
| Thesis cascade, calm | 41 % | 41 % | −0.87 | 0.87 |
| Calibrated, GFS 01:08 UT | 55 % | 19 % | −0.92 | 0.92 |
| Calibrated, GFS 03 UT | 18 % | 6 % | −1.84 | 1.84 |
| Calibrated, calm | 41 % | 40 % | −0.03 | 0.56 |

Where the meteorites were found, the calibrated model with GFS wind lands stones about 8 times heavier than the finds (300–400 g at the end-point projection, where 20–60 g were found): its mass sorting is shifted up-track. Without wind the masses agree (−0.03 decades), but nothing spreads the stones across the track. The wind direction and spread are needed; its along-track drift is too strong.

**Monte Carlo with the uncertain inputs sampled.** `mf.FallUncertainty` draws, for each run, the trajectory within Brown et al.'s errors, one wind scenario (GFS interpolated to 01:08, 01:30, 02:00, 02:30 or 03:00 UT, since when the wind changed is not known), a factor of 0.95–1.05 on the event pressures and, for each fragment, a factor of 0.67–1.33 on $K$ for its shape (0.67 is a sphere; the upper end is an assumption). `scripts/hamburg_monte_carlo.py` (now `scripts/analyse.py hamburg_2018`), 1000 runs in 47 s; 2 runs were discarded because the main body never reached the pressure-triggered terminal flare (superseded by the height-anchored flares below).

- Field of 1–110 g stones: median along −4.11 km (finds −0.53), cross spread 0.48 km (0.44).
- At the finds: 82 % are covered by at least one run, 15 % of runs put a stone within 250 m, and the stones there are 7 times heavier than the finds (median log₁₀ ratio −0.83). Later wind times do worse (03 UT: −1.19).
- The sampled inputs widen the field but do not move it: the median along-track position varies by 0.65 km from run to run, driven mostly by the event pressures (r = +0.27). The 3.6 km offset is systematic.

What would close it (100 runs each, calibrated case, GFS 01:08 UT):

| Change | Median along [km] | Runs with a stone at a find | Median log₁₀(m_find / m_model) |
|---|---|---|---|
| None | −4.33 | 19 % | −0.92 |
| Fragments with sphere drag ($K$ × 0.67) | −2.85 | 38 % | −0.40 |
| Wind × 0.7 | −3.13 | 28 % | −0.65 |
| Wind × 0.5 | −2.32 | 33 % | −0.81 |
| Wind × 0.5 and sphere drag | −1.28 | 47 % | −0.29 |

The fragments' drag is the strongest lever: $K$ is fitted to the main body ($\Gamma A$ = 1.04, 1.5 times a sphere's), and smaller stones may be more compact. The wind is the other: GFS may overstate the headwind at 10–25 km. ERA5 does not remove the offset (median −4.57 km with ERA5 against −4.33 km with GFS; [wind.md](wind.md)), so the wind source is not the cause; radiosondes remain to be checked; falls with stone shapes and dark-flight data (Novo Mesto, Murrili, see [validation_data.md](validation_data.md)) can constrain the drag of fragments.

**Flares anchored at their observed heights (current state).** The fragments of the pressure-triggered case stopped glowing (slowed below 3 km/s) at a median of 22.9 km, while the luminous trajectory was observed down to 19.73 km: flare 2 fired at ~24 km instead of 22.6 km, so the stones began their dark flight too high. `FragmentationEvent.height_m` now triggers an event when the main body descends through its observed height, and `mf.hamburg_2018_calibrated()` places the three events at 48, 26.5 and 22.6 km. Without any fitting, the model's dynamic pressures there are 0.30, 5.6 and 7.2 MPa, as Brown et al. report (~0.3, > 5, > 7 MPa), and its fragments glow down to a median of 20.1 km (lowest 19.2 km; `meteorfall.diagnostics.luminous_end`). No run needs discarding any more.

The Monte Carlo (`scripts/analyse.py hamburg_2018`, 1000 runs in 37 s, ERA5 at the fall time and every half hour to 03 UT, event heights ±300 m, fragment shapes $K$ × 0.67–1.33):

| | Model | Finds |
|---|---|---|
| Median along-track, 1–110 g | −3.91 km | −0.53 km |
| Mean cross-track | −0.37 km | −0.39 km |
| Cross-track spread | 0.49 km | 0.44 km |
| Finds covered by at least one run | 86 % | |
| Runs with a stone within 250 m of a find | 21 % (36 % with the wind at the fall time) | |
| Median log₁₀(m_find / m_model) at the finds | −0.67 (stones 4.7 × too heavy) | |

The cross-track position and spread match; along the track the stones still land about 3.4 km short of the finds, although they are now released at the observed heights and speeds. Brown et al.'s independent dark-flight model shows the same ("the finds of tens of gram-sized fragments on Bass Lake are several kilometers west of our prediction from the endpoint release"), so the remaining offset is in the dark flight common to both models, or in the data (trajectory end point, winds). The wind at the fall time matches better than later winds (−0.62 against −1.06 decades at 03 UT), unlike Brown et al.'s radiosonde result. Novo Mesto ([novo_mesto.md](novo_mesto.md)) rules out the drag of the fragments: MeteorFall's dark flight agrees with the published one within 300 m, and there plain spheres released where the fragments were seen to separate land near the finds, while Hamburg's stones would need less drag than a sphere.

## Thesis Text Errata

- Table 3 gives the start latitude as 43.320° N. The code and the geometry (28 km ground track) give **42.320° N**.
- Eq. 1 ($R_x$) and Eqs. 22–23 (separation law) are typeset ambiguously. [model.md](model.md) states them unambiguously.
- Sec. 4.7 says NOAA solar indices were used (see R6).
- Sec. 4.8 calls the GFS vertical component m/s (see R5).

## Python Port Plan

1. **Port** (done). One-to-one translation with `scipy.integrate.solve_ivp` (RK45, events), `pymsis` (NRLMSISE-00), `erfa`/`astropy` (ITRS → GCRS) and `jplephem` (DE430/DE440).
2. **Reproduce** (done, tag `thesis-reproduction`). Same fragment tree as the MATLAB code for the same random draws; `results/no_sens` statistics and Table 6 matched. The bugs are not kept behind switches: the tag preserves the faithful port.
3. **Fixes** (done). R1, R3–R7, R9, R12, R13, R15 and R16, one commit each, with their effect in the Fix Log.
4. **Orbit v2.** Backward N-body integration with Monte Carlo uncertainty. Validate against Brown et al. (2019) and at least one more well-observed fall. This also removes the choice of position behind R16, which moves $\Omega$ by 0.09°.
5. **Source region.** Add the Tisserand parameter $T_J$, the NEO group (Atira/Aten/Apollo/Amor), the nearest resonances in $(a, e, i)$, and source-region probabilities from a NEO population model. This is the "which belt did it come from" map; see [source_region.md](source_region.md).
6. **Fragmentation v2** (event model done). `MeteoroidProperties.events` prescribes the observed fragmentation events of the main body (dynamic pressure, dust fraction, shed fragments with a power-law mass distribution); without events the thesis cascade (R2) runs as before. Calibrated on Hamburg (above). Next: sample the event parameters in the Monte Carlo, and extend to more falls ([validation_data.md](validation_data.md)).
7. **Wind v2** (ERA5 done, [wind.md](wind.md)). Replace GFS (6-hourly, 0.5°) with ERA5 (hourly, 0.25°, 37 levels up to 1 hPa) via `cdsapi`, so the wind no longer stops at 30 km. Cross-check against the White Lake, MI radiosondes that Brown et al. used for dark flight. Add a DEM for the ground height.
8. **Turbulence and wind uncertainty in the Monte Carlo** (a correlated error per run done, issue #4, [wind.md](wind.md#wind-error)).
   - Draw a wind perturbation per run, correlated in altitude, e.g. Gaussian with a ~1 km correlation length and an amplitude from radiosonde-minus-analysis statistics. Done in its simplest form: one speed factor and one east/north offset for the whole profile, sizes from the literature (`mf.WindError`).
   - Sample the spread between analyses or ensemble members (ERA5 EDA, GEFS).
   - Small-scale turbulence acting on the falling fragments can then be added as a random acceleration (Ornstein–Uhlenbeck).
9. **Speed** (compiled integrator done). Runs are parallel across CPU cores, one fall per process. `meteorfall.integrator` is a numba port of the RK45 algorithm and event location of `solve_ivp` (`IntegrationSettings(solver="numba")`, the default; `solver="scipy"` keeps the readable reference path). It gives the same fragment tree as SciPy, with end points within centimetres, and the same Monte Carlo statistics.

   | Hamburg baseline, 12-CPU laptop | SciPy | numba |
   |---|---|---|
   | One unbroken trajectory | 63 ms | 0.7 ms |
   | One fall (~190 breakups), one process | ~20 s | 0.18 s |
   | 33 falls, 11 worker processes | 175 s | 6 s (mostly worker start-up) |
   | 1000 falls, 11 worker processes | – | 49 s |

   The rest is not needed for speed any more, only for physics: fewer integrations per fall come with fragmentation v2 (R2), which cuts the cascade of ~190 breakups.
