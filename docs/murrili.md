# Murrili (2015): an Out-of-Sample Fall

Murrili is a fall added after the model freeze (tag `freeze-2026-12`). Nothing in `src/` was changed. No input
was chosen by looking at where the meteorite lies or at its mass; the find was compared only at the end. Case:
[`data/murrili_2015/`](../data/murrili_2015/README.md); full results of the headline variant:
[`results/murrili_2015/report.md`](../results/murrili_2015/report.md).

Murrili is a single 1.68 kg H5 stone, found in the mud of Kati Thanda–Lake Eyre South. Ten Desert Fireball Network
(DFN) cameras saw a steep (68.5°), deep (85 → 18 km) flight with no sign of major fragmentation. Strong westerly
winds near 14 km shaped the dark flight (Sansom et al. 2020; Towner et al. 2022).

## Inputs

| Input | Value | Source |
|---|---|---|
| Trajectory | 84.97 km at 29.29583° S, 137.20841° E, 10:43:45.526 UTC → 17.96 km at 29.26534° S, 137.47817° E (last observed point); 13.68 km/s; the chord between the two points | Sansom et al. (2020), Table 2; heights above WGS84 (Towner et al. 2022, Table 2) |
| Trajectory errors | 0.01° in elevation, 0.027° in azimuth, 90 m/s | Table 2 (formal) |
| Meteoroid (headline `dfn_single_body`) | 38 kg (drawn 31–42.5 kg), K = 0.002625 (sphere, cd = 1, 3500 kg/m³), σ = 0.014 s²/km², no fragmentation | Sansom et al. (2020), Sect. 3.2: the extended Kalman smoother fit of the deceleration |
| Alternative (release) | One stone per run of 1.5–2.3 kg released at the published end state (17.96 km, 3.28 ± 0.21 km/s, azimuth 82.60°, zenith angle 21.80°), shapes 1.0–2.0 × a sphere's K | Towner et al. (2022), Table 2; terminal mass 1.9 ± 0.4 kg, Sansom et al. (2020) |
| Wind | ERA5 at the fall time, default wind error | |
| Find | 1.68 kg at 29.260890° S, 137.537650° E | Sansom et al. (2020), Table 2 |
| Reference orbit | Table 3 (1σ formal) | Sansom et al. (2020) |

**What was approximated or assumed.**

- **The published radiant could not be used as given.** Sansom et al. give the apparent radiant as RA 337.38°,
  Dec −29.38°. This is the direction of the velocity in an inertial frame: the chord plus the Earth's rotation
  gives 337.365°, −29.431°, the paper's whole-trajectory radiant to 0.02°. MeteorFall reads RA/Dec as an
  Earth-fixed radiant, so these values would tilt the path to 66.6° instead of 68.5°. A first 4-run test ran with
  them, and its report also listed the find. The radiant was removed because of the slope, which the paper gives
  directly. The case uses the chord instead. At the end point its direction is azimuth 82.59°, elevation 68.20°,
  the same as Towner et al.'s end state (82.60°, 68.20°).
- **The meteoroid is the paper's single-body model, taken as a whole.** The smoother assumed K and σ and fitted
  the mass. The case keeps all three together, because the deceleration fixes only their combination. The
  apparent σ equals the H class apparent value, the right kind for a body without fragmentation
  ([materials.md](materials.md#ablation-coefficient)). The class density and the model's sphere K were not used.
- **"No fragmentation" is set as an unreachable strength (10¹² Pa).** The model has no switch for a body that
  does not break. In calm air the body meets 5.6 MPa near 21 km, more than the H main range (0.9–5 MPa). The class
  default strength (2.1 MPa) would therefore break it, although the paper saw no major fragmentation.
- **The stone keeps its luminous K to the ground.** MeteorFall draws a shape only for fragments born at a breakup.
  This body never breaks, so the project's 1.0–2.0 × sphere range is not used. Its K is 0.86 times a sphere's in
  MeteorFall's units. This K comes from the paper's pre-recovery assumption, not from the find. However, it lies
  close to the 0.75 × sphere with which Towner et al. matched the find after the fact, and a reviewer may read
  this as tuning.
- **The alternative uses the smoother's terminal mass (1.9 ± 0.4 kg).** It was published as a prediction, and the
  DFN searched with it before the find; it is not derived from the find. It is, however, close to the found
  1.68 kg. Both variants were fixed before the comparison.

## Result

![Model stones of both variants, the ERA5 fall line and the find](figures/murrili_find_comparison.png)

| 1000 runs each | Headline (single body) | Alternative (release at the end state) |
|---|---|---|
| Share of runs with a stone within 250 m of the find | **30 %** | **22 %** |
| Nearest model stone / median distance | 6 m / 327 m | 17 m / 436 m |
| Find minus median model stone, along / across track | −0.31 km / −0.10 km | −0.19 km / +0.21 km |
| Model stones of the find's mass (0.84–3.4 kg) | none | all (1.5–2.3 kg) |
| Model mass at the find (median within 250 m) | 9.4 kg (5.6 × found) | 1.83 kg (1.1 × found) |
| Mass on the ground per run | 9.75 kg (8.5–11.0 kg, 10–90 %) | 1.81 kg (sampled, not a budget) |
| Spread of the stones, along / across (sd) | 0.17 / 0.09 km | 0.39 / 0.20 km |
| Luminous end | 15.2 km (observed 17.96 km) | – (starts at the observed end) |

Along-track positions are measured from below the end point, positive in the direction of flight (east).
Across-track is positive to the left (north). The find lies 5.80 km along and 0.26 km right (south) of the track.

- **Both variants put stones at the find.** The headline does so in 30 % of the runs and the alternative in 22 %.
  For comparison, Hamburg, Košice and Žďár have 21–50 % of the runs at a find, on average over their finds
  ([wide_priors.md](wide_priors.md)).
  With one find, this is one number, not a statistic.
- **The headline stone is too heavy.** With the published K, σ and entry mass, the single body reaches 17.96 km at
  5.9 km/s, not the observed 3.28 km/s. It drops below the luminous speed (3 km/s) only at 15.2 km and lands as one
  stone of 8.5–11 kg. The classical single-body solution agrees: exp(−σ(v0² − v²)/2) = 0.29 at 3.28 km/s, about
  11 kg. The smoother's 1.9 kg comes from a filter whose mass state is not tied to σ. The published parameters
  therefore do not reproduce the published deceleration. The heavy stone still lands at the find, because along
  this fall line the place hardly changes with mass between 1 and 10 kg (below).
- **The alternative's cloud lies 0.2 km south-east of the find.** The find sits at its north-west edge. The
  project's 1.0–2.0 × sphere shape range moves stones south-east along the fall line, and the find lies near the
  sphere end of that range.
- **What moves the stones.** The wind speed factor (correlation +0.86 with the along-track position in the
  headline) and the north offset of the wind (+0.97 with the across-track position). The entry mass moves the
  stone much less (+0.17).

## Comparison with the DFN Prediction and Towner et al. (2022)

A fall line was computed from the published end state in the nominal ERA5 wind, with no errors, for spheres of
0.05–10 kg at 3500 kg/m³. This is the analogue of the DFN's sphere fall line.

| | MeteorFall, ERA5 | DFN, WRF (Sansom et al. 2020; Towner et al. 2022) |
|---|---|---|
| Find from the sphere fall line | 34 m | < 50 m (Sansom); ~40 m (Towner, Sect. 3.5) |
| Find from the 1.68 kg sphere point | 128 m (126 m along the line) | ~100 m along the line (Sansom; Towner, Sect. 3.5); ~400 m with WRF v3.9.1 (Towner, Fig. 10) |
| Sphere mass whose point is nearest the find | 6.2 kg | > 5 kg (WRF v3.9.1; Towner) |
| Line with 0.86 × sphere K (the headline's K) | 32 m from the find; 85 m from 1.68 kg; 4.2 kg | 0.75 × sphere drag: closest approach 44 m (Towner) |
| Line with 2 × sphere K | 158 m from the find (its 10 kg end) | brick and cylinder lines lie further along the same line (Towner, Fig. 7) |

- **MeteorFall with ERA5 reproduces the DFN's prediction with WRF.** The find lies 34 m from the sphere fall
  line, against < 50 m in the paper. Along the line, the find sits 126 m from the 1.68 kg point, against about
  100 m (Sansom; Towner's first runs) or 400 m (Towner's WRF v3.9.1 re-run). In both models the find lies at the
  point where a heavier sphere (5–6 kg) would land.
- **Near the find the fall line folds back.** Stones of 1–10 kg land within 0.1 km of each other along the
  track, and the line runs mostly across it there. Towner et al. noted the same: the plausible masses lie "close
  to the western edge of the fall lines, at the areas of most fall line curvature". This is why the headline's
  9.7 kg stone still lands at the find. It is also why the find constrains the stone's drag only weakly.
- **Towner et al.'s best match**, a sphere with 0.75 times its drag, was fitted to the find. It is not used here.
  The project's range (1.0–2.0 × sphere) has its low end at the sphere. The find therefore lies at the edge of the
  alternative's cloud, not at its centre.
- The DFN's pre-recovery Monte Carlo (1.5–2.3 kg, sphere to rounded brick, ±5 % wind) scattered over about
  400 × 200 m (Towner et al., Fig. 8). MeteorFall's alternative scatters over about 1.0 × 0.5 km (10–90 %). Its
  default wind error (speed × 0.85–1.15, ±2 m/s) is wider than ±5 %.

## Orbit

| | Model (Ceplecha 1987) | Sansom et al. (2020), Table 3 | Model − paper |
|---|---|---|---|
| a [AU] | 2.5174 | 2.521 ± 0.075 | −0.004 (0.05σ) |
| e | 0.6087 | 0.609 ± 0.012 | −0.0003 (0.03σ) |
| i [°] | 3.338 | 3.32 ± 0.060 | +0.018 (0.3σ) |
| Ω [°] | 64.672 | 64.7420 ± 0.0033 | −0.070 (21σ) |
| ω [°] | 354.566 | 354.557 ± 0.039 | +0.009 (0.2σ) |
| q [AU] | 0.985102 | 0.9851196 ± 0.000006 | −0.000017 (2.9σ) |
| Q [AU] | 4.050 | 4.06 ± 0.15 | −0.010 (0.07σ) |
| T_J | 3.169 | 3.16 | +0.009 |
| Geocentric radiant | 330.63°, −28.63° | 330.68 ± 0.15°, −28.561 ± 0.027° | −0.05° (0.3σ), −0.07° (2.6σ) |
| v_g [km/s] | 8.244 | 8.245 ± 0.142 | −0.001 |

- a, e, i, ω and Q agree within 0.3σ, and v_g to 1 m/s. The model's clone spread (a ± 0.080 AU, i ± 0.064°,
  ω ± 0.040°) matches the published errors.
- The node is 0.070° off. That is 21 times the paper's formal error, but it lies within the 0.01–0.09° offset the
  analytic method shows at low inclination ([status.md](status.md), [#6](https://github.com/ocayon/MeteorFall/issues/6)).
  q and the declination of the geocentric radiant (2.6–2.9σ against tiny formal errors) are the same small offset.
- The paper computed its orbit from the upper-trajectory radiant (above 60 km). The chord used here is the whole
  trajectory, which differs from it by 0.056° (Sect. 4).
- Apollo orbit with T_J = 3.17; the present semi-major axis lies just inside the 3:1 resonance (+0.02 AU), as
  the paper notes.

## Needs (proposed issues)

- **A body that does not break.** A switch for "no fragmentation" (instead of a strength of 10¹² Pa), and a shape
  draw (drag factor) for a main body that reaches the ground unbroken. At present only fragments born at a
  breakup get the 1.0–2.0 × sphere range.
- **Fit the entry mass to the deceleration.** Without a published light curve, the only dynamic input here is a
  mass fitted by a filter that does not reproduce the deceleration when integrated. A fit of m0 (or K m^(−1/3)) to
  the end speed or the length–time data would make single-body cases consistent. This is related to [#1](https://github.com/ocayon/MeteorFall/issues/1), which fits light curves.
- **Inertial-frame radiants.** The DFN publishes the radiant of the inertial velocity. The case format reads
  RA/Dec as Earth-fixed, and nothing warns when the radiant and the two points disagree by 1.9°. Options: a
  `frame` key in `observation.radiant`, or a check against the chord.
- **Release variant next to a meteoroid.** `scripts/analyse.py` always runs the full flight when a meteoroid is
  given, so the alternative had to be run with the library on an edited copy of the case.
- **Report statistics when every model stone is heavier than the largest find.** The mass range of the
  statistics ends at the largest find (1.68 kg), so the headline's medians and its mass-matched offsets are NaN.
  `summary.json` then contains `NaN`, which is not strict JSON. The release mode also does not save each
  stone's drag factor in `results.npz`.

## References

- Sansom, E. K., et al. (2020). Murrili meteorite's fall and recovery from Kati Thanda. *MAPS* 55, 2157–2168.
  doi:10.1111/maps.13566 (arXiv:2006.07151).
- Towner, M. C., et al. (2022). Dark-flight estimates of meteorite fall positions: issues and a case study using
  the Murrili meteorite fall. *PSJ* 3, 44. doi:10.3847/PSJ/ac3df5 (arXiv:2108.04397).
- Meteoritical Bulletin Database, entry "Murrili": not read (HTTP 403 to scripted requests); needs a manual
  download, though no input depends on it.
