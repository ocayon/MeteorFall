# Winchcombe (2021): an Out-of-Sample Fall

Winchcombe is a fall added after the model freeze (tag `freeze-2026-12`). Nothing in `src/` was changed. No input
was chosen by looking at where the meteorites lie or at their masses; the finds were compared only at the end. Case:
[`data/winchcombe_2021/`](../data/winchcombe_2021/README.md); full results of the headline variant:
[`results/winchcombe_2021/report.md`](../results/winchcombe_2021/report.md).

Winchcombe is a CM2 carbonaceous chondrite. Sixteen UK cameras saw a 13.9 km/s fireball at a 41.9° slope from
90.6 km to 27.6 km. The 12.5 kg body lost most of its mass at 0.08–0.1 MPa and broke for the last time near 35 km.
602 g was recovered at ten sites along an 8.5 km × 0.6 km east–west strip. The main mass (319.5 g) fell on a
driveway in Winchcombe, at the east end (McMullan et al. 2024; Russell et al. 2024).

## Inputs

| Input | Value | Source |
|---|---|---|
| Trajectory | 90.599 km at 51.870970° N, 3.109378° W, 21:54:15.883 UTC → 27.554 km at 51.940114° N, 2.096335° W (+ geoid height N = +52 / +49 m); radiant azimuth 263.342°, elevation 41.919° (ground-fixed, at the begin point), through the end point; 13.547 km/s (ground-fixed) | McMullan et al. (2024), Table 2; WMPL reports in the Zenodo record |
| Trajectory errors | 0.046° in azimuth, 0.029° in elevation, 10 m/s | Table 2 |
| Meteoroid | 12.5 kg, 2100 kg/m³, σ = 0.005 kg/MJ, Γ = 0.8, A = 1.21 (K = 0.005903, 1.38 × a sphere's K) | Table 3 |
| Fragmentation | Nine eroding fragments at 65.3–40.8 km (0.2–46 % of the main body, erosion coefficients 0.05–1.5 kg/MJ), dust (28 %) at 35.1 km, three fragments (25 % together) at 34.9 km; heights drawn ± 300 m | Table 4 |
| Shapes | Shed fragments 1.0–2.0 × a sphere's K | Project standard (#43) |
| Wind | ERA5 at the fall time, default wind error | |
| Finds | The ten sites of Table 1, 601.9 g, coordinates to 0.001° | Russell et al. (2024) |
| Reference orbit | Table 5 (1σ formal) | McMullan et al. (2024) |

**What was approximated or assumed.**

- **Frame and speed.** Table 2 gives a ground-fixed azimuth and altitude, the frame the case expects. This was
  checked before any run. On that radiant through the observed end point, the model's line comes in at the end
  from azimuth 264.139°, elevation 41.290°. The paper's own dark-flight configuration in the data record starts
  from 264.143° and 41.296°. Table 2's speed (13.86 km/s) is the dynamic model's speed at 180 km (Table 3). The
  case uses the ground-fixed initial speed of the WMPL solution behind the radiant (13.547 km/s).
- **Two WMPL solutions.** The begin and end points come from the solution with all points. The radiant and the
  speed come from the solution above 35 km, which the paper used for its orbit. Table 2 combines them the same way.
- **Heights.** WMPL's heights are above the EGM96 geoid. N (+49 to +52 m) is added to the trajectory and to the
  event heights.
- **The last event can be read two ways.** Table 4 lists "3× F, 25 %, 0.144 kg" at 34.9 km. The table's own
  bookkeeping needs 0.144 kg for the three fragments together, so that the main body can end at 0.35 kg. Its
  meteorites column ("3 × 0.12" kg) and the text ("three ≈100 g fragments") need 0.144 kg each. Both readings
  cannot hold: 3 × 0.12 + 0.35 kg is more than the 0.58 kg of the main body. The headline follows the bookkeeping.
  The alternative `three_fragments_each_25pct` sheds 75 %. Both were fixed before the finds were compared.
- **One drag per body.** The paper used Γ = 1.0 above 66 km, 0.8 between, and 0.55 below 35.1 km, fitted to the
  end velocity. MeteorFall has one K per body, so the main body keeps Γ = 0.8 (1.38 × a sphere) to the ground.
- **Ablation.** σ = 0.005 kg/MJ for the main body and for the three shed fragments. The paper used < 0.0001 kg/MJ
  above 66 km and 0.04 kg/MJ for released fragments. MeteorFall can give a separate σ to eroding fragments only,
  so they get 0.04 kg/MJ and the three fragments do not.
- **No entry-mass error.** The paper gives none, so the mass is not drawn.
- **Event height range.** ± 300 m, as for Hamburg and Žďár. The paper gives no error for its manual model.
- **Class defaults.** None is used: density, ablation, K and the events are all given. The CM strengths in
  `data/materials.json` come partly from this fall, so using them here would have been circular.
- **Finds.** The coordinates are published to 0.001° (± 56 m north–south, ± 34 m east–west) to protect the
  homeowners. The main mass and a 20.6 g piece that bounced about 10 m share one rounded position; they are two
  finds, as in Table 1.

## Result

![Strewn field: model stones of 1000 runs against the ten finds](../results/winchcombe_2021/figures/strewn_field.png)

| 1000 runs | Headline (`published`) | Alternative (3 × 0.144 kg) | Finds |
|---|---|---|---|
| Share of runs with a stone within 250 m of a find (mean over finds) | **4.3 %** | 4.1 % | |
| Finds with a model stone within 250 m in some run | 70 % (7 of 10) | 70 % | |
| Median along track, stones of 1–320 g | +1.71 km | +4.21 km | +3.46 km |
| Mean / spread (sd) across track | +0.17 / 0.69 km | +0.16 / 0.59 km | +0.13 / 0.22 km |
| Along-track shift per decade of mass | 3.77 km | 3.97 km | 3.45 km |
| Model mass at the finds (median) | 2.4 × found | 6.7 × found | |
| Stones of the found masses, model minus finds | −1.38 km along, −0.23 km across | −1.46 km, −0.43 km | |
| Largest stone; where it lands (along) | 353 g; +6.95 km (6.49–7.43) | 121 g; +4.37 km | 319.5 g at +8.33 km |
| Stones and mass on the ground per run | 4.8; 0.471 kg | 4.8; 0.471 kg | 10 sites; 0.602 kg |
| Luminous end | 28.2 km | 28.7 km | 27.55 km (27.60 km above the ellipsoid) |

Along-track positions are measured from below the end point, positive in the direction of flight (east, azimuth
84°). Across-track is positive to the left (north). Ranges are 10–90 % over runs.

- **The model rarely puts a stone where a find is.** On average a find has a model stone within 250 m in 4.3 % of
  the runs. At Hamburg, Košice and Žďár the figure is 21–50 % ([wide_priors.md](wide_priors.md)). Seven of the ten
  finds have one in some run; the two largest (160 g and the 319.5 g main mass) and the 20.6 g piece beside the
  main mass never do.
- **The small finds lie where the model drops its three fragments.** Each run sheds three fragments of about 39 g
  at 34.9 km. They land at +0.5 to +3.9 km along the track, the stretch where the seven finds of 5–20 g lie
  (+0.5 to +3.7 km). Each of these finds has a model stone within 250 m in 4–8 % of the runs. The model's stones
  there are 2.4 times the found mass.
- **The main body falls 1.4 km short.** The model's main body ends at 353 g, close to the 319.5 g main mass. It
  lands at +6.95 km along (6.49–7.43 km), 1.4 km up-track and 0.2 km south of the main mass. No model stone lands
  beyond +7.6 km. The main body's drag is 1.38 times a sphere's K. The paper fitted a lower drag below 35 km
  (Γ = 0.55, 0.95 × a sphere), which MeteorFall cannot give a body for only part of its flight. The model also
  slows below 3 km/s at 28.2 km, 0.6 km above the observed end, which points the same way.
- **The model has no stone between 40 g and 350 g.** The 160 g stone found at Rushbury House (+5.9 km) has no
  counterpart in the headline. The alternative makes four stones of about 120 g that land at +2.8 to +6.2 km. It
  covers the 160 g find in 9 % of the runs and the small finds in 0–10 %, and its stones are 6.7 times heavier
  than those found. Neither variant reaches the main mass.
- **Across the track the model is right on average but too wide.** The mean across-track position matches
  (+0.17 against +0.13 km). The model's spread (sd 0.69 km) is three times that of the finds (0.22 km).
- **Mass on the ground.** 0.471 kg per run (the main body plus the three fragments, and less than one stone of
  about 1 g), against 0.602 kg found. The paper's own model leaves about 0.35 kg plus 0.144 kg (bookkeeping
  reading).
- **What moves the field.** The east offset of the wind (correlation +0.63 with the median along-track position).
  The other drawn inputs hardly matter (|r| ≤ 0.09). The winds were light: at most 10 m/s from the east near
  0.4 km (McMullan et al., Fig. 11).
- **Stones of about 1 g up-track.** The remnants of the eroding fragments, eroded down to the model's 1 g mass
  floor, land 2–6 km before the end point (0.8 per run). Nothing was found there; Table 4 allows meteorites of up
  to 1 g from the eroding fragments.

![Atmospheric flight of the representative run](../results/winchcombe_2021/figures/atmospheric_trajectory.png)

**Flight.** With the events at their published heights, the model's main body has 12.5, 12.4, 12.3, 12.0, 7.7,
4.04, 3.19, 2.20, 1.47, 0.81 and 0.58 kg before the eleven events, as in Table 4. Its dynamic pressures (0.02–0.60
MPa) agree with Table 4 within 0.03 MPa. Its speeds are 0.1–0.35 km/s lower than Table 4's. Table 4's speeds are
probably inertial: the WMPL solution's initial speed is 13.765 km/s inertial and 13.547 km/s ground-fixed.

## Comparison with the Paper's Dark Flight and with Moscati et al. (2026)

**McMullan et al. (2024)** flew stones of 5 g to 0.8 kg from the observed end point (27.55 km) with WRF winds and
DFN_darkflight. Their shape factor was drawn from a normal distribution centred on A = 1.4 (Sect. 5.2).

- Their fall line passes the main mass for A = 1.4–1.5 and the 160 g stone for A = 1.5–1.7. The 16.5 g stone at
  the solar farm needs A ≈ 2.7, or a release 2–3 km before the end, which the Hullavington video supports.
  MeteorFall releases its three fragments at 34.9 km, 7 km higher than the end point. They then reach the small
  finds with shapes of 1.0–2.0 times a sphere.
- Their fall line is 200 m wide and lies in the middle of the 600 m corridor of the finds. MeteorFall's stones
  spread wider (sd 0.69 km). The spread grows as the mass falls: sd 0.35 km for the main body, 0.56 km for the
  three fragments and 1.05 km for the 1 g remnants.
- The paper gives no hit fraction or distance per find. Its fall line was fitted to the finds by choosing the
  shape of each stone afterwards. MeteorFall's stones carry shapes drawn before the comparison.

**Moscati et al. (2026)** started from Tables 2 and 3 at 90.6 km with their own fragmentation model and GFS winds.
They report that all but two finds (78 %) lie inside their 99.9 % highest-density region. That is a different
measure. MeteorFall draws no probability regions; its nearest counterpart is the share of finds with a model stone
within 250 m in some run, 70 % here. Neither paper reports where the stones of each mass land along the track.

## Orbit

| | Model (Ceplecha 1987) | McMullan et al. (2024), Table 5 | Model − paper |
|---|---|---|---|
| a [AU] | 2.5851 | 2.5855 ± 0.0077 | −0.0004 (0.05σ) |
| e | 0.61827 | 0.6183 ± 0.0011 | −0.00003 (0.03σ) |
| i [°] | 0.4601 | 0.460 ± 0.014 | +0.0001 (0.01σ) |
| Ω [°] | 160.357 | 160.1955 ± 0.0014 | +0.161 (115σ) |
| ω [°] | 351.636 | 351.798 ± 0.018 | −0.162 (9σ) |
| ϖ = Ω + ω [°] | 151.993 | 151.994 | −0.001 |
| q [AU] | 0.986812 | 0.986839 ± 0.000012 | −0.000027 (2.2σ) |
| Q [AU] | 4.1833 | 4.184 ± 0.015 | −0.0007 (0.05σ) |
| T_J | 3.1207 | 3.1207 ± 0.0056 | 0.000 |
| Geocentric radiant | 56.642°, +17.713° | 56.638 ± 0.017°, +17.713 ± 0.069° | +0.004° (0.2σ), 0.000° |
| v_g [km/s] | 8.122 | 8.123 ± 0.013 | −0.001 |

- a, e, i, Q, T_J, the geocentric radiant and v_g agree within 0.2σ. The model's clone spread (a ± 0.010 AU,
  i ± 0.009°, ω ± 0.027°) is close to the published errors.
- Ω and ω are each 0.16° off, in opposite directions; their sum, the longitude of perihelion, agrees to 0.001°.
  At an inclination of 0.46°, the lowest of the falls so far, the node is poorly defined. A small error of the
  analytic method in the direction of the orbit's pole moves the node far along the ecliptic, and ω follows. This
  is the known weakness of the analytic method at low inclination ([#6](https://github.com/ocayon/MeteorFall/issues/6)),
  larger here than at the other falls (0.004–0.10°).
- Apollo orbit; the present semi-major axis lies between the 3:1 and 5:2 resonances, as the paper notes.

## Needs (proposed issues)

- **Drag that changes during the flight.** The paper's main body has Γ = 0.8 above and 0.55 below 35.1 km. The
  case format has one K per body. A K per flight phase, or a new K at an event, would let the case carry the
  paper's end-of-flight drag into the dark flight.
- **Ablation coefficient of shed fragments.** Events can give eroding fragments their own σ, but not the shed
  single-body fragments. The paper gave released fragments 0.04 kg/MJ.
- **Several equal fragments at one event.** Three equal fragments were approximated with `mass_index` 20 on the
  power law. A per-event list of fragment masses (or an "equal" option) would be clearer.
- **Height-dependent ablation coefficient.** The paper uses < 0.0001 kg/MJ above 66 km. This affects the light
  curve more than the strewn field.
- **Release variant next to a meteoroid, and variants without wiping results.** `scripts/analyse.py` empties
  `results/<fall>/` on every run, so the alternative variant's results were kept outside the repository. Its
  numbers are in the table above.
- **Atmospheric-trajectory figure.** In the representative run the figure draws a line along the ground from
  about −3 to +7.5 km. It looks like two tracks joined; not checked.
- **WRF wind.** The paper's WRF profile is in the 677 MB `atmospheric_data.tar` of the data record. A run with it
  would separate the wind error from the model error. It needs a converter from WRF output to the radiosonde
  format `wind.sounding` reads.

## References

- McMullan, S., et al. (2024). The Winchcombe fireball – That lucky survivor. *MAPS* 59, 927–947.
  doi:10.1111/maps.13977 (CC BY; arXiv:2303.12126).
- Devillepoix, H. A. R., McMullan, S., & Vida, D. (2022). Fireball data for the Winchcombe meteorite. Zenodo,
  doi:10.5281/zenodo.6685719 (CC BY 4.0).
- Russell, S. S., et al. (2024, online 2023). Recovery and curation of the Winchcombe (CM2) meteorite. *MAPS* 59,
  973–987. doi:10.1111/maps.13956 (CC BY).
- Moscati, A., et al. (2026). From orbit to ground: pre-impact meteorite strewn field predictions for imminent
  impactors and meteorite recovery. arXiv:2609.01722.
- King, A. J., et al. (2022). The Winchcombe meteorite, a unique and pristine witness from the outer solar system.
  *Science Advances* 8, eabq3925 (cited through McMullan et al.; not opened).
