# Reproduction of the Thesis Results

## Overview

The Python port was checked against the original MATLAB code before any fix was applied. This was a one-off check: the commit tagged `thesis-reproduction` holds the faithful port and its tests. Later commits fix the findings of [review.md](review.md) and deliberately change the results.

The MATLAB code was rerun on MATLAB R2024b through the harness in `reference/matlab/`. The harness copies the thesis code to a temporary folder and overrides five files:

| Override | Why |
|---|---|
| `earthposition.m` | SPICE path (the original pointed at the old laptop) |
| `propagate1.m` | Logs each fragment instead of plotting it |
| `propagate_all.m` | Selects the 2-fragment routine used for the baseline |
| `wind_data.m` | `load` into a struct; in R2024b `wind` is a toolbox function |
| `rand.m` | Replays a stored sequence so Python can use the same draws |

The outputs are stored in `data/hamburg_2018/matlab_reference/`.

## Baseline Configuration

The 96 runs saved by the thesis code in `results/no_sens` reproduce Table 5 exactly. Their statistics match the `stagn_p/300000` sensitivity runs, which fixes the baseline as $m_0$ = 150 kg and $S_1$ = 0.3 MPa (thesis Sec. 7.1), with the 2-fragment model, $K$ = 0.0046, $\sigma$ = 4×10⁻⁹ s² m⁻² and $\alpha$ = 0.25. The values in Table 7 and `main.m` were later sensitivity baselines.

## Results

| Check | Python vs MATLAB |
|---|---|
| Geodetic → ECEF | < 1 nm |
| US76 pressure (`atmoscoesa`) | 7×10⁻¹⁵ relative |
| NRLMSISE-00 density, 0–150 km | ≤ 6.5×10⁻⁶ relative |
| Wind profile, 0–30 km | ≤ 5×10⁻⁶ m/s |
| Earth state (DE430) | 0.5 m, 10⁻¹⁰ km/s |
| Orbit, Table 6 "initial recording" | identical to 10⁻⁵ in all elements |
| Single 150 kg body, no fragmentation | impact within 0.2 m, 4 ms, 0.2 g |
| Full fall, same random draws | same 429-fragment tree in the same order; 214 breakups, 202 ground fragments, total ground mass 18.1910 kg in both; fragment end points median 0.13 m apart |
| Monte Carlo vs the 96 saved runs | fragment count, breakups, mean mass and mean impact point within 4 standard errors |

The backward-integration orbit (Table 6, first column) was reproduced by the MATLAB harness (a = 2.788, e = 0.6654, i = 1.238°, ω = 211.162°, Ω = 295.997°). It was not ported, because it is replaced by the numerical orbit determination planned in [source_region.md](source_region.md).

Two small undocumented behaviours of the thesis code came out of the comparison:

- MATLAB `atmoscoesa` takes geopotential height, but the wind model passes geometric height. The pressure levels of the wind profile are therefore shifted by ~140 m at 30 km.
- The saved sensitivity runs contain an older `orbit_elem.m` result (a = 3.254 AU, e = 0.714), which differs from the final Table 6 (a = 2.864 AU).

## Run Time

Same machine; MATLAB R2024b vs Python 3.13 (SciPy RK45, same tolerances).

| Case | MATLAB | Python | Speed-up |
|---|---|---|---|
| Single trajectory, no fragmentation, with wind | 0.89 s | 0.05 s | ~18× |
| Full baseline fall (214 breakups) | 254.9 s | 20.2 s | ~13× |
| Orbit (initial recording) | 1.33 s | < 0.1 s | > 10× |

Most of the MATLAB time went into calling NRLMSISE-00 at every right-hand-side and event evaluation, and into the symbolic `solve` at each breakup. The port tabulates the atmosphere once per fall and solves the momentum balance in closed form.
