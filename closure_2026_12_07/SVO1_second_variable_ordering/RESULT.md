# SVO1 RESULT: no listed second variable puts the class misses on one line; the frozen word is NOT EVALUABLE (control)

Criteria `FROZEN_CRITERIA.md` (52b0c9c827, committed alone first). Departure D1 (`DEPARTURES.md`, d1c651dfbd, post
result, committed alone before use). Run `python3 -I -B svo1.py` (about 5 s); numbers in `svo1.out`, `svo1.json`.
Record data only, no fetch. Diagnostic: nothing adopted, re-graded or relabelled. NOT BLIND to the class misses or to
QX20 / CDT1 / QX11 / QX18; blind only to the within-class slopes.

## Words

| | canonical | alt |
|---|---|---|
| **as frozen** | **NOT EVALUABLE**: the planted mock fails T2 in D | **NOT EVALUABLE**: the same |
| beside it, under D1 (post result) | NO LISTED VARIABLE ORDERS THE MISSES | NO LISTED VARIABLE ORDERS THE MISSES |
| matched-input row | **SAME INPUT, DIFFERENT MISS** | **SAME INPUT, DIFFERENT MISS** |

Why the frozen word is NOT EVALUABLE: the mock (r = 0.30 x X4 + noise) returns beta +0.327 +- 0.040 (0.68 sigma from
0.30, fine) and passes T1, but D's own slope +0.295 +- 0.010 sits 0.032 from beta against a frozen tolerance of 2 s_D =
0.020 that ignores sigma(beta). D1 widens it to 2 sqrt(s_k^2 + sigma_beta^2); the mock then passes.

The verdict on the question does not depend on that. **Every variable fails T1 on both footings**, on form B's r and
on the law-only r: no single line r = alpha + beta X leaves all three class means within 0.10 dex. T2 is never reached.

## Reproduction gate (all pass, within 0.02 dex)

| class | n | statistic | canonical (target) | alt (target) |
|---|---|---|---|---|
| D SPARC control | 153 | median | -0.0031 (-0.003, CDT1) | -0.0404 (-0.040) |
| U HUDs | 105 | median | -0.6466 (-0.65, ledger G10c) | -0.6861 (-0.686, CDT1) |
| U AGC 114905 | 1 | value | -0.7265 (-0.73, ledger) | -0.7652 (-0.765) |
| E X-ray ellipticals | 7 | mean | +0.2099 (+0.210, ledger G10d) | +0.1888 (+0.189) |
| C clusters | - | - | NOT EVALUABLE (frozen in advance) | NOT EVALUABLE |

max |R0 - LAW| <= 1.1e-16 in every class: at these radii form B's prediction is the law, so the law-only table is
identical to the form-B table.

## Per-variable table, canonical (form B r; law-only identical)

T1 class means are weighted residuals after the one-line fit (line 0.10). Within-class slopes b +- s (n, X range);
P = has T2 power.

| var | beta +- sd | T1 means D / U / E | D within | U within | E within | word |
|---|---|---|---|---|---|---|
| X1 log V | +0.778 +- 0.050 | +0.133 / -0.074 / -0.060 | +0.179 +- 0.038 P | +1.583 +- 0.158 P | +1.27 +- 0.94 (n 7) | FAILS (T1) |
| X2 log g_N/a0 | +0.362 +- 0.044 | +0.216 / -0.209 / -0.007 | +0.013 +- 0.026 P | +0.305 +- 0.110 P | -0.53 +- 0.36 (n 7) | FAILS (T1) |
| X3 log size | +0.385 +- 0.069 | +0.123 / -0.437 / +0.314 | +0.036 +- 0.025 P | -0.004 +- 0.201 | -0.53 +- 1.61 (n 7) | FAILS (T1) |
| X4 log M_b | +0.250 +- 0.027 | +0.193 / -0.233 / +0.040 | +0.018 +- 0.011 P | +0.338 +- 0.118 P | -0.43 +- 0.31 (n 7) | FAILS (T1) |
| X5 gas fraction | -0.795 +- 0.079 | +0.143 / -0.147 / +0.004 | -0.085 +- 0.038 P | +0.84 +- 0.43 | E all 0 | FAILS (T1) |
| X6 hot/cold | +0.513 +- 0.073 | +0.308 / -0.308 / 0.000 | - | - | - | FAILS (T1) |

## Per-variable table, alt

| var | beta +- sd | T1 means D / U / E | D within | U within | E within | word |
|---|---|---|---|---|---|---|
| X1 log V | +0.792 +- 0.049 | +0.130 / -0.073 / -0.057 | +0.185 +- 0.038 P | +1.585 +- 0.158 P | +1.28 +- 0.93 (n 7) | FAILS (T1) |
| X2 log g_N/a0 | +0.372 +- 0.044 | +0.215 / -0.209 / -0.006 | +0.021 +- 0.026 P | +0.308 +- 0.110 P | -0.52 +- 0.36 (n 7) | FAILS (T1) |
| X3 log size | +0.390 +- 0.070 | +0.120 / -0.443 / +0.324 | +0.036 +- 0.025 P | -0.008 +- 0.201 | -0.52 +- 1.59 (n 7) | FAILS (T1) |
| X4 log M_b | +0.257 +- 0.027 | +0.191 / -0.234 / +0.042 | +0.019 +- 0.011 P | +0.339 +- 0.118 P | -0.42 +- 0.31 (n 7) | FAILS (T1) |
| X5 gas fraction | -0.813 +- 0.078 | +0.140 / -0.146 / +0.006 | -0.092 +- 0.038 P | +0.85 +- 0.43 | E all 0 | FAILS (T1) |
| X6 hot/cold | +0.528 +- 0.073 | +0.309 / -0.309 / 0.000 | - | - | - | FAILS (T1) |

Reading (not graded): the across-class lines need slopes of +0.25 to +0.8, while the discs are flat inside their own
class on X2, X3 and X4 (|b_D| <= 0.04, errors 0.01-0.03). Where U has power its slope is of the across-class sign
(X2 +0.31, X4 +0.34), but D, the class with most power, does not share it. X1 shares the observed velocity with r
(built-in correlation). E has 7 systems, so it never has T2 power.

## Matched-input row (X2 within 0.2 dex)

| pair | n matched | canonical: mean r, diff | alt: mean r, diff |
|---|---|---|---|
| D vs U | 120 / 101 | +0.004 vs -0.607, **+0.611 +- 0.037** | -0.032 vs -0.645, **+0.612 +- 0.037** |
| D vs E | 14 / 7 | -0.020 vs +0.210, **-0.230 +- 0.081** | -0.047 vs +0.189, **-0.236 +- 0.081** |
| U vs E | 0 / 0 | NO OVERLAP | NO OVERLAP |

Word: **SAME INPUT, DIFFERENT MISS** on both footings. At the same Newtonian acceleration in units of a0, discs sit
about 0.6 dex above the gas-rich UDGs and about 0.23 dex below the ellipticals. This repeats, on form B and on X2,
what CDT1 (HUDs vs SPARC at matched M_b and R / r_M, -0.64) and QX20 (hot vs SPARC, +0.32 to +0.37 on the plain law)
already read.

## Controls

- Decoy (name hash): FAILS (T1), behaves.
- Within-class shuffle of X1-X5: every one FAILS (T1), behaves. Disclosed: shuffling within class leaves each class's
  X mean, so T1 cannot change; with T1 failing on the real variables this control can never bite here.
- Planted mock (0.30 on X4): FAILS (T2: D) as frozen, MISBEHAVES; PASSES under D1 with beta +0.327 +- 0.040.

## NOT EVALUABLE, and why

- The frozen word, both footings: the planted mock misbehaves (frozen T2 tolerance ignores sigma(beta)).
- Class C (clusters): G13a grades a stacked KiDS outer-shear key in Z; no per-system residual in dex reproduces it.
  The per-system X-COP residual under the same rule passes (+0.013 / +0.005, OTA1). Fixed before any number.
- T2 in E for every variable (7 systems < 8); T2 in U for X3 (slope error above |beta| / 2) and X5 (range 0.33 but
  error 0.43); X6 has no T2 by construction.

## POST HOC information (never graded)

- Class offsets only: D +0.005 / -0.030 (rms 0.140), U -0.611 / -0.649 (rms 0.335), E +0.210 / +0.189 (rms 0.186),
  canonical / alt.
- Best pair: X1 + X4 brings all three class means within 0.009 / 0.007 dex. This is empty: two variables plus an
  intercept are three numbers fitted to three class means, and X1 carries the observed velocity that r is built from.

## What was done and not done

Done: criteria, departure D1, `svo1.py` with both tables, both footings, the matched-input row, three controls, post-hoc
lines; `SVO1.lean` checks from the printed numbers (milli-dex) that every variable fails T1 on both footings, that the
matched D-U and D-E rows differ on both, and the mock's T2 in D as frozen (fails) and under D1 (passes); it compiles
with `decide` only, no sorry, no axiom (`compile.txt`, exit 0). Its twin `SVO1_MUTATE.lean` (a 0.095 class mean read
as a T1 fail; a 0.090 difference read as DIFFERENT) fails as planted (`compile_MUTATE.txt`, exit 1). Not done: clusters
(C) on any per-system scale; FRIDA's 9 rows (not in the ledger's G10c line).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
