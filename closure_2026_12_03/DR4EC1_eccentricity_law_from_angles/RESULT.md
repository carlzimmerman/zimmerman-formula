# DR4EC1 result: the eccentricity law measured from separation-velocity angles, and the excess r_b against it

**POST HOC. Information only. No weight for any registered label** (the registered DR4 wide-binary labels stay UNDECIDED on
both footings). Statistical errors only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Nothing
is adopted. Nothing here says the data confirm, support, rule out or close anything.

Criteria: `FROZEN_CRITERIA.md` (0d11724608, committed alone first). Code and outputs: d3e8164080. Departure D1 in
`DEPARTURES.md` (information only, words unchanged). No network; sample U of DR4SX1 only (every pair d < 250 pc, asserted).

## The words

- **Close pool (0.3-2 kAU): NO WORD (twin TA failed); the frozen rule alone gives OFFSET REMAINS.** Excess over Newton at the
  measured alpha: **+0.0685 +- 0.0075 (9.1 sigma)**.
- **Rise: NO WORD (twin TA failed); the frozen rule alone gives NO RISE.** Wide - close = **+0.0149 +- 0.0127 (1.2 sigma)**.

TA failed on one of its six pool tests: the alpha = 0.3 sky's close pool read 0.226 +- 0.032 (2.3 sigma). Ten more skies at
alpha = 0.3 and 1.0 (D1, information) give means 0.291 / 0.300 and 0.966 / 1.001 (close / wide): a fluke, not a bias, but the
quoted close error at low alpha is about 30 % too small. Every other gate and twin passed.

**In plain words.** The angle between a pair's separation and its relative motion says the eccentricities of these binaries
are *more* eccentric than thermal: alpha = 1.39 +- 0.06 at 0.3-2 kAU and 1.37 +- 0.07 at 2-30 kAU (thermal is 1, flat is 0),
the same at both separations. A more eccentric law lowers the Newtonian velocity median, so the excess r_b does not shrink
when the assumed thermal law is replaced by the measured one: it grows, from +0.038 to +0.069 in close pairs and from +0.055 to
+0.083 at 2-30 kAU. The thermal-vs-flat ambiguity of DR4SX1 therefore does not explain the close-pair offset in this reading;
the angles point the other way. The offset is still present in close pairs, where no gravity template predicts one, and the
step from close to wide is small (1.2 sigma). One frozen twin failed by a small margin, so no word is given.

## alpha per bin (S/N >= 5; information columns: S/N >= 10, mock errors x 1.3, data velocity rotated 90 deg)

| bin kAU | n | alpha | GOF p | S/N>=10 | err x1.3 | rot 90 | r_b meas | Newton(alpha pool) | Newton(thermal) | Delta at bin's own alpha |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.3-0.5 | 3190 | 1.26 +- 0.12 | 0.46 | 1.26 | 1.25 | 0.76 | +0.027 +- 0.014 | -0.033 | -0.001 | +0.049 +- 0.017 |
| 0.5-0.75 | 3482 | 1.62 +- 0.13 | 0.24 | 1.62 | 1.62 | 0.47 | +0.052 +- 0.013 | -0.031 | -0.000 | +0.098 +- 0.015 |
| 0.75-1 | 2592 | 1.40 +- 0.14 | 0.72 | 1.42 | 1.41 | 0.64 | +0.029 +- 0.014 | -0.028 | -0.001 | +0.058 +- 0.017 |
| 1-1.5 | 3419 | 1.33 +- 0.12 | 0.06 | 1.32 | 1.34 | 0.62 | +0.033 +- 0.014 | -0.032 | -0.001 | +0.061 +- 0.016 |
| 1.5-2 | 2039 | 1.32 +- 0.15 | 0.025 | 1.33 | 1.34 | 0.58 | +0.048 +- 0.015 | -0.029 | +0.002 | +0.073 +- 0.018 |
| 2-3 | 2349 | 1.67 +- 0.16 | 0.19 | 1.63 | 1.69 | 0.48 | +0.039 +- 0.015 | -0.031 | +0.000 | +0.093 +- 0.019 |
| 3-5 | 2250 | 1.33 +- 0.14 | 0.32 | 1.29 | 1.32 | 0.66 | +0.033 +- 0.018 | -0.030 | -0.002 | +0.060 +- 0.021 |
| 5-7 | 1087 | 1.45 +- 0.20 | 0.62 | 1.42 | 1.46 | 0.61 | +0.092 +- 0.021 | -0.027 | +0.003 | +0.123 +- 0.025 |
| 7-10 | 866 | 1.08 +- 0.19 | 0.30 | 1.14 | 1.10 | 0.77 | +0.065 +- 0.029 | -0.024 | +0.003 | +0.068 +- 0.033 |
| 10-15 | 695 | 1.15 +- 0.21 | 0.90 | 0.93 | 1.14 | 0.88 | +0.109 +- 0.035 | -0.008 | +0.014 | +0.103 +- 0.039 |
| 15-20 | 348 | 1.12 +- 0.30 | 0.15 | 1.00 | 1.14 | 0.94 | +0.052 +- 0.046 | -0.002 | +0.023 | +0.036 +- 0.052 |
| 20-30 | 274 | 1.28 +- 0.35 | 0.61 | 1.02 | 1.29 | 0.73 | +0.171 +- 0.056 | +0.033 | +0.058 | +0.133 +- 0.060 |
| (info) 30-40 | 88 | 1.25 +- 0.63 | 0.14 | | | | +0.093 +- 0.064 | +0.094 | +0.115 | +0.011 +- 0.080 |
| (info) 40-50 | 35 | 0.74 +- 0.91 | 0.58 | | | | +0.398 +- 0.200 | +0.204 | +0.205 | +0.166 +- 0.210 |
| (info) 50-100 | 32 | 1.4 +- 1.3 (edge) | 0.44 | | | | +0.105 +- 0.162 | +0.263 | +0.274 | -0.158 +- 0.174 |

Pools: alpha close **1.390 +- 0.058**, wide **1.371 +- 0.073** (difference 0.02 +- 0.09); S/N >= 10: 1.391 / 1.311; errors
x 1.3: 1.396 / 1.382; even / odd mock draws: 1.391 / 1.396 close (mock noise negligible). The e^alpha family fits every word bin
(GOF p 0.025-0.90).

| pool | excess at measured alpha | of which alpha error | at thermal (DR4SX1) | per-bin-alpha version |
|---|---|---|---|---|
| close 0.3-2 kAU | **+0.0685 +- 0.0075** | 0.0042 | +0.038 | +0.0687 +- 0.0075 |
| wide 2-30 kAU | **+0.0834 +- 0.0102** | 0.0049 | +0.055 | +0.0869 +- 0.0105 |
| rise (wide - close) | **+0.0149 +- 0.0127** | | +0.017 | +0.018 +- 0.013 |
| far 30-100 kAU (info) | -0.004 +- 0.068 | 0.036 | -0.022 | |

Newton and the angle fit contain no a0: the numbers are the same on the canonical (9.36e-11) and alt (1.13e-10) footings.
Footings enter only in TB, run on each and never pooled.

## Gate, checks and twins

| item | result | pass |
|---|---|---|
| F1 PA from ra/dec = pa_deg; both vectors in (RA cos Dec, Dec) | max diff 0 deg | PASS |
| F2 mock sky-frame angle = orbit-frame angle | max diff 4e-11 deg | PASS |
| K1 measured r_b = DR4SX1's; K3 conditioned sky = DR4SX1's; pools = DR4NZ1 / DR4SX1 bit for bit | exact | PASS |
| K2 Newton at alpha = 1 vs DR4SX1's 64 skies | max abs(z) 1.51 | PASS |
| K7 reweighted vs directly simulated (alpha 1, 2), every bin | min Pearson p 0.020 | PASS |
| TA planted alpha 0.3 / 1.0 / 1.7 | bins 10, 11, 12 of 12; pools 0.226 +- 0.032 / 0.367 +- 0.046; 1.040 / 1.008; 1.686 / 1.685 | **FAIL** (0.3 close pool at 2.3 sigma) |
| TB planted boost, alpha shift close / wide | T can -0.005 / -0.010; T alt -0.005 / -0.012; bare can -0.006 / -0.028; bare alt -0.006 / -0.027 (1 sigma 0.049 / 0.064) | PASS |
| TD 90 deg rotation of the alpha = 0.3 sky | close 2.11 +- 0.07, wide 1.79 +- 0.08 | PASS |
| TE bin 0.75-1 mutated to alpha 2.5 | z +7.3 there; max abs(z) elsewhere 2.75 | PASS |
| second path (independent code) | 0.5-0.75: 1.650 +- 0.131 vs 1.619; 5-7: 1.450 +- 0.199 vs 1.445 | PASS |

**Hidden-companion degeneracy (TC, no pass mark).** COMP (0.10 km/s per axis on a random half) shifts alpha by +0.006 (close)
and -0.078 (wide); per bin it grows with separation (-0.11 to -0.56 beyond 3 kAU, where 0.1 km/s is comparable to the orbital
speed). TW2's 0.30 km/s per axis: -0.009 / -0.032 pooled, per bin scatter up to -0.88 at 20-30 kAU. So an added random velocity
pushes alpha down (toward flatter) at wide separations and leaves the close pool unbiased. The data's wide alpha being as high
as the close alpha is the opposite of that sign; the close-pool alpha is insensitive to it.

**Rotation on the data (information).** Rotating the data velocity by 90 deg moves alpha to 0.61 (close) and 0.65 (wide),
as a frame-mixed angle would; the unrotated fit is the one with the measured frame.

## Consistency row: median and width together

At the measured close alpha (1.39) the conditioned Newton mocks give q75/q25 = 2.163 against the data's 2.214 +- 0.020
(+2.4 sigma), and a median that the data exceed by +0.069 +- 0.008. A zero median excess would need alpha = 0.62; the measured
width would need alpha = 1.82; the angles give 1.39. No single e^alpha reproduces the angles, the median and the width
together: the data need both a higher velocity scale (about +7 % in r_b) and some extra broadening of the upper part of the
distribution beyond what alpha = 1.39 gives (information; the size of the broadening is not fitted here).

## Information rows (no words)

| sub-sample | alpha close | alpha wide | excess close | excess wide |
|---|---|---|---|---|
| RUWE cleanest third (<= 1.0127) | 1.66 +- 0.14 | 1.50 +- 0.13 | +0.065 +- 0.016 | +0.056 +- 0.017 |
| RUWE top third (> 1.0386) | 1.28 +- 0.08 | 1.32 +- 0.12 | +0.085 +- 0.010 | +0.143 +- 0.018 |
| theta >= 4 arcsec | 1.38 +- 0.07 | 1.37 +- 0.07 | +0.066 +- 0.009 | +0.084 +- 0.010 |

At thermal Newton the cleanest third read +0.016 / +0.020 (DR4SX1); at its own measured alpha (1.66 / 1.50) it reads
+0.065 / +0.056, so the RUWE dependence found by DR4BT1 and DR4SX1 changes size once each sub-sample's own eccentricity law is
used. The top-RUWE third has the lower alpha and the larger excess. RPC1
(`closure_2026_12_02/RPC1_resolved_pair_newtonian_control/RESULT.md`) found its 50-400 AU velocity scale between the thermal
and flat models (thermal share 0.91 +- 0.14); that inference rests on the scale, not on angles, and by the angles here a
superthermal law with an offset scale is an equally possible reading.

## Caveats

- Statistical errors only. The composite (stacked) likelihood is consistent but its error is only approximately calibrated:
  D1 shows the close error about 30 % small at alpha = 0.3 and about right at alpha = 1; the alpha = 1 skies read low by
  0.034 +- 0.013 in the close pool (a small bias of the same size as the quoted error / 2).
- The angle model is Newtonian Kepler with DR4SX1's conditioning; inner unresolved companions, blending at 1-4 arcsec, and
  photocentre motion change the angle too (TC is one such model only). The method reference is cited from memory
  (PROVISIONAL).
- Proper-motion errors: x 1.3 leaves alpha unchanged (+0.006 / +0.011); perspective is in the mocks.
- Cuts 12 and 15 are not applied in sample U (as in DR4SX1); the measured r_b and its errors are DR4SX1's.
- Newton(alpha) is interpolated on 13 alpha values (R = 64 skies each); the alpha error is propagated as a symmetric term.
- 30-100 kAU: too few pairs (155) for the angle fit to say anything (alpha 1.16 +- 0.48 pooled).

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `ec1_run.py`, `ec1_results.out/.json`, `ec1_second_path.py/.out/.json`. Checkpoints
(git-ignored, 526 MB): `real_research/data/widebinaries/dr4_extract_bulk/ec1/`. Wall time 207 s for the full run, one process,
nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered label changes.
