# DR4NF1 result: the DR4CS1 shell's near and far halves

**Words (POST HOC, information only):**
- canonical: **NEAR-FAR GAP NOT EXPLAINED**; **NO TREND** (slope z -1.15)
- alt: **NEAR-FAR GAP NOT EXPLAINED**; **NO TREND** (slope z -1.28)

These change no registered word: DR4CS1 stays UNDECIDED on both footings, the 250 pc labels stay UNDECIDED. Nothing is adopted.
kappa = 1/2 FITTED; the footings are never pooled; statistical errors only. Criteria `FROZEN_CRITERIA.md` (126f0183f7,
committed before any number), departures `DEPARTURES.md`, all numbers in `nf1_data.out` / `nf1_result.json` (c5e64b8563).
**Caveat on NO TREND:** the trend twin failed. A planted trend as steep as the one the data show (gamma_inf falling by
0.055-0.063 per 100 pc) is recovered at the right slope but at a mean z of only -2.1 / -2.5, so a NO TREND reading does not
exclude a trend of that size.

## Plain answer: which half should be believed?

The data cannot say. Nothing measured here marks the far half as the badly measured one. Its proper-motion errors are a
little smaller than the near half's. Its velocity errors are about 1.2 times larger because the pairs are farther away.
Degrading the near half to the far half's errors leaves it where it was (1.149 / 1.140). Matching the far half to the near
half in expected signal-to-noise, angular separation, magnitude or total mass pushes it down, not up. A parallax shift of
+-0.044 mas moves either half by at most 0.02. The mocks also show that a real 250 pc-size boost would have shown up in the
far half: it reads 1.115 / 1.136 there, about 3 sigma above Newton. Only 1 of 64 boosted mock skies (1.6 %) reads as low as
the real far half. In the other direction, none of 64 Newton mock skies reads as high as the near half. But these mocks have
no hidden companions, and r_b is high in both halves (+0.090 / +0.087), so that last comparison is not a clean test.

The finer distance slices do not show a "near is high, far is low" split. Over 0-500 pc they move up and down:
- high at 125-190 pc and at 250-310 pc (about +0.24 above Newton);
- near Newton at 190-250 pc;
- low at 375-440 pc (the canonical fit sits on the grid floor there).

The slices scatter more than their errors allow (chi2 16.3 / 10.0 on 5 degrees of freedom). The best-measured slice,
under 125 pc, reads +0.07 +- 0.10, which is uninformative. So the pattern does not tie to distance or to measurement
quality. It looks like slice-to-slice scatter larger than the frozen fit's stated errors, from a source this lane does not
identify.

## 1. Recovery per half (conditioned mocks, own seeds, R = 64)

| footing | half | H0 mean (SD) | planted T' mean (SD) | bias vs T_f | z(T' vs H0) | P(T <= data) | P(H0 >= data) | data |
|---|---|---|---|---|---|---|---|---|
| canonical | near | 0.9798 (0.041) | 1.1116 (0.041) | -0.026 | +3.19 | 0.84 | 0.00 | 1.1525 |
| canonical | far | 0.9830 (0.047) | 1.1154 (0.053) | -0.022 | +2.81 | 0.016 | 0.58 | 0.9750 |
| alt | near | 0.9812 (0.040) | 1.1390 (0.046) | -0.019 | +3.98 | 0.58 | 0.00 | 1.1475 |
| alt | far | 0.9875 (0.048) | 1.1364 (0.054) | -0.021 | +3.11 | 0.016 | 0.39 | 1.0025 |

FAR HALF CANNOT RECOVER A BOOST needed z < 2. It is not reached on either footing: the far half recovers the boost about as
well as the near half.

## 2. Distance slices (gamma-hat minus the slice's own conditioned Newton reference)

| slice (pc) | N | canonical delta +- sigma_i | alt delta +- sigma_i |
|---|---|---|---|
| 0-125 | 1,510 | +0.068 +- 0.103 | +0.074 +- 0.101 |
| 125-190 | 2,680 | +0.252 +- 0.083 | +0.254 +- 0.084 |
| 190-250 | 3,226 | +0.017 +- 0.061 | +0.063 +- 0.065 |
| 250-310 | 3,469 | +0.239 +- 0.061 | +0.202 +- 0.064 |
| 310-375 | 3,646 | +0.129 +- 0.071 | +0.155 +- 0.064 |
| 375-440 | 3,292 | -0.098 +- 0.065 (fit on grid floor 0.90) | -0.035 +- 0.056 |
| 440-500 | 2,704 | +0.026 +- 0.071 | +0.062 +- 0.063 |

Slope -0.050 +- 0.044 per 100 pc canonical (error scaled by sqrt(chi2/dof); chi2 16.3 / 5), -0.041 +- 0.032 alt (chi2 10.0 / 5):
NO TREND on both. Shell slices alone (information): -0.147 +- 0.078 (z -1.9) / -0.101 +- 0.065 (z -1.6).

## 3. What differs between the halves; matching and degrading

Medians, near / far:
- expected S/N v_c / sigma_v: 28.9 / 24.4; observed v / sigma_v: 16.3 / 14.0.
- sigma_v: 0.018 / 0.022 km/s; pm error: 0.0088 / 0.0075 mas/yr; parallax error: 0.0157 / 0.0137 mas.
- G of star 1: 12.8 / 13.0; G of star 2: 15.5 / 15.1; RUWE max: 1.018 / 1.017.
- angular separation: 13.3 / 9.6 arcsec; log10 R_chance: -4.27 / -4.24.
- total mass: 1.54 / 1.75 Msun; separation: 4.11 / 4.17 kAU.
- share with an RV for both stars: 0.78 / 0.86.

Pairs near a cut's edge (near / far): fainter star's parallax S/N 40-50: 0.002 / 0.027; parallax-consistency ratio > 0.75:
0.046 / 0.104; sigma_vt within 0.6-1 of the vtilde-error threshold: 0.18 / 0.24. The far half sits closer to the cut
edges, but the conditioned mocks apply the same cuts.

Gap G0 = (near - ref) - (far - ref): +0.181 canonical (2.9 sigma of its H0 scatter), +0.151 alt (2.3 sigma).

| recipe | canonical: closure (share of G0; in sigma_move) | alt |
|---|---|---|
| far matched in expected S/N (2,934 pairs) | -0.040 (-0.22; -0.65) | -0.028 (-0.18; -0.55) |
| far matched in angular separation (2,967) | -0.021 (-0.12; -0.74) | -0.021 (-0.14; -0.63) |
| far matched in fainter-star G (3,804) | -0.079 (-0.44; -1.69) | -0.072 (-0.47; -1.95) |
| far matched in total mass (1,271; D-NF1-02, no word) | -0.076 (-0.42; -0.68) | -0.108 (-0.71; -1.01) |
| near degraded to far errors (16 draws) | +0.008 (+0.04; +0.46) | +0.013 (+0.08; +0.77) |

Matching widens the gap, and degrading leaves it in place. FAR-HALF DROP FOLLOWS MEASUREMENT QUALITY is not reached.

## 4. Parallax zero point (+-0.044 mas, data only, no re-cut)

| shift | near (canonical / alt) | far (canonical / alt) | R (canonical / alt) |
|---|---|---|---|
| +0.044 mas | +0.008 / +0.020 | +0.013 / -0.018 | +0.010 / +0.008 |
| -0.044 mas | 0.000 / -0.003 | -0.005 / 0.000 | +0.003 / +0.005 |

These are grid-step-sized moves, far smaller than the 0.15-0.18 gap. Pairs that would enter or leave the sample under the
shift are not modelled.

## 5. r_b and C1 per half (information)

r_b: near +0.090 +- 0.011, far +0.087 +- 0.009 (Newton -0.002, T +0.048 / +0.045): the same level in both halves. C1: near
(2,011 pairs) gamma 1.303 +- 0.101 / 1.288 +- 0.093 against Newton 0.981 / 0.989 and T' 1.094 / 1.138, r_b +0.069 +- 0.016.
Far (1,580 pairs) gamma 1.003 +- 0.139 / 1.035 +- 0.110 against Newton 1.002 / 0.997 and T' 1.126 / 1.146, r_b +0.041 +-
0.021. The clean set shows the same near-high / far-Newton split, with larger errors.

## Twins and checks

- Identity: this code reproduces DR4CS1's printed halves exactly. PASS.
- Second path: the frozen pipeline CLI on each half gives near 1.1525 / 1.1450 and far 0.9775 / 0.9925, against 1.1525 /
  1.1475 and 0.9750 / 1.0025 from the fast fit. All agree within 0.5 sigma_fit. PASS.
- No-trend twin (distance-independent planted boost): mean z -0.03, no realisation with |z| >= 3, both footings. PASS.
- Trend twin (planted gamma_inf slope -0.055 / -0.063 per 100 pc): recovered slope -0.055 / -0.062, but mean z only -2.14 /
  -2.49. FAIL. The slice test lacks the power to call a trend of this size PRESENT.
- Mutated slice as frozen (v_perp x 1.10): FAIL. A uniform velocity scale is absorbed by the fitted normalisation kappa, so
  gamma-hat cannot see it. The shape mutation added in D-NF1-01 rises 3.7 / 4.8 sigma with every other slice unchanged. PASS.

## Caveats

- POST HOC. The near/far pattern was chosen after DR4CS1 printed it, so its 3 sigma carries a look-elsewhere cost.
- The mocks contain no hidden companions or chance pairs. The Newton references and "P(H0 >= data)" ignore the population
  that makes r_b high everywhere.
- Fits at 0.9000 are the frozen grid's floor, not measurements.
- The matched subsets are 21-63 % of the far half.
- The degradation recipe adds only velocity noise. It leaves out the far half's larger distance errors in mass and separation.
- The analytic sigma_vt in the comparison table approximates the builder's 212-trial vtilde error.
- Statistical errors only.
