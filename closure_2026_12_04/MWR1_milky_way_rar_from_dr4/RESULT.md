# MWR1 RESULT: the Milky Way as a radial acceleration relation from the self-built Gaia DR4 curve

**POST HOC with respect to the DR4 release; information only.** The curve is self-built by this project and is not
independent of the theory's author. No registered label and no gate word changes. kappa = 1/2 and the share 5.41 are
FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Criteria b89eca3536 (alone); code, calibration and forecast 6f0bc3bf48; run code 21a9512519; one run `mwr1_run.out`.

## Words

| estimand | word | beside it |
|---|---|---|
| a0, reading A (galaxy kernel, pointwise) | **DOES NOT SEPARATE THE FOOTINGS** | forecast NOT READABLE (16 % expected against the 6.5 % line) |
| a0, reading B (form B as the record applies it, CFG553 RM-v) | **DOES NOT SEPARATE THE FOOTINGS** | same forecast |
| kernel, canonical | **NO WORD (calibration)** | K3 failed (planted 0.066 dex recovered with bias -0.215 sigma, line 0.2) |
| kernel, alt | **ALLOWS A t* DEPARTURE** | Sun's bin 95 % [-0.009, +0.083] dex against t* 0.079 |

## Inventory findings

- The "best a0 1.09e-10" is KDR4's (the RM-v curve, a0 free, release-day 39-bin file, s = 1), not LFL1's (LFL1 fits no
  a0). KDR4 **did** quote intervals, in kappa: 68 % at s = 1 of about 0.93-1.27e-10 m/s^2 on both footings, wider over
  the census envelope.
- The record's Milky Way form B curve (CFG553 RM-v) carries the galaxy kernel nu_mono = 1/(1 - exp(-sqrt y)), not the
  simple kernel of g^2/(a0 + g) = g_N read pointwise.
- MWD1 treats the distance scale as validated inside 13 kpc (Zhang vs DR4 parallaxes within 0-2 %). Headline: 14 bins,
  6.25-12.74 kpc. There y runs 0.64-1.89 (canonical) and 0.53-1.57 (alt): the Milky Way's headline range is the Sun's
  decade of y.

## Calibration and forecast (committed before the data run)

- K1 PASS: KDR4's a0 reproduced, 1.0878e-10 against 1.086 / 1.090e-10 (+0.17 % / -0.20 %).
- K2 PASS: pull -0.049 / -0.044; 68 % coverage 0.688 / 0.685.
- K3: canonical **FAIL** (bias -0.215 sigma), alt PASS (-0.102). Null flag rates 0.037 / 0.045 (limit 0.083).
- **Forecast:**

  | | a0 68 % error, baryons marginalised | a0, baryons fixed | Sun's-bin 95 % half-width, marginalised | fixed |
  |---|---|---|---|---|
  | canonical | 16.4 % | 11.5 % | 0.047 dex | 0.030 dex |
  | alt | 15.8 % | 10.9 % | 0.048 dex | 0.031 dex |

  The Milky Way cannot reach 6.5 % on a0. By the forecast it can reach t* on the kernel on both footings.

## The measurement (headline, R < 13 kpc, s uniform on 0.895-1.105)

- **a0, reading A:** 1.43e-10 (68 % 1.23-1.67e-10; 99.73 % holds both footings); canonical -2.77 sigma, alt -1.53 sigma.
- **a0, reading B:** 1.17e-10 (68 % 0.98-1.38e-10); canonical -1.25 sigma, alt -0.21 sigma.
- **B' (simple kernel pointwise, information):** 1.40e-10.
- **Sensitivity (reading A):**
  - Full 6-25 kpc range: 1.07e-10, 9.5 % (reading B 1.10e-10). Outside 13 kpc the distance scale is not validated.
  - s fixed at 1: 1.46e-10, 10.4 %, canonical -4.18 sigma.
  - B2 1.68e-10; B2b 1.13e-10; B3 0.92e-10 (chi2 17.9 / 14).
  - The baryon choice moves a0 by more than its error.
- **Fit quality:** chi2_min 0.29 for 14 bins. The record's errors (bracket half-ranges added per bin, 2 % floor and
  normalisation) are far larger than the scatter of the inner curve. The intervals are conservative.
- **Kernel band (a0 fixed at the footing), the Sun's bin:**
  - Canonical: d = +0.060, 95 % [+0.015, +0.106]. With s fixed: [+0.029, +0.090].
  - Alt: d = +0.037, 95 % [-0.009, +0.083]. With s fixed: [+0.005, +0.067].
  - The neighbouring bins read alike: +0.064 canonical, +0.038 alt at y 0.3-0.9.
  - At the canonical a0 the Milky Way's own nu lies above nu_RAR by about 0.06 dex, the same fact as a0 = 1.43e-10
    from reading A. A t* departure upward is inside the band on both footings. A t* departure downward lies outside the
    band on both.
- **Geometry line:** the record's disc construction (RM-v) and the pointwise reading of the same kernel differ by
  +0.035 to +0.048 dex at the headline points. That is two thirds of t*. A kernel reading at the t* level needs the
  disc solved in the kernel being tested, not the pointwise RAR.
- **Glide row (information):** QAC1's 2.668e-10 at R0 implies nu 2.13 against nu_RAR 1.46 / 1.54. That is
  d = +0.164 (95 % +0.112 to +0.215) canonical and +0.142 (+0.090 to +0.192) alt, against the curve's +0.060 / +0.037.
  The glide sits 27 % above V_c^2 / R at the nearest bin.

## Error budget (forecast Asimov; a0 68 % / sd of d in the Sun's bin)

| term | canonical | alt |
|---|---|---|
| curve statistics | 0.4 % / 0.0003 dex | 0.4 % / 0.0003 |
| curve systematics (brackets + normalisation) | 7.4 % / 0.014 | 7.4 % / 0.014 |
| model floor (MWB1's 2 %) | 12.9 % / 0.007 | 12.0 % / 0.008 |
| distance scale (x0.98 / x1.02, coherent) | 2.8 % / 0.002 | 2.5 % / 0.001 |
| baryons (s band) | 12.6 % / 0.018 | 12.0 % / 0.019 |

**What would shrink the largest terms:**
- **Baryons** (largest for the kernel, tied for a0): an independent stellar-disc mass and scale length. The variants
  B2 / B2b / B3 move a0 from 0.92 to 1.68e-10.
- **Model floor** (largest for a0): replace the 2 % per-bin floor and the per-bin bracket half-ranges with the brackets'
  coherent modes. The chi2 of 0.29 / 14 says they are oversized for this curve.

## Twins and second path

- T1 PASS (ratio 0.86). T2 PASS (0.89).
- T3: canonical PASS. Alt **FAIL**: predicted flag on a knife edge, departure 0.050 against half-width 0.048, flag rate
  0.41.
- Second path **FAIL**: the profile likelihood gives 1.35e-10 (Delta chi2 = 1: 1.10-1.76e-10). It differs from the
  marginal median by 0.37 sigma (line 0.3). The posterior is asymmetric and s is bounded.

## Not done or failed

- K3 canonical failed, so the canonical kernel word is NO WORD. Its likely cause (the plant follows the truth's y while
  the bin is assigned at s = 1) is not tested.
- T3 alt failed, and so did the second path.
- The a0 forecast said NOT READABLE; the run was made for the numbers.
- No Lean certificate. No disc (QUMOND) solve of a varied kernel. Nothing pushed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
