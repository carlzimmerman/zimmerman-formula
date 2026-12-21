# OCR1C FROZEN CRITERIA: OCR1's Cepheid disc curve with Gaia's own DR4 parallax zero-point correction

2026-12-21. Committed before the correction column is fetched and before any number of this lane exists. Information only;
fills no registered row; adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Rule 6 stays ADOPTED.

## 0. What is known before this file (disclosed)

- OCR1 (2026-12-02) froze gate D1 on the RAW parallax, "no zero-point correction". On DR4 it FAILED: median parallax x d =
  0.7845 over 991 stars. **The as-frozen word stays NO VERDICT (DISTANCE SCALE).** This lane does not rewrite it; it prints a
  second reading beside it. The reason for the change is outside our data: Gaia's own per-star column
  `tentative_parallax_bias` (Lindegren et al. 2026), tested on 2,921 Cepheids by Deng et al. (arXiv:2612.30241): offset
  -57.60 to +2.15 microarcsec.
- **OCR1 uses the parallax only in the gate.** Its distances are photometric, so the frozen curve and its labels cannot
  change; they were seen on 2026-12-02 (every row NOT DIAGNOSTIC / LEVEL). Only the gate is unknown here.
- Expected from the published +0.02 mas line (0.8698): a shift near 0.055 mas gives about 1.02. So I expect a PASS.
- The 8-9 kpc bin (1,208 stars, 171 with velocities, 40 clipped) reads V 240.3, vR -13.1, vz +7.9 km/s. That is the Sun's own
  velocity (245.6, -12.9, +7.8): the sign of stars whose photometric distance is far too small. Not looked into yet.

## 1. Data

OCR1's `ocr1_cep_dr4.csv` (sha256 07dccf8b...), unchanged, plus one narrow anonymous query of the Gaia archive for the same
14,822 DCEP rows: source_id and tentative_parallax_bias. Joined on the 19-digit id **as a string**. Raw output stays outside
the repository; its sha256 is printed. Fewer than 95 % of gate stars with a finite bias: NOT EVALUABLE.

## 2. The gate (D1c)

OCR1's `gate_D1` unchanged (parallax / error > 10, ruwe < 1.4, median in [0.93, 1.07]) on parallax - Z. Also printed: the same
stars as the raw gate selects (selection held fixed), and the gate for each distance bracket of OCR1 section 7 (no
metallicity term, Gaia metallicity, zero point +-0.05 mag).

- **OCR1C-GATE-PASS**: D1c passes. The frozen curve's labels, as computed on 2026-12-02, are then readable as information.
- **OCR1C-GATE-FAIL**: it does not. NO VERDICT stays.
- FRAGILE is added if a bracket or the fixed-selection reading changes the gate's answer.

## 3. The curve

(a) FROZEN: `cep_sample` + `disc_curve` + scorers imported from `ocr1.py`, unedited. Known answer: it must reproduce the 12-02
rows exactly (same seed). (b) CLEAN (new, post hoc, secondary): the same after dropping stars whose corrected parallax and
photometric distance disagree, |parallax - Z - 1/d| > 5 sqrt(error^2 + (0.06/d)^2). It uses no velocity. The gate is never read on
(b), because the cut selects agreement. The threshold 5 is fixed here; 3 and 8 are printed as brackets. Both curves go through
MWB1 and LFL1 unedited, norm_frac 0.03 as OCR1. A label that differs between (a) and (b) is reported as both.

## 4. Against Monari (information)

Each measured bin of (a) and (b) between 8 and 19 kpc against Monari's Table 2 (external priors, linear in R): difference and
the two errors. The two share most stars and DR4 proper motions, so agreement is a check of method, not a second measurement.

## 5. Mutations (each must bite)

M1 correction with the wrong sign (parallax + Z): the gate must FAIL. M2 photometric distances x 1.15: the gate must FAIL.
KA: Z = 0 must give 0.7845 over 991 stars. M3 correction joined to the wrong stars (a fixed random permutation, seed 61204):
printed; the gate may not notice, since Z is nearly uniform, and that is stated as a limit rather than called a bite.

## 6. Lean

The gate rule and the decided inequality with the read values as hypotheses; a false twin must fail.
