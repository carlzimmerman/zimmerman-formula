# CSC1 RESULT (2026-12-08): G13a at its justified corner. Frozen word NOT EVALUABLE / NOT EVALUABLE (one control, K0c, missed its 1e-6 line by 1.3e-4). The reading, confirmed by D1: REACHES THE LINE on both footings, at f* 0.0615 only; the corner sits at D_M 3.16 (one-sided p 7.8e-4)

Criteria `CSC1_CRITERIA.md` (committed alone first, origin 0ccb01cce4). Departure D1 in `DEPARTURES.md`. kappa = 1/2 and
5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a particle. **Changes no
gate word and adopts nothing: G13a stays FAILS until Carl's dated decision.**

## Word per footing

| footing | frozen word | reading on the generous corner (D1-confirmed) | strict corner reading |
|---|---|---|---|
| canonical | **NOT EVALUABLE** (K0c) | **REACHES THE LINE** at f* 0.0615: +1.751 / +1.673 (h 0.672 / 0.686) | STANDS (+3.98 to +3.37) |
| alt | **NOT EVALUABLE** (K0c) | **REACHES THE LINE** at f* 0.0615: +1.739 / +1.660 | STANDS (+3.96 to +3.36) |

- **Why the frozen word is NOT EVALUABLE.** K0c checked that the factor route reproduces RTG13's GASP job to 1e-6 in Z.
  It reproduced it to 1.3e-4: pred differs by up to 1.5e-5, from float rounding inside the grader's solves.
- **How D1 confirms the reading.** It re-ran the generous corner with the gas edge entered through RTG13's own text
  route. The corner moves by at most 6e-8 in pred and gives the same Z to the third decimal.
- **The margin.** Below the line by 0.25 and 0.33 in Z, about 2,000 times the K0c discrepancy.
- **What it means.** The miss does not survive the generous corner. It survives the strict corner.

## 1. Corner Z per cell

Cells are in the order f* 0.034 h 0.672 | 0.034 h 0.686 | 0.0615 h 0.672 | 0.0615 h 0.686. "Line" means Z <= 2 in both
h cells at one graded f*.

| corner | canonical | alt | reading |
|---|---|---|---|
| ZN4 as graded | +4.408, +4.074, +4.130, +3.809 | +4.407, +4.070, +4.129, +3.805 | (FAILS) |
| raisers only (R1 Eddington + R2 SOM n(z), measured) | +5.408, +5.031, +5.160, +4.796 | +5.407, +5.026, +5.159, +4.791 | STANDS |
| **STRICT** (rows 1-7 at edge + R1, R2) | +3.976, +3.623, +3.708, +3.370 | +3.963, +3.608, +3.696, +3.355 | STANDS |
| **GENEROUS** (+ rows 8, 9, 10, 12) | **+2.064, +1.968, +1.751, +1.673** | **+2.051, +1.954, +1.739, +1.660** | **REACHES (f* 0.0615)** |
| RTG13 generous, quadrature (for comparison) | +2.69, +2.47, +2.39, +2.18 | +2.65, +2.43, +2.36, +2.15 | FAILS |

- **Headline cell** (f* 0.034, h 0.672): +2.064 / +2.051, still 0.06 over the line.
- **Easiest cell** (f* 0.0615, h 0.686): +1.673 / +1.660.
- **Joint against linear.** The joint generous corner sits 0.07 above the linear sum of one-at-a-time moves (+1.99 in
  the headline cell). The non-linearity is small.

The generous corner's A, pred and s in every cell are in `csc1.out`. In the headline cell, canonical: A 1.4261
(data side down 8.6 %), pred 1.1832 (+13.7 %), s 0.1177.

**Variants of the generous corner** (information; none has a word of its own):

| variant | canonical | reading |
|---|---|---|
| without R2 (the SOM n(z) treated as the bound F1 calls it) | +1.08, +1.02, +0.73, +0.70 | REACHES (both f*) |
| with row 11 triaxiality as well (double counts, O2) | +1.46, +1.40, +1.13, +1.09 | REACHES |
| O3: C2a +1 sigma in place of GS4 +1 sigma and R1 | +1.76, +1.69, +1.45, +1.38 | REACHES |
| **O1: random subtraction only (per-patch leakage)** | +2.72, +2.64, +2.41, +2.34 | **STANDS** |
| **O1: per-tile leakage only (F1's randoms)** | +2.53, +2.25, +2.21, +1.96 | **STANDS** |

Alt differs from canonical by 0.01 to 0.02 in every row (`csc1.out`).

**The reading turns on O1.** The corner reaches the line only if the per-tile PSF leakage and the extended-random
subtraction are both applied, as the criteria froze, in one per-cluster reduction. They correlate at about +0.2 per
cluster (M3A1). If they were in fact the same systematic, so that only the larger counts, the corner STANDS by 0.21 to
0.34 in Z.

## 2. Joint size of the corner

Each carrier's stated size is taken as 1 sigma (RTG13's convention), and the carriers are taken as independent. R1 and
R2 sit at their measured values, so k = 0 for both.

| quantity | STRICT (6 carriers) | GENEROUS (10 carriers) |
|---|---|---|
| Mahalanobis distance D_M = sqrt(sum k^2) | 2.449 | **3.162** |
| equivalent one-sided p = Phi(-D_M) | 7.2e-3 | **7.8e-4** (about 1 in 1,300) |
| D_M counting C4d and C4e as central (measured replacements) | 2.236 (p 1.3e-2) | 2.828 (p 2.3e-3) |
| chi-square tail P(chi2_n >= D_M^2), context | 0.42 | 0.44 |
| projection along Z, n_proj; Phi(-n_proj) | 1.84; 3.3e-2 | 2.39; 8.5e-3 |
| smallest distance that reaches the line, D_min = (Z_R - 2) / quadrature, at f* 0.0615 (worse h cell) | 3.79; 7.5e-5 | **2.16; 1.5e-2** |

- **How to read these.**
  - D_M is how far the corner itself sits from the central values: about 1 in 1,300 one-sided.
  - D_min is the cheapest nuisance point that reaches the line once the measured raisers are in. That is about a
    2.2-sigma pull (1 in 65), through every generous carrier in proportion to its leverage.
  - The two raisers alone add +1.0 in Z, and so they cost the corner most of what RTG13's quadrature gained.
- The generous carriers include brackets and upper ends taken at full size as 1 sigma (RTG13 rows 8-12). In
  particular, the mirrored boost (B = 2 B0 - 1) has no measurement behind it: the measured bracket, B = 1, goes the other
  way (+0.42 in Z). So D_M understates how far the generous corner sits from what is measured.

## 3. LCDM at the same corner (LFX1's G13a chain, like for like)

| LCDM (LFX1 primary: c-D, r_t 2 R200c, (1 - b) 1) | canonical | alt | LFX1's line \|Z\| <= 2 |
|---|---|---|---|
| base (K0f) | -1.092, -1.302, -1.092, -1.301 | -1.092, -1.301, -1.092, -1.300 | PASSES |
| raisers only | +0.186, -0.061, +0.186, -0.060 | same | PASSES |
| STRICT corner | -1.125, -1.355, -1.124, -1.354 | -1.124, -1.354, -1.124, -1.353 | PASSES |
| **GENEROUS corner** | **-3.911, -3.856, -3.910, -3.855** | **-3.910, -3.852, -3.910, -3.851** | **FAILS** |

- **The same corner swaps the two models.** At the generous corner form B reaches its line and LCDM over-predicts by
  3.9 sigma.
- **At the strict corner both keep their LFX1 standing:** form B fails, LCDM passes.
- **So the like-for-like fact is no corner admits both.** G13a can be FORM B ONLY or LCDM ONLY, depending on which
  edge the shear systematics sit at. It cannot be a pass for both.

## 4. Which carriers do the work, and what would pin each

One-at-a-time moves in Z (canonical, headline cell; the other cells are within 0.05 unless noted):

| carrier | dZ | what would pin it |
|---|---|---|
| 10 two-halo, x 1.11 of pred (DR6's 11 % upper end, at 3 Mpc only) | -0.97 | A native, non-linear two-halo term over the band. DR6's direct amplitude is 3-11 % across 1.42-3 Mpc, but the grader's ceiling run gives about 1.5 %. The band-weighted value is probably 4-8 %, not 11 %. A measured stacked shear at 3-10 Mpc on the same clusters would fix it. |
| 6 per-tile PSF leakage (X7 bracket) | -0.67 (-0.69 at h 0.686) | Refit the per-tile leakage jointly with the extended randoms, with leakage measured at the random points too. This also settles O1. |
| 9 boost, mirrored | -0.47 | Measure member contamination for eRASS1 x KiDS by P(z) decomposition. Today only the B = 1 bracket exists, and it raises Z. |
| 12 extended randoms (M3A1 C4d) | -0.45 (-0.27 at h 0.686) | Already measured (6,499 randoms). It is a better measurement, not a stretch. |
| 1 gas +1 sigma (GS4 0.017 dex) | -0.42 | Pointed gas masses for M3's own clusters; today only 4 lie in M3 (M3A1: -0.042 +- 0.023). |
| 4 m (2 %) | -0.18 | Per-bin m for the SOM-gold sources behind M3. |
| 5, 3, 2, 8 (n(z) shift, seed, slope, miscentring) | -0.11, -0.08, -0.06, -0.01 | Minor. |
| R1 Eddington (measured) | +0.23 | Per-cluster gas errors or pointed follow-up. |
| R2 SOM n(z) in Sigma_crit (measured, F1's "bound") | +0.79 | Whether the SOM n(z) or the per-source photo-z belongs in Sigma_crit for this sample. Without R2 the generous corner reads +1.08 to +0.70. |

The two-halo term, the leakage and the boost carry about 2.1 of the generous carriers' 3.4 in Z (linear sum). None of
the three has a measured central value. Of the ten carriers, only the extended randoms and the gas rest on measured
shifts. The rest are upper ends and brackets.

## 5. What this means for G13a (no word change; Carl's decision)

- G13a's miss is **not robust** to the justified generous corner. Taken jointly, with the measured raisers in, the
  corner reaches ZN4's line at f* 0.0615 on both footings. This is the outcome P4R1 found for Pal 4.
- **It holds against the strict corner.** That corner uses only carriers with stated 1-sigma sizes and reads +3.4 to
  +4.0.
- **The pass is narrow and conditional:**
  - it needs f* 0.0615 (at f* 0.034 the headline cell sits at +2.06);
  - it needs O1, the leakage and the randoms applied jointly; with either alone it STANDS;
  - its distance from the central values is 3.2 sigma, one-sided p 7.8e-4.
- **On LCDM's side**, the same corner fails LCDM at -3.9, so G13a stays a row where the two models need opposite edges.
- **A grade that would bear weight needs** the two-halo amplitude in the band and the per-tile leakage pinned. Those are
  the two largest carriers, and neither has a measured central value today.
- Candidate words for Carl (none adopted here):
  - G13a FAILS (unchanged);
  - G13a NOT DECIDED (RED TEAM / CORNER), with the conditions above.

## Controls

| control | result |
|---|---|
| pins (12 files, sha256 prefixes) | all match |
| K0a grader | BASE = ZN4 +4.408134 / +4.073681 / +4.130087 / +3.809013, \|dZ\| 0; dump sums reproduce every job's A and pred, both footings, 2e-16 |
| K0b RTG13 quadrature | +2.691 / +2.653 / +2.183 / +2.146, within 0.004 |
| **K0c factor route vs RTG13 GASP** | **FAIL: 1.3e-4 against 1e-6** (data side identical; pred to 1.5e-5); see D1 |
| K0d R1 alone | +4.6408 / +4.2946 = M3A1 |
| K0e data singles | C4d, C4e, C4a1 exact; C4c 1.1e-3 from the 3-decimal F table (line 0.02) |
| K0f LCDM base | within 4e-4 of LFX1 |
| planted model | Z = 2 reads REACHES; Z = 2.01 reads STANDS |
| MUTATE (every carrier reversed) | Z +8.35 / +7.71 / +8.16 / +7.53 (raised in every cell); check fails (STANDS); bites |
| Lean | `CSC1.lean` 8 theorems by `decide` (the corner readings from Z x 1000), exit 0; `CSC1_MUTATE.lean` (generous canonical flipped) exit 1 |

**Disclosures.**
- Not blind. The by-hand expectation, on record: the generous corner at about +0.9 to +1.3 (REACHES) and the strict
  corner at about +3.8. The generous expectation was too low by about 0.4 to 0.8: the joint result is +1.67 to +2.06,
  so the reading is closer to the line than expected.
- Rows 2 and 3 keep RTG13's canonical A-sizes on alt.
- F(z_l) is read from M3A1's printed 3-decimal table, because the KiDS column cache was not on disk.
- The grader ran one job at a time at nice 15, 73-121 s per job, 22 jobs.
- Nothing outside this folder was written. project_apeiron was never opened.

## Files

- `CSC1_CRITERIA.md`, `DEPARTURES.md`, this file.
- `csc1.py` -> `csc1.out`, `csc1.json`, `run_main.log`.
- `csc1_d1.py` -> `csc1_d1.out`, `csc1_d1.json`, `run_d1.log`.
- `cache_jobs/` (per-job cells and per-cluster dumps), `factors/` (the gas-edge x R1 factor files).
- `CSC1.lean`, `CSC1_MUTATE.lean` and their `_lean.out`.
