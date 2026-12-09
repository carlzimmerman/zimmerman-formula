# KLC1 frozen criteria: G13a's form B side on KiDS-Legacy (PRX1's D13-B), with ZN4's frozen G-OUT-M3 grader

- **Status: FROZEN on commit.** Committed alone, before any KiDS-Legacy number around a cluster is computed. Written
  2026-12-09. The only runs made before this commit are on KiDS-1000 (an open-trace of ZN4's grader on its committed
  inputs, which reproduced +4.408 / +4.074 canonical and +4.407 / +4.070 alt; it found the three files listed in
  section 3).
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2, read side by side
  from the same run. Rule 6 and P9 stay ADOPTED. Form B's cold component is cold dark energy, a gravitating field
  component, never a particle. Adopts nothing.
- **Governing file.** PRX1 (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`, section 1),
  adopted by Carl's decision 2026-12-09b (`closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md`).
  D13-B: outer tangential shear at 1.42-3 Mpc around the same eRASS1 G-OUT-M3 clusters from a survey other than
  KiDS-1000 or a deeper KiDS release; KiDS-Legacy is named. Line (PRX1 1(b)): ZN4's G-OUT-M3 Z, the frozen grader with
  only the shear profile and its covariance replaced; PASSES if |Z| <= 2 in both h cells (h 0.672 / 0.686), else FAILS.
- **The gate word.** This lane writes a RESULT for Carl's decision. It changes no gate word until he dates one.
- **No fetch.** No web fetch of any kind. The KiDS-Legacy catalogue on disk
  (`real_research/data/lensing_rar/klg1_kids_legacy/KiDS_Legacy_NS_unblind_final.fits`, 40,894,394 rows,
  sha256 954aaad3...ab40, fetched by KLG1 under Carl's GO) and the KiDS-1000 catalogue on disk
  (`real_research/data/lensing_rar/KiDS_DR4.1_SOM_gold_WL_cat.fits`, 21,262,011 rows) are read; neither is copied,
  decompressed again or committed.

## 1. Independence (stated before any number)

KiDS-Legacy is a deeper, re-processed release of the same survey. Over KiDS-1000's footprint most of its sources are
the same galaxies with re-measured shapes, weights and photometric redshifts, so shape noise and sample variance are
largely shared with KiDS-1000. **It is a deeper release, not an independent survey.** PRX1 names it explicitly as
D13-B, so its reading sets the form B side of G13a under PRX1; agreement with KiDS-1000 is the expected outcome whatever
gravity does. A DES, HSC or Euclid profile would be the independent check; none is on disk.

## 2. Clusters

- **The list is ZN4's, exactly:** the 326 eRASS1 clusters of X7's committed `x7_measure_percluster.npz` (= X2's
  replay = F1's), in that order. G-OUT-M3 is the heaviest catalogue-MGAS500 tercile of those 326 (109 clusters; edges
  7.37e12 and 1.73e13 Msun). Membership and tercile edges are taken from the 326 and never recomputed on Legacy.
- **Footprint / acceptance rule (F1's, unchanged):** a cluster is measured on Legacy if it passes F1's acceptance in X7's
  loop: at least 200 sources behind it inside 3 Mpc (h 0.70) and at least 5 of up to 10 random apertures (1-3 deg away)
  holding more than half the cluster's count. The loop runs over the same 920 eRASS1 candidates in the KiDS boxes with
  the same seed (20261022), as X7 ran it.
- **Clusters not accepted on Legacy are dropped** by zero weight (E set to 1e9, every shear array 0), so array order,
  jackknife patches and tercile membership stay ZN4's. Clusters accepted on Legacy but not in the 326 are discarded.
  The number of the 326 and of M3's 109 that are dropped is reported. **More than 11 of M3's 109 dropped (10 %):
  NOT EVALUABLE.**
- Random-aperture positions: the rng is the same, but a candidate accepted on one catalogue and not the other shifts
  the stream, so Legacy's random positions need not equal KiDS-1000's (as KLG1's D1). They are random apertures either
  way; this is stated, not corrected.

## 3. Measurement: X7's chain, re-run on Legacy with input paths swapped

ZN4's measured shear is X7's per-cluster stack (F1's estimator, X7's replay). The grader reads exactly three files that
carry it (open-trace, section 0): `rebuild_2026_10_22/X7_cluster_core_significance/x7_measure_percluster.npz`,
`.../x7_analysis_results.json` (X7's calibrated A_CAL and s_CAL; the grader's s is s_CAL x A / A_CAL) and
`rebuild_2026_10_22/X2_cluster_outskirts/x2_replay_percluster.npz` (the same per-cluster stack in X2's format). These
three are the "shear profile and its covariance" of PRX1 1(b). KLC1 rebuilds all three on Legacy with X7's own scripts:

1. `x7_extract.py` (column cache: finite RA, DEC, e1, e2; weight > 0; Z_B <= 1.2; 0.2 deg sky-cell order; PSF_e1,
   PSF_e2, THELI_NAME -> tile id). Legacy has no THELI_INT column; it is written as 0 (not used by any later step).
   Columns read on Legacy: RAJ2000, DECJ2000, e1, e2, weight, Z_B, PSF_e1, PSF_e2, THELI_NAME (KLG1 ARRIVAL's
   picker gives the same first six names).
2. `x7_psf_regression.py` (PSF-leakage coefficients per N/S patch x KiDS-1000 Z_B bin, and per tile), re-fitted on
   Legacy's own sources.
3. `x7_measure.py` (F1's estimator: sources behind by Z_B > z_l + 0.2 and Z_B <= 1.2; Sigma_crit from point Z_B with
   F1's distance table; 8 log bins 0.15-3 Mpc; OUTER = bins 6-7, 1.42-2.06 and 2.06-3 Mpc; randoms subtracted;
   boost = den / den_r; 200 rotated realisations). One addition: the cross-channel random-minus-random term (DRRx),
   which X2's npz carries and X7's did not save, is written too. Nothing else changes.
4. `x7_analysis.py` (A_CAL, s_CAL: max of the 2000-draw cluster bootstrap and the 30-patch jackknife, as X7).

Each script is executed from its committed source text with only its input/output paths substituted (and the DRRx line
and THELI_INT fill above); outputs go to this lane's folder or session scratch, never into the X7 or X2 folders.

**Tomography and photo-z:** as ZN4, point Z_B with the z_l + 0.2 cut and Z_B <= 1.2; no tomographic n(z) is used by
ZN4's estimator, so none is needed. Legacy's own six tomographic bins (to Z_B 2.0) are not used.

**Multiplicative bias:** ZN4's estimator applies one constant, m = -0.01 (F1). Legacy's e1, e2 carry no multiplicative
correction (catalogue readme, per KLG1 ARRIVAL), as KiDS-1000's did not. **Legacy's own per-tomobin m values are not on
disk** (searched; none stored), and no fetch is allowed. Primary: F1's constant m = -0.01, unchanged. The missing
per-bin m is carried by the frozen bracket variant of section 5. (KLG1 anchored its amplitude with kappa_b and needed no
m; G13a's statistic is an absolute amplitude, so no anchor is applied here.)

**PSF leakage:** the grader subtracts X7's leakage template (leakP) built from step 2's coefficients. On Legacy, e1 and
e2 are already c-corrected and recalibrated; the template is still built from Legacy's own regression (primary, same
pipeline), and the variant without it is a frozen fragility row.

## 4. Grade

- **Grader:** ZN4's G-OUT-M3 path exactly as RTG13's `rtg13_grade.py` drives it (ZN1's `zn1_grade.py` text with ZN4's
  substitutions, `zn4_shapes.json`, GS4's measured gas +0.005 dex: the job that gives +4.408 / +4.074). `klc1_grade.py`
  adds one thing: the grader's worker process runs under `klc1_shim.py`, which redirects the open() of the three files
  of section 3 to the Legacy set. Prediction code, model, mass, gas, stars, shapes and line are untouched. The redirect
  hits are logged and must be non-zero for both npz files and the JSON.
- **Covariance:** ZN4's own: X7's s_CAL on the new stack (cluster bootstrap / 30-patch jackknife, max), carried by the
  grader as s = s_CAL x A / A_CAL.
- **Radial bins:** ZN4's OUTER band (two bins, 1.42-3 Mpc physical), unchanged.
- **Cells:** h 0.672 and h 0.686; footings canonical and alt, each read on its own.
- **Primary cell: f* 0.034** (the cell PRX1 quotes, +4.408 / +4.074 on KiDS-1000).
- **Word, per footing:** **PASSES** if |Z| <= 2 in both h cells at f* 0.034; else **FAILS**.

## 5. Frozen variants (FRAGILE if any gives the other word, per footing)

| id | change | how |
|---|---|---|
| F0615 | f* 0.0615 (ZN4's second graded f*) | grader job at f* 0.0615 |
| LEAK0 | no PSF-leakage template subtraction | Legacy set with leakP = 0 |
| RANDOFF | no random-aperture subtraction | Legacy set with D, Dx := Draw, Drawx |
| PZ03 | stricter source-behind-cluster cut, Z_B > z_l + 0.3 | `x7_measure.py` re-run with 0.2 -> 0.3, then step 4 |
| MLO / MHI | m bracket for the missing Legacy per-bin m: m = -0.03 and m = +0.01 (F1's -0.01 +- 0.02, RTG13's 2 % ceiling) | A and s both scale by (1 - 0.01) / (1 + m); Z recomputed |

A FRAGILE mark names the variant(s) that flip it. If only MLO / MHI flip it, the RESULT names Legacy's per-bin m as the
datum that decides the row.

## 6. Controls (any failure: NOT EVALUABLE, would-be words printed beside)

| control | line |
|---|---|
| **K0** | The same chain (steps 1-4 and the grader) run on the KiDS-1000 catalogue on disk reproduces X7's committed npz (every field ZN4 reads: D, E, den, den_r, DRR, Dx, Ex, m3to8, leakP, leakT, psfpat; and X2's npz fields incl. DRRx) to 1e-9 x max abs value, and the grader reproduces ZN4's G-OUT-M3 Z (+4.408 / +4.074 canonical, +4.407 / +4.070 alt; RTG13's cache) to 1e-6. |
| **K1 plant** | Form B's predicted M3 amplitude (the grader's own pred per h cell, canonical, f* 0.034) planted into the Legacy stack as pred x C*-template / boost per cluster (template from X7's analysis code on the Legacy set), (a) noise-free: |Z| < 1 required (expected about 0) in both h cells; (b) on top of Legacy's rotated-source realisations r = 0..4 (t channel, cluster minus random mean): median |Z| over the 5 < 1 in both h cells. leakP = 0 in the plant sets. |
| **K2 cross-shear null** | Legacy set with D := Dx (45-degree-rotated shear), leakP = 0: A_x / s for M3 OUTER, |A_x / s| <= 2 in both h cells, per footing. |
| **MUTATE** | the same rotated-shear set read as the data: Z must move by more than 2 from the primary in every cell (bites). |
| **Redirect** | non-zero redirect hits on all three files in every Legacy job; zero on the K0-committed job. |
| **Lean** | `KLC1.lean` encodes the reported Z values and the word rule and checks the printed words: exit 0. `KLC1_MUTATE.lean` has one entry flipped: exit 1. |

## 7. LCDM beside (information only)

LCDM's side on the new profile with `hsb1.py` and `hsb1_a2.py` unchanged at their current central values: job RRC
((1 - b) 0.925, record-only central, RC convention, HSB1 addendum A1) and job A2C (eRASS1's weak-lensing M500, q = 1,
HSB1 addendum A2), both f*, LFX1's harness, under the same redirect; HSB1's word rule (PASSES if some graded f* has
|Z| <= 2 in both h cells). Printed as information. **The LCDM word under PRX1 still needs D13-L1 or D13-L2, which do not
exist on the record; the like-for-like word stays CANNOT BE DECIDED until they do.** Caches go to this lane's folder.

## 8. Order of work

1. This file committed alone.
2. Code committed before any Legacy run.
3. K0 on KiDS-1000. Then the Legacy chain, one process at a time for the measurement, `nice`, BLAS threads 1. Free
   disk checked first; the column caches (about 2 GB each) live in session scratch and are deleted at the end.
4. Grade, variants, controls, LCDM row, Lean, RESULT.
5. A departure, if any, is written in DEPARTURES.md and committed alone before the number it touches; none may change
   the cluster list, the bins, the line, the cells or the words.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
