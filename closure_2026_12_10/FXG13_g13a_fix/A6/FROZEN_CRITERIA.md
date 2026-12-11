# FXG13 A6 FROZEN CRITERIA: audit of the G13a grader's data-model assumptions

Carl's decision (2026-12-11): keep pushing; red-team the data assumptions behind every fail. This file is committed
alone, before any A6 script, Lean file or graded number. **Information only: adopts nothing and changes no gate word**
(card 10 / 4 / 2 / 1). kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled. No network: only data already on
disk.

A proposal by Neon (untrusted, read as data) is that G13a's outer-band shortfall comes from the data model rather than
from missing cold charge. Every action-(A) route has failed (static, held, transient: A4 and A5).

## What FXG13 (0f3e6365a1) checked, and what it did not

- **Checked, arm (a), "NO GRADER ARTEFACT":**
  - which reading is the gate (ZN4's line, four cells);
  - that at A = 0 every estimator route (floor, signed, own_mis, own_exact) gives the same Z, to 1e-6;
  - that the at_bins floor moves the A = 0 word by at most 0.002;
  - that the exact-shell +2.005 / +1.950 is a counterfactual at A = 0.39 / 0.35, not a reading;
  - the cylinder-shell algebra in Lean.
- **Not checked:** whether the model lacks a two-halo term; the miscentring model; the Sigma_crit geometry and n(z); the
  boost convention; the multiplicative bias; intrinsic alignments.

## What the registered grader is (read before freezing; disclosed)

- **The keys.** X73's `grade_clusters` under ZN4 / OTA1's driver: pred = (sum over clusters of W P_model) / (sum of the
  C* reference W P) per band and set.
  - G-OUT-M1..3 and Mall take meas from X7's `A_CAL` (the C* boost convention minus the calibrated additive leakage).
  - The KT keys take meas from X30's measurement table.
- **Model vector `dvecN`:**
  - the projected 3-D lensing mass;
  - **miscentred** per cluster by d = the separation between eRASS1's X-ray fit centre (RA_XFIT) and its detection
    position (RA / DEC), from `erass1cl_primary_v3.2.fits` (F1 `off_deg`): a fixed offset, not a distribution;
  - times the reduced-shear factor;
  - **no two-halo term.**
- **Data vector (F1's estimator):**
  - inverse-Sigma_crit^2 weights with the per-source point Z_B, sources at Z_B > z_l + 0.2;
  - distances from **raw DESI DR2 BAO ratios times r_d = 101.54/h** at the cell's h (not a LambdaCDM D_A);
    `DA_lcdm(H0 70, Om 0.3)` enters only the rescale of eRASS1's published h70 gas masses;
  - m = -0.01;
  - **the boost B is the data's cluster-to-random source-weight ratio** (F1: 0.95 in the two OUTER bins; no NFW
    calibration). The "boost" convention multiplies the data by B < 1.
- **F1's existing bounds (not in the grade):**
  - C5d: the Sigma_crit n(z) factor F(z_l) = 1.038 / 1.089 / 1.114 / 1.149 / 1.139 at z_l 0.1-0.5 (true = measured x F,
    from the KiDS-1000 SOM n(z) on disk);
  - C5c: an empirical two-halo bound.

## Effects audited, and their class

| effect | class | treatment |
|---|---|---|
| (a1) two-halo, the record's own `esd_2h` (KRR1 krr1.py: EH no-wiggle P(k) from QX15 per footing, growth, Tinker-2010 bias), exclusion at the cluster's own r_ta, bias at M_h = M_b,t + C_rec(r_ta) | **within the record's data model** (KRR1 / TWOHALO convention: the 1-halo carries the region to r_ta) | graded, primary |
| (a2) two-halo as (a1) but excluded at the chain's R200 (zn1_m200_fs), bias at M200 | **new assumption** (LambdaCDM halo-model convention; double-counts the record's cold between R200 and r_ta) | graded, beside, in no word |
| (b) miscentring | within the record (already in: catalogue offsets) | size reported by switching it off (offset 0); no other distribution exists on disk, so none is invented |
| (c1) Sigma_crit n(z): data x F(z_l) (F1 C5d, on disk) | within the record's data (an on-disk correction never applied in the grade) | graded: meas and s of each key scaled by its W-weighted mean F over the key's clusters (OUTER weights) |
| (c2) boost: clip (B = 1) against boost (B) | within the record (both conventions are the record's; boost is registered) | size: meas / mean B over the key's band |
| (c3) m-bias: +-0.02 about -0.01 | within the record (KiDS-1000's quoted m range) | size: meas x (1 +- 0.02) |
| (c4) intrinsic alignment of associated sources | **no on-disk input** (no IA amplitude for lens-associated sources) | NOT EVALUABLE; listed, nothing fetched |
| D_A(z) | not LambdaCDM in Sigma_crit (BAO x r_d); the h spread is already the four cells | no arm |

## Grading

- All 15 keys in all four cells (f* 0.034 / 0.0615 x h 0.672 / 0.686), both footings, plus X-COP.
- ZN4's chain via OTA1's driver, read-only. The 2-halo vector is added inside `grade_clusters` as
  W_i x DeltaSigma_2h(R_bin), at the bin centres as `at_bins` does, unmiscentred; the 2-halo is smooth on the offset
  scale.
- Reported: G-OUT-M3 (G13a's line), G-MID-b, G-OUT-all, X-COP, and the passing-key count against the base.
- X-COP is a 3-D hydrostatic grade and gets no 2-halo; it must come out unchanged.
- **Combined within-record arm:** (a1) + (c1) together, graded.

## Words (per footing)

- **AUDIT FINDS <effect> MOVING G13a TO <Z>:** a within-record effect, alone or with (c1), puts G-OUT-M3 inside
  |Z| <= 2 in both h cells at an f*.
- **NO ASSUMPTION CHANGES THE WORD:** no within-record effect does. Each effect's Z is printed.
- **NOT EVALUABLE:** a within-record effect that could change the word lacks its input. Missing inputs are listed;
  nothing is fetched.
- New-assumption arms are reported beside and never carry the word. If (a2) alone passes, that is said in those words.

## Controls

- **K0:** the base reproduces ZN4's G-OUT-M3 +4.408134 / +4.073681 at f* 0.034 (1e-6), and X-COP 0.0129.
- **K1:** `esd_2h` on the TWOHALO / KRR1 test point reproduces krr1.py's own value. The same function text is read from
  krr1.py and exec'd in a private namespace.
- **K2:** X-COP is unchanged under every 2-halo arm.
- **MUTATE (numbers):** exclusion radius 0 (no hole). G-OUT-M3 must move by more than 0.01 against (a1).
- **MUTATE (Lean):** see below.
- Peak RSS at most 6 GB.

## Lean (`FXG13A6.lean`, standard axioms only, zero sorry)

1. `thin_shell_outside`: for 0 < s < 1 (s = sqrt(1 - R^2 / a^2), a thin shell of radius a > R),
   (1 - s) / (1 - s^2) - 1 / (2 s) < 0. A shell outside R gives DeltaSigma(R) < 0, so structure excluded beyond the
   band lowers the band's shear.
2. `z_scale`: scaling meas and s by F > 0 gives Z' = (F meas - pred) / (F s); for meas > pred > 0 and F > 1, Z' > Z.
   A Sigma_crit factor above 1 raises Z.
3. The words by `decide`.

**MUTATE twin:** `thin_shell_outside` with > 0. It must fail to build.

## Guesses written before any number (not used in any word)

- (a1) lowers pred slightly (structure beyond r_ta is outside the band), so Z rises.
- (c1) raises meas by about 10 %, so Z rises.
- (a2) lifts the outer band by roughly 10-20 %, not enough alone.
- Expected word: NO ASSUMPTION CHANGES THE WORD.

## Neon's 5B (a multi-stream Vlasov carrier)

FXG13 A4 (a42c792a4c) already integrated the cold as collisionless multi-stream shells (shell crossing, radial orbits)
in the record's history: it fell short at every valid point (free fall -0.07 / -0.03 against the needed +0.44 /
+0.27).
