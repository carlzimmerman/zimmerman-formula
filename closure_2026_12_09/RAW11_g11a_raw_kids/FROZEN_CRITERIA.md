# RAW11 frozen criteria: G11a rebuilt from the raw KiDS shear, every inherited assumption replaced or swept

- **Committed alone** (with `ASSUMPTIONS_LEDGER.md` and the lane's `.gitignore`), before any script of this lane and
  before any number it forms. Never edited after; changes go to `DEPARTURES.md`, marked POST HOC if after numbers.
- **Asked for by Carl** ("Yes, GO on downloads", relayed by the opening session, 2026-12-09): rebuild each failing gate
  from raw data with our own pipeline. This lane is G11a. **No download is needed**: every raw input is already on
  disk (DR4.1 gold shear, 17.7 GB, June; KiDS-Legacy shear, KLG1, 2026-12-08; the KiDS DR4 bright sample with
  ANNz2 and LePhare). If a fetch turns out to be needed, it is made from official archives only, saved under the
  lane's git-ignored `raw/`, and stated in `DEPARTURES.md` before use.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2. Rule 6 and P9
  stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Adopts nothing; changes no gate
  word or sample (Carl's decision).
- **Not blind in the strict sense.** The gate's numbers on B21's data, and KSY1 / HFG1 / KLG1's restacks with
  B21's amplitude, are known. The new elements (our own level, our own covariance, every swept assumption, the
  joint test with G11c) are fixed here before any of them is computed.

## 1. Data: our own stack from the raw shear (ASSUMPTIONS_LEDGER section A)

**Lenses.** The gate's sample: W10, the 181,477 lenses of `real_research/data/lensing_rar/lr_lenses.npz`, in B21's
four bins of log M* (8.5, 10.3, 10.6, 10.8, 11.0).

**Estimator.** KSY1's, recoded in `raw11_stage.py`: per pair, tangential ellipticity e_t, weight
w_ls = w_s Sigma_crit^-2, ESD = sum(w_ls e_t Sigma_crit) / sum(w_ls); B21's 15 log bins in R from 0.03 to 3 Mpc;
flat, Om 0.3, H0 70.

**Staged variants** (all accumulated in one pass per catalogue):
- source cut z_B > z_l + dz, dz in {0.1, **0.2**, 0.3};
- Sigma_crit: **point Z_B**, or Sigma_crit^-1 averaged over a Gaussian p(z) with five Gauss-Hermite nodes, clipped at
  z > 0 (DR4.1: sigma = (Z_B_MAX - Z_B_MIN) / 2; Legacy: sigma = 0.05 (1 + Z_B));
- additive term: **none**, or the per-tile weighted mean of e1, e2 removed (tile = THELI_NAME);
- lens redshift: **ANNz2** (`lr_lenses.npz`), or LePhare `REDSHIFT` from `KiDS_DR4_brightsample_LePhare.fits` matched
  by position (<= 0.5 arcsec; unmatched lenses keep ANNz2, count printed);
- randoms: one uniform sky point per lens, drawn per mass bin, kept if a W10 lens lies within 0.05 deg, given the z
  (and for the LePhare set, the LePhare z) of a random lens of the same bin (seed 20261209).

**Data cells (96 per catalogue).** dz (3) x Sigma_crit (2) x additive (2) x lens z (2) x randoms {off, **on**}
(2) x boost {off, **on**} (2). Boost: B_b(R) = [sum_lenses w_ls / N_L] / [sum_randoms w_ls / N_R] per bin and
radius; corrected ESD = B_b x ESD_lens - ESD_rand (boost without randoms: B_b x ESD_lens).
**CENTRAL-D** = the bold choices: dz 0.2, point Z_B, no additive term, ANNz2, randoms on, boost on.

**Shear calibration m**, swept in {0, **-0.02**, -0.04}: ESD / (1 + m). It enters only the absolute grade.

**Covariance.** Primary: 200-patch jackknife over the lenses (KSY1's RA-quantile strips, 100 per hemisphere;
randoms assigned by the same edges), factor (N - 1) / N, Hartlap factor (200 - p - 2) / 199 on every inverse
(p = the number of points inverted). Fragility form: B21's 60 x 60 correlation x our jackknife sigma (HFG1's form).

**Catalogues.** Primary: DR4.1 gold (the gate's KiDS-1000 shear). Second: KiDS-Legacy.

## 2. Model: the gate's own model, with its external inputs swept (ASSUMPTIONS_LEDGER section C)

- **Harness:** ISO1's `build()` with FBR1 A2's counted-once fix, exec'd read-only from
  `closure_2026_12_03/ISO1_g11a_isolation_selection/iso1_g11a.py` (definitions only), old inputs (`sls1_nb.npz`, no
  mask): this is the model behind the gate's +0.142 / +0.139. Variant c for the word; m and p for FRAGILE.
- **CENTRAL-M** = FBR1 R6cX CENTRAL: d_all +0.095, d_imf +0.15 (early types), gas x 1, f_hot 0, a1 on, c_F 0.013.
- **Model cells (432 per footing):** d_all in {-0.10, 0, +0.095, +0.24} x d_imf in {0, 0.15, 0.24} x gas in
  {0.5, 1, 2} x f_hot in {0, 1} x a1 in {0, 1} x c_F in {0.005, 0.013, 0.024}.
  - gas scales the record's gas term: M_gal = M* (1 + g 10^(-0.69 log M* + 6.63)) + f_hot M*, for the lenses (the
    bin histograms rebuilt from log M*) and for the neighbours (each neighbour mass bin MJ mapped through the same
    relation at its own M*, which is found by inverting the record's formula). The host term follows the lens.
  - d_all and d_imf are applied exactly as KRR1's (c) applies them (to M_gal; neighbours d_all + d_imf / 2).
- **FAVOURABLE-M:** FBR1's FAVOURABLE corner as `corner_set` builds it (it may choose KRR1's a2). A cell that passes
  only through a model whose a2 term is on is labelled **rests on LCDM-calibrated a2** and cannot carry NOT DECIDED.

## 3. Grades

**GRADE-S (primary, the shape).** Per mass bin b, a level lambda_b is fitted by GLS on that bin's points in
0.08-0.45 Mpc (G100, G200, G300) against the cell's model, with the cell's covariance. The data are divided by
lambda_b (covariance by lambda_b lambda_b'). Then KRR1's grade: each of the five groups passes iff |A - 1| <= 2
sigma (GLS amplitude on the group's sub-covariance); chi^2 over the 44 graded points (R >= 0.08 Mpc) passes iff
p >= 0.01 with 40 degrees of freedom (44 - 4 levels). A grade passes iff all five groups and the chi^2 pass.
m cancels exactly here (check K-m).

**GRADE-A (absolute, information; and the joint test's partner).** lambda_b = 1, m swept, the same grade on 44
degrees of freedom.

**G11c from raw (the symmetry row, Carl 11-13).** V3W W3's statistic (`rebuild_2026_10_22/V3W_v3s_weak_spots/
w3_lensing.py`, D1), executed read-only with F2's machinery: A = GLS amplitude of the data over the law's stacked
model at R <= 0.31 Mpc, stat sigma scaled by max(1, sqrt(chi2_min / (n - 1))), V3W's own sys term (M* +-0.2, cold gas
+-0.2) recomputed on the new data, sigma_tot their quadrature sum. Passes iff |A - 1| <= 2 sigma_tot. Our data enter
through F2's `data_native(h, Ydata=...)` exactly as B21's do (their Om 0.2793 distance conversion is kept, a
< 1 % difference from the estimator's Om 0.3, stated); the covariance is ours scaled by the same factor.
Evaluated for every data cell x m.

## 4. Words (per footing, never pooled; primary catalogue DR4.1)

- **PASSES** if GRADE-S passes at CENTRAL-D x CENTRAL-M (variant c).
- Else **NOT DECIDED** if at least one **credible rescue cell** exists: a (data cell, model cell) pair, model cell from
  the 432 or FAVOURABLE-M, where GRADE-S passes, the model does not rest on a2, and G11c from raw passes on the same
  data cell for at least one m. The rescue cells are named by the assumptions they change.
- Else **FAILS**. If rescue cells exist but none is credible, that is printed beside FAILS with the reason (G11c
  breaks / a2 only).
- **FRAGILE** is added if the word differs under: KiDS-Legacy (the same rules), the fragility covariance form, or
  the layout variants m / p (CENTRAL cell only for these).
- Lane word: "G11a FROM RAW: <word> [FRAGILE]".

**Per-assumption table (the lane's main deliverable).** From CENTRAL-D x CENTRAL-M, each ingredient is changed alone
to each swept value. For each: the change in GRADE-S log A at 0.5-1.1 Mpc (G1M) and at 1.3-2.7 Mpc (G3M), in dex
and in sigma. **MOVES** if |Delta log A_G1M| >= 0.02 dex (KRR1's MU line); **CLOSES** if G1M then passes. Printed
for both catalogues and both footings; the same table for G11c's A beside it (the symmetry rule).

## 5. Controls (any failure: NO VERDICT, with the would-be words printed)

| id | what | line |
|---|---|---|
| K-repro | the stage's lens rows at (dz 0.2, point, none, ANNz2) reproduce KSY1's `ksy1_perlens_R.npz` (DR4.1) and KLG1's `klg1_perlens_LEGACY.npz` (Legacy) sums WGt, WW per lens | max rel 1e-6 where nonzero; zero patterns equal |
| K-model | the harness, with B21's data and covariance, reproduces `fbr1_g11a_audit.json` R6cX CENTRAL chi^2 | 1e-9 rel, both footings |
| K-G11c | the G11c machinery with B21's data reproduces V3W's A 1.1290 / 1.0347 | 1e-4 abs |
| K-m | GRADE-S at CENTRAL with m = 0 and m = -0.04 | identical to 1e-10 |
| K-plant | real source positions, weights and Sigma_crit; ellipticities rotated by a fixed random angle per source (seed 20261209); plus the footing's CENTRAL-M model injected as shear per pair (log-log interpolation of its 15 points per bin). GRADE-S at the CENTRAL cell (no randoms or boost for the plant) | PASSES, each footing |
| K-plant-exact | the noise-free injected sum, sum(w_ls DeltaSigma_plant(R)) / sum(w_ls), against the model at the bin's points | within 3 % at R >= 0.08 Mpc |
| K-mutant | the same, the injected model multiplied by 10^0.142 for 0.5 <= R <= 1.1 Mpc (the gate's gap) | FAILS, each footing |
| K-cross | cross shear at CENTRAL-D, chi^2 on 44 points with the jackknife covariance | p >= 0.01 |
| K-rot | rotated ellipticities, no plant, CENTRAL-D lens rows: chi^2 against zero | p >= 0.01 |

Information beside the controls: the mutant's own sweep (does any cell rescue the planted gap? this states the
grid's reach); the count of LePhare matches.

## 6. Information (sets no word)

- Isolation rows, CENTRAL-D data, each with its own model where the record has one: f20, f30 (ISO1 info inputs),
  HF230 (`sls1_nb.npz` with LTP1's host-free mask, as HFG1). Information only; the gate's sample is W10.
- GRADE-A at CENTRAL for both catalogues and both footings (the absolute level of our own calibration against the
  model), and lambda_b per bin (our level against B21's: the kappa_b of earlier lanes, recomputed).
- The count of passing cells in the sweep, by which ingredients they change.

## 7. Process

- Code committed before the real read. An independent Opus subagent reviews the scripts against these criteria
  before the read; its findings become departures D1, D2, ... in `DEPARTURES.md`.
- The stage prints only controls and counts, never an ESD; the grade runs once per footing and is not re-run with
  changed choices.
- Compute: two stage processes at most (one per catalogue), nice 17, BLAS threads 1, checkpoint on SIGTERM; the grade
  in one process. Staged sums go to the lane's git-ignored `raw/` (never committed).
- A Lean file certifies the word arithmetic (group test, chi^2 line, the word and credibility logic) if the record's
  Lean toolchain runs; if not, that is stated.
- Outputs: `raw11_*.py` -> `.out` / `.json`; `RESULT.md` with the per-assumption table and a word per footing.
