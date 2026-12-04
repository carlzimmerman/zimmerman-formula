# HFG1 frozen criteria: G11a around host-free lenses with the measurement's own errors, and whether isolation has converged

- **Committed alone,** before any script of this lane and before any number it forms.
- **Asked for by the owner in this session's chat:** "keep pushing the theory forward" (2026-12-04). Search lanes are
  launched without asking (owner, 11-02).
- **POST HOC and not blind.** KSY1 (origin 8499183abb) graded G11a on the host-free lenses with B21's covariance scaled
  by the host-free / W10 jackknife ratio. Under that reading, G1M and G3M pass and G11a FAILS: canonical on G100 and
  chi^2, alt on chi^2 alone. KSY1 left grading G11a on host-free lenses as "a new choice, the owner's call". This lane
  supplies the two facts that choice needs. It changes no word.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2. Rule 6 and P9
  stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. No download. Adopts nothing.
- G11a's frozen word on B21's sample (FAILS / FAILS) is unchanged. Grading G11a on another sample would be the owner's
  dated decision.

## 1. The two questions

1. **With the measurement's own errors, does form B pass G11a around host-free lenses?**
   - KSY1's T3 found the record's jackknife sigma 1.19 times B21's analytic sigma at 0.5-2.7 Mpc on W10.
   - B21's analytic covariance may not hold the sample variance at large R.
2. **Has isolation converged at the host-free cut?**
   - The cut is dmin >= 230 Mpc: no neighbour at least 0.3 dex more massive within R_h and |dchi| < 230 Mpc.
   - If hosts leak through photo-z errors larger than 230 Mpc, a stricter window will move the 0.5-1.1 Mpc reading
     again. If it does not, the reading is not a leakage artefact of the cut.

## 2. Sets, inputs and models

**Sets** come from `closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/hostfree.npz`, key `dmin`, over the
181,477 W10 lenses. Their sizes are checked (KA-sets).

| set | cut | lenses | neighbour counts |
|---|---|---|---|
| **HF230 (primary)** | dmin >= 230 | 40,667, KSY1's HF | `sls1_nb.npz` |
| HF345 | dmin >= 345 | 26,826 | recounted here |
| HF460 | dmin >= 460 | 19,347 | recounted here |

- **Recounts:** ISO1's counting code, exec'd read-only from `iso1_nb.py` up to its
  `# ---------------- (b) known answer: host-free set` marker, as KSI1 does. They are saved as
  `real_research/data/lensing_rar/hfg1_nb/hfg1_nb_{HF345,HF460}.npz`, with keys I, zb, mlim and the count keys.
- **Models:** ISO1's `build(nb_path, mask)` per set, CENTRAL corner R6cX, k = 3 (KSY1's `modelS`). The FAVOURABLE
  corner comes from `corner_set`, as KRR1's logic needs. Variants m and p are fragility checks on HF230.
- **Measured profiles:** KSY1's per-lens R-binned sums, `real_research/data/lensing_rar/ksy1_perlens_R.npz`, with KSY1's
  `profile()` and its 50-patch leave-one-out replicates. The code is copied verbatim.

## 3. The data form and covariance of this lane

**Primary, "own":**
- D_S = kappa_b x ESD_rec,S, where kappa_b is KSY1's per-mass-bin factor: the mean of B21 / ESD_rec,W10 over the inner
  group 0.08-0.45 Mpc. That is the record's own measurement, put on B21's amplitude by W10's inner profile.
- C_S = Corr_B21 (x) sigma_S sigma_S^T. Corr_B21 is B21's 60 x 60 correlation matrix. sigma_S = kappa_b
  sigma_jk(ESD_rec,S) per point, the 50-patch jackknife sigma with the (n - 1) / n factor.
- In short: B21's correlation structure, with the measurement's own variances.

**Fragility forms (the word is FRAGILE if either gives another word):**
- F1: KSY1's additive form, D_S = B21 + kappa_b (ESD_rec,S - ESD_rec,W10), with the own covariance C_S.
- F2: the primary D_S with the per-group jackknife covariance. Each group's sub-matrix is the full 50-patch jackknife,
  with the Hartlap factor (50 - n_g - 2) / 49. The chi^2 stays on C_S, because the 48 x 48 jackknife is singular at
  50 patches.

**Reproduction:** KSY1's additive form with KSY1's covariance must reproduce `ksy1.json` (KA-HF).

## 4. Statistics and words (per footing)

**Grade:** KRR1's, unchanged. A group passes if |A - 1| <= 2 sigma, where A is the GLS amplitude of the model against
the data on that group's sub-covariance. The chi^2 over the 48 graded points passes at p >= 0.01.
- PASSES if CENTRAL passes.
- Else NOT DECIDED if FAVOURABLE passes.
- Else FAILS.

**W-A, the primary word.** G11a on HF230 with the own covariance: **PASSES / NOT DECIDED / FAILS**. It is FRAGILE if
variant m or p, or F1 or F2, gives a different word. Each failing group and the chi^2 are named.

**W-B, convergence.**
- Delta_S = log A_G1M(S) - log A_G1M(HF230) for S in HF345 and HF460. Each set has its own model.
- sigma comes from the joint leave-one-out replicates: both sets are re-formed from the same 49 patches, with the
  models fixed.
- **CONVERGED** if |Delta_S| <= 2 sigma for both. Otherwise **DRIFTS**, with the sign named.
- Information beside it: G3M Delta_S, and each stricter set's own G11a word.

**Lane word:** "<W-A> AROUND HOST-FREE LENSES; ISOLATION <CONVERGED / DRIFTS>".

**Recommendation to the owner.** It is made only on a footing where:
- W-A reads PASSES and is not FRAGILE;
- W-B reads CONVERGED;
- every check passes.

It says that G11a be graded on host-free lenses (dmin >= 230) with the measurement's own errors, as the sample whose
isolation matches the isolated-lens model.
- It is not made on any other footing.
- It is never an adoption, and the frozen word stays.
- If only one footing qualifies, that is said. The footings are never pooled.

## 5. Checks (any failure means NO VERDICT, with the would-be words printed beside it)

| check | what it must show |
|---|---|
| KA-sets | the three set sizes (40,667, 26,826, 19,347); every HF460 lens in HF345, and every HF345 lens in HF230 |
| KA-recount | ISO1's counting code through this wrapper reproduces `sls1_nb.npz` on HF230, key by key (np.array_equal) |
| KA-HF | KSY1's additive form with KSY1's covariance reproduces `ksy1.json`'s HF additive chi^2 and G1M log A to 1e-9 relative, both footings |
| KA-ISO | the W10 build reproduces ISO1's CENTRAL chi^2 (199.1117588282 / 195.8266541520) to 1e-9 relative |
| Calibration twin | 400 data vectors planted as HF230's CENTRAL model plus Gaussian noise drawn from C_HF230 (seed 20261204), per footing. The grade passes in >= 70 % of them (the grade is not stacked against the form) |
| Bite twin | the same draws, with the planted model multiplied by 10^0.185 at the G1M radii (W10's gap). The grade FAILS in >= 90 % of them |
| Half-split null | HF230 split into two random halves (seed 20261204), each graded with HF230's model. Their G1M log A agree within 3 sigma (jackknife of the difference) |
| Second route on sigma | a patch bootstrap (500 resamples of the 50 patches, seed 20261204) gives a sigma whose median ratio to the jackknife sigma over HF230's G1M and G3M points lies in [0.80, 1.25] |

## 6. Information (sets no word)

- The chi^2 anatomy on HF230: contributions by mass bin and by radius group, own and KSY1 covariance.
- W10 graded the same way (own data form and own covariance), beside KSY1's T3.
- The per-point ratio sigma_jk / sigma_B21 for HF230 and W10.

## 7. Review and compute

- **Review.** An independent Opus subagent, at medium effort, reads the script against these criteria, KSY1 and ISO1.
  Its findings are departures D1... in `DEPARTURES.md`.
- **Compute.** One process at nice 17, BLAS threads 1.
- **Outputs:** `hfg1.py` -> `hfg1.out` / `hfg1.json`, log `run_hfg1.txt` (paths removed), then `RESULT.md`.
