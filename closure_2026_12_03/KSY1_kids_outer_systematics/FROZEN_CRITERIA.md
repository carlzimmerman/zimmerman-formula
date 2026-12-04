# KSY1 FROZEN CRITERIA: does a measurement systematic carry the KiDS 0.5-1.1 Mpc gap?

Committed alone, before any script or number of this lane. The owner typed "Yes, test it" in this session on 2026-12-03,
in answer to "Test the 0.5-1.1 Mpc KiDS systematics next?", after TAE1 (origin 9d310f9d8c) found that the 0.5-1.1 Mpc
shortfall is not an edge effect.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED, nothing else. Cold dark energy is a
gravitating field component, never a particle. No new download: every input is on disk. Adopts nothing.

**Not blind.** I know:
- G11a's grades (ISO1, CRL1, TAE1): G1M +0.185 / +0.181 dex, 7.5 sigma;
- B21's statement, as the record transcribes it, that its photometric isolation is trusted to about 0.3 Mpc;
- the earlier record lanes that saw the 0.4-1.1 Mpc stack fall as isolation tightens, graded against other models: F2,
  SI3, and B21's GAMA spectroscopic sample;
- CFG519's leaked-satellite fraction 0.223 for the W10 stack;
- an Opus survey's quick read of B21's published cross-shear at 0.5-1.1 Mpc (chi^2 8.4 / 12).

No R-binned re-measurement of B21's sample exists in the record, and none of the tests below has been run on form B's
harness.

## 1. Staging: one pass of the record's estimator in B21's radial bins

`ksy1_stage.py` runs CFG116's per-lens loop (`campaign_fresh_gravity/CFG116_stage_perlens.py`) verbatim over the 181,477
lenses of `lr_lenses.npz`. Kept unchanged from CFG116:
- the sources of the on-disk `KiDS_DR4.1_SOM_gold_WL_cat.fits`;
- the background cut Z_B > z_l + 0.2;
- the weights w Sigma_crit^-2, with Sigma_crit from point Z_B (flat Omega_m 0.3, h 0.7);
- e_t and e_x as CFG116 defines them;
- physical R out to 3 Mpc.

What changes and what is added:
- **Radial bins:** 15 logarithmic bins in physical R, edges logspace(log10 0.03, log10 3.0, 16) Mpc (B21's range), in
  place of the g_bar bins.
- **Kept per lens and bin:** WGt, WGx, WW, NN.
- **Randoms:** one per lens. The position is a source position drawn uniformly (numpy seed 20261203), so it lies inside
  the source footprint and masks. The z and chi are copied from the lens with the same index, so each random carries
  that lens's redshift and mass-bin label. The same loop gives RWGt, RWGx, RWW, RNN.
- **Patches:** agentK's `assign_patches` rule (50 patches) on the lens positions. Randoms use the same quantile edges.
- **Units:** ESD = (sum WG / sum WW) x 478.8 Msun pc^-2 per kg m^-2.
- **Output:** `real_research/data/lensing_rar/ksy1_perlens_R.npz` (git-ignored, like every staged product).
- **Conduct:** checkpointed every 20,000 objects and resumable. nice 17, single thread.

Staging checks (each must pass, or every word is NO VERDICT):
- **K1:** for the first 2,000 lenses the loop also accumulates CFG110's g_bar-binned sums. They must equal
  `cfg110_perlens.npz` rows (WG, WW, NN) to 1e-10 relative.
- **K2 plant:** for the first 2,000 lenses, e_t + Delta Sigma_p(R) Sigma_crit^-1 is also summed, with
  Delta Sigma_p = 1 Msun pc^-2 (R / 1 Mpc)^-1. The recovered (WGp - WGt) / WW per bin must equal the weight-averaged
  planted profile over the same pairs to 1e-8 relative. It must also equal Delta Sigma_p at the bin's weighted mean R to
  2 %.
- **K3:** lens patches must equal `cfg96_stack.npz['patch']` exactly.

## 2. Lens sets and the measured profiles

**Mass bins:** B21's edges [8.5, 10.3, 10.6, 10.8, 11.0] on `lr_lenses` logM, as KRR1 builds them.

**Sets:**
- **W10:** all 181,477 lenses, B21's rule as the record implements it.
- **f20, f30:** CFG96's flags (93,020 / 57,265).
- **HF:** host-free, LTP1's `hostfree.npz` dmin >= 230 Mpc (40,667), as SLS1 uses it.

**Profiles:** ESD_rec,S(b, R) is the set S's stack per mass bin. The random-subtracted variant subtracts the randoms that
carry the same lens indices.

**Errors:** leave-one-patch-out jackknife over 50 patches, with the Hartlap factor wherever a covariance is inverted.

**Radius groups:** KRR1's G1M (0.50-1.10 Mpc) and G3M (1.30-2.70 Mpc), plus an inner group I (0.08-0.45 Mpc).

## 3. Tests

### T4 (PRIMARY): the isolation ladder on form B's harness

For each footing and each rung S in {f20, f30, HF}:
- **Data:** D_S = B21 x r_S, with r_S(b, R) = ESD_rec,S / ESD_rec,W10. Both use the same estimator, so its calibration and
  its R convention cancel.
- **Covariance:** C_S = C_B21 (x) s s^T, where s_i = sigma_jk(ESD_rec,S,i) / sigma_jk(ESD_rec,W10,i). This keeps B21's
  correlations and scales the noise by the subset's.
- **Model:** ISO1's `build()` with S's mask and S's neighbour recount (`iso1_nb_f20.npz`, `iso1_nb_f30.npz`,
  `sls1_nb.npz`). CENTRAL corner, variant c (R6cX), no correlated term (ISO1's reading).
- **Grade:** KRR1's grade and pass rule, re-implemented to take a covariance. It must reproduce `grade()` exactly on
  B21's data and covariance.
- **Difference from W10:** Delta_S = log A_G1M(S) - log A_G1M(W10). Its sigma_Delta comes from the 50 delete-one-patch
  replicates of r_S, with the model held fixed.
- **Information:**
  - the same with random-subtracted r_S;
  - Delta for G3M.

**T4 words (per footing, on the strictest rung HF):**

| word | when |
|---|---|
| THE 0.5-1.1 Mpc GAP IS ISOLATION LEAKAGE | G1M PASSES on HF (abs(A - 1) <= 2 sigma) and Delta_HF < -2 sigma_Delta |
| LEAKAGE CARRIES PART OF THE GAP | G1M FAILS on HF and Delta_HF < -2 sigma_Delta |
| THE GAP SURVIVES STRICTER ISOLATION | Delta_HF >= -2 sigma_Delta |

G11a's full grade on HF (every group, chi^2 and p, KRR1's rule) is reported with the word. f20 and f30 are reported as
the ladder.

### T2: randoms

- **Measured:** the random-point ESD_t per bin at G1M and G3M (W10's randoms), with jackknife sigma.
- **Size:** f_rand = (G1M amplitude of the random ESD) / (G1M gap in ESD), where the gap is B21's data minus ISO1's
  CENTRAL model averaged over G1M. Computed per footing.
- **Word:**

| word | when |
|---|---|
| RANDOM SIGNAL MATTERS | the random G1M amplitude differs from zero at >= 3 sigma and abs(f_rand) >= 0.2 |
| RANDOM SIGNAL NEGLIGIBLE | otherwise |

- **Information:** if MATTERS, G11a is regraded with B21's data minus the re-measured random ESD. Whether B21 subtracted
  randoms is not established in the record, so this regrade is information only.

### T3: covariance

- **Measured:** per point at G1M and G3M, sigma_jk(ESD_rec,W10) / sigma_B21, using B21's bias-corrected errors. The
  median per group is reported.
- **Regrade:** G11a (ISO1 CENTRAL, per footing) with C_B21 (x) s s^T, where s_i = that ratio per point.
- **Word:**

| word | when |
|---|---|
| G11a PASSES WITH JACKKNIFE ERRORS | that regrade PASSES |
| G11a FAILS WITH JACKKNIFE ERRORS | otherwise |

### T1: cross-shear null (footing-free)

- **Re-measured:** ESD_x of W10 at G1M and G3M (four bins pooled per group), with chi^2 against zero (jackknife
  covariance, Hartlap) and its amplitude on the tangential template (ESD_rec,W10), with sigma.
- **B21's published ESD_x:** the same, against B21's covariance.
- **Word per group:**

| word | when |
|---|---|
| CROSS NULL PASSES | p >= 0.01 and the template amplitude is within 2 sigma of 0 |
| CROSS NULL FAILS | otherwise |

### T0 (information): reproduction

- **Ratio:** ESD_rec,W10 / B21 per point.
- **Shape statistic:** Q = mean ratio over G1M / mean ratio over I, per bin and pooled, with jackknife sigma (record side
  only).
- **What would make it a systematics signal:** a Q far from 1 would mean the re-measurement and B21 disagree in shape at
  0.5-1.1 Mpc. Its sources are B21's convention: B21's R may be comoving, and it may subtract randoms.

## 4. Lane word (per footing)

| word | when |
|---|---|
| A MEASUREMENT SYSTEMATIC CLOSES THE 0.5-1.1 Mpc GAP | T4 reads ISOLATION LEAKAGE, or T3 PASSES, or (T2 MATTERS and its regrade PASSES G1M) |
| A MEASUREMENT SYSTEMATIC CARRIES PART OF IT | T4 reads LEAKAGE CARRIES PART, or T2 MATTERS |
| NO MEASUREMENT SYSTEMATIC OF THE NEEDED SIZE | none of the above |

Every T-word is printed alongside the lane word. A failed cross null (T1) is a caution printed beside it, not a word
changer.

## 5. Twins and checks (each must pass, or every word is NO VERDICT)

1. **KA-grade:** the re-implemented grade reproduces KRR1's `grade()` exactly (1e-12) on B21's data and covariance.
2. **KA-W10:** the W10 rung (r = 1, s = 1, model = ISO1 main) reproduces ISO1's CENTRAL chi^2 exactly
   (199.1117588282 / 195.8266541520).
3. **KA-models:** ISO1's `build()` on f20 / f30 reproduces the G1M log A recorded in `iso1_g11a_info_f20.json` /
   `iso1_g11a_info_f30.json` on B21's data (1e-9).
4. **Null twin:** a random subset of W10 the size of HF (40,667, seed 20261203) is passed through T4 with W10's model. Its
   Delta must lie within 3 sigma_Delta of 0. Otherwise the ratio machinery or its errors are wrong.
5. **K1-K3** from the staging.

## 6. Conduct

- **Compute:** nice 17, at most two processes, BLAS threads 1. The staging is checkpointed and resumable.
- **Logs:** redacted of local paths before commit.
- **Read-only inputs:** ISO1, KRR1, CFG96, CFG110, CFG116, SLS1, LTP1 and B21's files.
- **Missing input:** if a needed input is gone, the lane stops and says so. No download.
- **Second look:** an independent Opus subagent reviews the scripts against these criteria before the result is written.
  Every departure goes in DEPARTURES.md.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
