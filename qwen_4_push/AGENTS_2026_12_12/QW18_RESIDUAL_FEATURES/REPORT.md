# QW18_RESIDUAL_FEATURES — REPORT

**Word: NO-FEATURE / NO-FEATURE** (canonical / alt). No single environment feature chosen blind on half A
explains form B's per-group velocity-dispersion residual on half B. The criteria (4b5c649905) were committed
alone, before any script. Controls: K1 null PASS on both footings; K2 power PASS; T1 twin caught;
`qw18_check.py` CHECK OK.

## Sample

DESI DR1 BGS groups, catalogue sha256 verified. 15,910 groups have >= 5 velocity members. After clipping and
the z and sigma cuts, 13,226 groups remain, all in the deep regime on both footings (D8). The HEALPix split
gives half A 6,953 and half B 6,273.

## The grade (identical on both footings, D8)

| step | result |
|---|---|
| Lasso on A (1-SE alpha 2.965e-3) | 10 non-zero coefficients, all small (largest: F4 +0.034, F3 +0.033, F9 -0.032 dex per SD) |
| permutation importance on A | F9 log R_rms 0.149, F3 log N_all 0.135, F4 quiescent 0.109, F7 gap 0.050, ... |
| **candidate (A only)** | **F9 log R_rms, sign -1** |
| B, candidate alone | slope +0.0032 dex per SD (wrong sign), SE 0.0022, signed z -1.48, dR2 0.0004; with F13 z +2.57 |
| word | **NO-FEATURE** |
| K1 null (200 permutations of B) | 0 FEATURE-FOUND, 0 WEAK-HINT -> PASS |
| K2 injection (0.10 dex x F4) | F4 selected on both footings, z_B +44.8, dR2 0.291 -> FEATURE-FOUND -> PASS |
| T1 (M_HALO in the feature list) | checker exits 1 -> caught |

## K3 (printed, not graded)

Mean residual on B is +0.238 dex (canonical) and +0.217 dex (alt). That is, the observed dispersions sit
above the stars-only deep-regime prediction by a mass factor of about 8.9 / 7.4. The residual rises with
log M_b (slope +0.19). This lane adds no gas, so the factor is an upper bound on any deficit that gas would
not close. It is not a gate number.

## Diagnostic (D6, PRINTED NOT GRADED): the combined model does carry a signal

| | on A | on B |
|---|---|---|
| F9 marginal slope | +0.0011 (z +0.6) | +0.0032 (z +1.5) |
| A-trained Lasso, all features, R^2 | 0.107 | **0.109** |
| A-trained gradient boosting, R^2 | 0.236 | **0.131** |

The candidate step mixes two kinds of number. F9 entered through its *conditional* coefficient, which holds
with N and the other features fixed. On its own, its *marginal* slope is zero on both halves, so the
single-feature grade could not fire. Meanwhile the A-trained multi-feature models transfer to the untouched
half B with R^2 of about 0.11-0.13, against a residual SD of 0.169 dex.

**There is real, out-of-half structure in the residual. It is spread across several features (richness,
size, quiescent fraction, magnitude gap). No single feature carries it.**

This does not change the word. It also does not yet mean physics. Richness (F2, F3) and the gapper
estimator's dependence on N can produce such structure through measurement alone, and the systematics
feature F13 is among the non-zero coefficients.

## What would decide it (a new lane, its own frozen criteria)

Grade the *combined* model on B, with two additions:
- the N-dependent bias of the clipped gapper estimator measured on mock groups (resample each group's
  members from a Gaussian of its own sigma);
- richness and F13 held as nuisance covariates.

The structure counts as a lead for the environment-carried second argument only if it survives both.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
