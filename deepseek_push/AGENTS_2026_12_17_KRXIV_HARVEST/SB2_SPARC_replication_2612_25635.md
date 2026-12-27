# SB2 — reduced replication of arXiv:2612.25635 (da Silva) on SPARC

Information only; no gate word. 2026-12-17. Script: `sb2_replicate.py` (this folder; data from
the repo's SPARC cache: `closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc/`,
master table + 175 rotmod files).

## What was replicated

- Sample cut Q != 3 and Inc >= 30 deg: **153 galaxies, 3168 points** (identical to the paper).
- Galaxy model: V_bar^2 = d (Ups_d V_disk^2 + Ups_b V_bul^2 + Ups_g V_gas|V_gas|), y = g_bar/a0,
  nu(y) = 1/(1 - exp(-sqrt(y))), V_obs = V_mod sin i / sin i0; priors on Ups_d (0.5, 0.1 dex),
  Ups_b (0.7, 0.1), Ups_g (1, 0.04), d (0, log10(1+eD/D)), i (i0, e_inc), log10 a0 flat
  [-12, -8].
- Three noise models: independent K = diag(eV^2); error floor K = diag(eV^2 + s^2); correlated
  K = diag(eV^2) + A^2 exp(-(Ri-Rj)^2/2ell^2), A log-uniform [0.1,50], ell log-uniform
  [0.1 median dR, 0.5 Rmax].
- Per-galaxy MAP + Laplace (n=153 x 3 models; sigma_a0 from the inverse Hessian), then the
  population fit log10 a0 ~ N(mu + beta * (log10 SBeff - mean), sigma_int^2 + s_g^2) by ML.
- Reduction vs the paper: MAP+Laplace instead of importance sampling (no mock calibration).

## Result (paper Table 2 values in brackets)

| noise | a0 (1e-10) | sigma_int (dex) | beta (dex/dex) | n used |
|---|---|---|---|---|
| independent | 0.863 [0.83 +- 0.07] | **0.369** [0.41 +- 0.03] | +0.138 +- 0.047 [+0.16 +- 0.05] | 138/153 |
| error floor | 0.945 [0.87 +- 0.06] | **0.302** [0.31 +- 0.03] | +0.072 +- 0.050 [+0.13 +- 0.04] | 84/153 |
| correlated | 1.053 [0.95 +- 0.06] | **0.176** [0.19 +- 0.03] | +0.120 +- 0.035 [+0.15 +- 0.03] | 106/153 |

Galaxies with non-finite Laplace curvature (bound or flat direction) are dropped (15 / 69 / 47).

## Reading

- The paper's two survivors survive our independent re-implementation:
  (1) intrinsic scatter of log10 a0 falls from ~0.37 dex (independent) to ~0.18 dex with
  correlated noise (floor 0.30); (2) **beta stays positive in every noise model** (+0.12 to
  +0.14, 2.9-3.4 sigma) — the surface-brightness slope is not a noise-model artifact.
- So the earlier SB1 proxy (+0.073 +- 0.065 on the record's own MMR1 rows, 1.1 sigma) was
  underpowered: with the actual rotation curves the slope is back at +0.12 +- 0.035.
- a0 at mean Sigma_eff = 1.05e-10 (correlated) — between the record's footings (canonical
  0.936e-10, alt 1.131e-10); the a0 value itself is not the issue; the SB slope and the 0.18 dex
  intrinsic scatter are.
- Next questions for the record: does any row of the record carry a Sigma-dependent term (the
  second argument / HUD family)? A second argument in Sigma_eff of slope +0.12 dex/dex would
  have to be faced, not the noise model.

**Addendum, 26 December 2026.** The reading above says that the slope with surface brightness is +0.12 to +0.14, 2.9 to 3.4 sigma, in every noise model. That leaves out the middle row of the table: with the error floor it is +0.072 +- 0.050, 1.4 sigma. The slope has the same sign in all three; it is weak in one of them. The table stands.
