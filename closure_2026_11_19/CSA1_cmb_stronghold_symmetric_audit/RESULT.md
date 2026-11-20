# CSA1 RESULT: the CMB stronghold, one pipeline and one rulebook for LCDM and form B

Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed. Adopts nothing. Cold component = cold dark energy (the
falling-clock state of form B's field), no particle. Untracked folder; no git state touched; nothing downloaded.

- Criteria: FROZEN_CRITERIA.md, sha256 c4187a9379fd937f9741b4abb76ec7b3068646e083728e135ac20586d2c92490 (criteria.sha256),
  written before any graded number.
- Amendments: A1 (KA1 nuisance warm start), A2 (deterministic nuisance profile, polish round; stage 1 superseded),
  A3 (footing-tied form B refit), A4 (post hoc: A_L width, tau reading), A5 (post hoc: tau prior on both sides).
- Likelihood: F1A's own CamSpec NPIPE (P-ACT cut) + ACT DR6 CMB-only, imported unchanged; CAMB 1.6.6, lmax 7000,
  linear lensing in every graded number.

## Scorecard

Graded fits: L6P (LCDM, 6 free) and B6P (form B with H0 free, 6 free). B5 = form B with h tied to a0 by kappa = 1/2
(5 free + kappa fitted on galaxies). "T" = post-hoc tau prior 0.0532 +- 0.0066 (A5). Labels follow section 5 of the
criteria.

| row | what the raw data require | LCDM spends | form B spends | numbers | label |
|---|---|---|---|---|---|
| acoustic peak positions (theta*) | 100 theta* = 1.04101 +- 0.00025 | H0 (1) | H0 (1), or 0 if tied (B5) | L6P 3732.755 vs B6P 3732.756 (Delta +0.0007). Tied: B5c 3740.157 (Delta +7.40, Delta AIC +5.40); with tau prior B5cT 3741.161 vs L6T 3737.756 (Delta +3.40, Delta AIC +1.40) | SHARED (H0 free). Tied: LCDM STRONGER without low-ell tau, NOT SEPARATED with it |
| peak heights / cold share | omega_c = 0.1175 +- 0.0010 = 5.214 +- 0.058 x omega_b, cold, pressureless, not coupled to photons | omega_c (1) | X (1) | E1: same chi2 to 0.0 at the same point; M1 (share halved) +97,949 | SHARED |
| damping tail (ACT 600-6500) | as fitted | same | same | ACT part 155.762 vs 155.778 | SHARED |
| lensing amplitude | A_L = 1.0033, conditional sigma >= 0.031 | A_L = 1 asserted (0) | A_L = 1 from the cold component (0) | Delta chi2 0.003 for A_L free; shift <= 0.11 sigma; HMcode bracket +0.75 / +0.72 | SHARED (claim HOLDS on both) |
| curvature | not measured | | | L7K killed after 16 min (budget) | NOT RUN |
| low-ell (ell < 30, low-ell EE) | not in the likelihood | | | tau floats to 0.0966 / 0.0963; against Planck low-L EE (post hoc) chi2 43.2 / 42.6 (6.6 sigma) on both | NO POWER (shared defect) |
| BAO consistency (prediction, no refit) | DESI DR2 13 numbers | 0 | 0 (H0 free) | L6P = B6P: 10.65 / 13 (0.47 sigma), 10.64 with CMB error; L6T 14.74 (0.99 sigma). Tied B5c / B5a / B5cT / B5aT: 34.53 / 34.55 / 34.45 / 34.50 (3.29 sigma, FAILS) | SHARED (H0 free); tied form B: LCDM STRONGER (CMB+BAO Delta AIC +21.1 with tau prior, +29.3 without) |
| H0 consistency | SH0ES 73.04 +- 1.04 (literature) | 0 | 0 | L6P = B6P 68.87 +- 0.43: 3.70 sigma; L6T 68.28 +- 0.42: 4.24 sigma; tied B5 67.40-67.41: 5.42 sigma | SHARED: both FAIL (> 3 sigma); the tied form is further off |
| dark-energy history (late time, carried CMB) | BAO + DES5 | Lambda (0) | a field (CPL 2, thaw 1, freeze 1) | full DES5: thawing Delta AIC -5.65 (Delta BIC -0.13), CPL -4.79 (+6.24); Lambda fails distance-pass. des_only: every history within Delta AIC 3.43 of Lambda | NOT SEPARATED (the preference rides on the 197 legacy SNe, as LGS1 found) |
| a0(z) from the history (form B only) | MUSE slope 0.4262 +- 0.0806 per unit z | none | none extra | every history 0.003-0.056: pull 4.6-6.2; CPL forced toward MUSE costs 2.7-5.1 distance chi2 and still sits at pull 4.6-5.0 | form B's own cross-check FAILS (design constraint) |

## Key numbers

| fit | k | PA chi2 | omega_b | omega_c | X | h | lnA | n_s | tau | other |
|---|---|---|---|---|---|---|---|---|---|---|
| L6P (LCDM) | 6 | 3732.7550 | 0.022540 | 0.117536 | 5.2145 | 0.68872 | 3.1210 | 0.97467 | 0.09656 | 225 evals, 137 s |
| B6P (form B) | 6 | 3732.7558 | 0.022541 | 0.117521 | 5.2137 | 0.68878 | 3.1204 | 0.97469 | 0.09628 | 239 evals, 148 s |
| N1 (form B, alt start) | 6 | 3732.7551 | 0.022541 | 0.117531 | 5.2141 | 0.68874 | 3.1210 | 0.97466 | 0.09657 | null PASS (-0.0007) |
| L7A (A_L free) | 7 | 3732.7521 | 0.022541 | 0.117520 | 5.2136 | 0.68878 | 3.1185 | 0.97465 | 0.09530 | A_L 1.00333 |
| L6T (LCDM + tau prior) | 6 | 3737.2297 (+0.526 prior) | 0.022463 | 0.118902 | 5.2934 | 0.68281 | 3.0487 | 0.97104 | 0.05799 | post hoc |
| B5c (tied, canonical) | 5 | 3740.1571 | 0.022357 | 0.120942 | 5.4096 | 0.67408 | 3.0752 | 0.96707 | 0.06971 | = F1A's point |
| B5a (tied, alt) | 5 | 3740.2221 | 0.022347 | 0.120926 | 5.4112 | 0.67400 | 3.0750 | 0.96709 | 0.06964 | F1A 3740.301 |
| B5cT / B5aT (tied + tau prior) | 5 | 3741.0136 / 3741.0679 (+0.147 / +0.146) | 0.022353 / 0.022345 | | 5.4106 / 5.4120 | 0.67407 / 0.67400 | 3.0481 / 3.0480 | 0.96684 / 0.96689 | 0.05573 / 0.05573 | post hoc |

- Hessian at L6P (positive definite): sigma(omega_b, omega_c, h, lnA, n_s, tau) = 0.000107, 0.00101, 0.00432, 0.0103,
  0.00373, 0.00538; sigma(H0) 0.432, sigma(100 theta*) 0.00025, sigma(r_d) 0.257 Mpc. r_drag 147.563 Mpc, z* 1089.51.
- The record's 5.410 / 5.412 is reproduced at the record's tied background (KA1 3740.1571; B5c / B5a). With H0 free
  the same likelihood gives X = 5.214 +- 0.058 (tau 0.097) or 5.293 (tau prior). The cold share the peaks require is
  about 5.2-5.4 x baryons depending on H0 and tau, not one number.
- Baryons-only (F1A, not rerun): +172,916 / +166,674.

## Late-time histories (carried: omega_b, omega_c, 100 theta* as a 3D Gaussian from L6P; r_d, r_s*, z* linear in omega_b, omega_c from CAMB; KA2 own theta* to 3e-7)

| combination | history | w0 | wa | chi2 | Delta chi2 | Delta AIC | Delta BIC | H0 | MUSE slope | MUSE pull | passes distance | passes MUSE |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| BAO+CMB (N 16) | Lambda | -1 | 0 | 10.64 | 0 | 0 | 0 | 68.90 | 0 | 5.29 | yes | no |
| | CPL | -0.729 | -0.664 | 8.14 | -2.51 | +1.49 | +3.04 | 65.94 | -0.023 | 5.57 | yes | no |
| | thawing | -0.914 | -0.135 | 9.57 | -1.07 | +0.93 | +1.70 | 67.53 | +0.020 | 5.04 | yes | no |
| | freezing | -0.987 | +0.013 | 10.37 | -0.27 | +1.73 | +2.50 | 68.50 | +0.015 | 5.10 | yes | no |
| +DES5 full (N 1836) | Lambda | -1 | 0 | 1647.39 | 0 | 0 | 0 | 68.77 | 0 | 5.29 | no (Delta AIC 5.65 to best) | no |
| | CPL | -0.865 | -0.340 | 1638.60 | -8.79 | -4.79 | +6.24 | 67.46 | -0.015 | 5.47 | yes | no |
| | thawing | -0.906 | -0.148 | 1639.74 | -7.65 | -5.65 | -0.13 | 67.41 | +0.022 | 5.01 | yes | no |
| | freezing | -0.965 | +0.035 | 1642.92 | -4.47 | -2.47 | +3.05 | 67.78 | +0.041 | 4.78 | yes | no |
| +DES5 des_only (N 1639) | Lambda | -1 | 0 | 1427.60 | 0 | 0 | 0 | 68.87 | 0 | 5.29 | yes | no |
| | CPL | -0.952 | -0.098 | 1427.03 | -0.57 | +3.43 | +14.24 | 68.24 | +0.003 | 5.25 | yes | no |
| | thawing | -0.963 | -0.059 | 1427.06 | -0.54 | +1.46 | +6.86 | 68.30 | +0.009 | 5.18 | yes | no |
| | freezing | -0.988 | +0.012 | 1427.23 | -0.37 | +1.63 | +7.03 | 68.51 | +0.014 | 5.11 | yes | no |
| CPL + MUSE term | full / des_only / BAO | -0.916 / -1.014 / -0.883 | -0.058 / +0.185 / -0.117 | | distance cost +3.30 / +2.74 / +3.70 | | | | 0.047 / 0.056 / 0.052 | 4.70 / 4.59 / 4.64 | | no |

- No history passes both. Carried on L6T instead (post hoc): the same pattern (full DES5: CPL Delta AIC -5.40,
  thawing -3.72; des_only all within 2.87; MUSE pulls 4.9-6.2).
- Implied a0 today with kappa = 1/2 (L6P): 9.71e-11 (canonical definition) and 1.156e-10 (alt), 3.7 % and 2.2 % above
  the footings; equivalently the kappa that matches the footings at L6P's H0 is 0.482 (canonical) / 0.489 (alt),
  0.489 / 0.494 at L6T.

## Mutation arms
- M1 (cold share halved): +97,949. PASS. E1 (equivalence): difference 0.0. PASS.
- N1 (form B from the alt start): 3732.7551 vs B6P 3732.7558. PASS (tolerance 0.5). N2 (two starts per history): all PASS.
- M2 (LRG2 D_M +5 sigma): +17.3 at L6P. PASS (at the stage-1 point it was -5.3; L6T +8.3). M2b (post hoc, -5 sigma): +42.4.
- M3 (CPL mock w0 -0.7, wa -1.0): recovered exactly, but Lambda worse by only 7.54 < 10: FAIL as frozen (my power
  threshold was too high for BAO + carried CMB). M3b (post hoc, starts away from the truth): recovered. PASS.
- KA1: PASS after A1 (diff 7e-9 with the warm nuisance start; 1.98 with f1a's default start, a nuisance local minimum).

## What is shared
In the linear era, form B's falling clock in the constant-dark-energy limit and LCDM's cold matter are the same
equations: the same CAMB call with omega_c = X omega_b gives the same chi2 to machine precision (E1), and independent
fits land within 0.001 (L6P, B6P, N1). What the peaks require of the cold component: about 5.2-5.4 x baryons, cold,
pressureless, not coupled to photons, clustering like dust (M1; F1A's G4: a c_s^2 = 1 clock reaches about 1e-11 of the
dust contrast). Nothing in the primary spectrum distinguishes a particle from the falling clock. The same parameter
count, the same success, the same fitted cold share: neither side's cold share is a prediction.

## Where each side is weaker
- LCDM: its out-of-sample H0 misses SH0ES by 3.70 sigma (4.24 with the tau prior). That is shared by form B with H0
  free. Its constant Lambda is beaten by a one-parameter thawing field by Delta AIC 5.65 on BAO + full DES5, but not
  without the legacy SNe (Delta AIC +1.46 the other way). The CMB-only Lambda fit has no distinctive failure on this
  likelihood: A_L = 1 holds, and the BAO prediction is consistent (0.47 / 0.99 sigma).
- Form B, where it says more than LCDM:
  - tied H0: kappa = 1/2 with a0 fixes H0 at 67.40-67.41. That costs 7.40 PA chi2 (3.40 with the tau prior), the BAO
    prediction fails at 3.29 sigma (34.5 / 13), and H0 sits 5.42 sigma from SH0ES.
  - a0(z): no distance-allowed rho_DE(z) gives MUSE's rise; the best attempt stays at pull 4.6.

## Design constraints for form B (with numbers)
1. If H0 is to be tied to a0 by kappa, the CMB + BAO want kappa about 0.482-0.494, not 0.500. Otherwise the tie costs
   about Delta chi2 +23 to +31 against free H0 on CMB + BAO.
2. a0(z) cannot track sqrt(rho_DE(z)) and match MUSE's rise: distance-allowed histories give slopes -0.07 to +0.06
   against the measured 0.43 +- 0.08. Either the MUSE rise is systematics (MDZ1: NO VERDICT, brackets), or a0(z) needs
   a source other than rho_DE(z).
3. The record's known debt stays stated, not reopened: the cold fit sets the law's response to 1 before recombination
   although its own gradients at z about 1100 sit at y 6-20 (CMB3, CMB2 D4).

## Assumptions leaned on
- The data teams' assumptions:
  - DESI BAO distances come from a fiducial-template extraction.
  - The DES5 Dovekie STAT+SYS matrix is used as CFG684 reads it.
  - The CamSpec / ACT nuisance models are F1A's (power-law residual foregrounds).
- Linear lensing in every verdict. HMcode is LCDM-calibrated and is only a bracket (+0.75).
- Massless neutrinos (N_eff 3.046) on both sides.
- tau floats without low-ell data (6.6 sigma from low-L EE).
  - The BAO and H0 scores move with it: stage 1 at tau 0.070 and h 0.674 gave 3.29 sigma on BAO.
  - L6T is the post-hoc control.
- The late-time stage carries a Gaussian CMB compression from the LCDM fit.
  - That compression is the same for form B, but it assumes the history does not change the early universe (w0 + wa < 0 enforced).
- The thawing calibration wa = -1.58(1 + w0) is quoted from memory (de Putter and Linder 2008). The freezing family is my own choice.
- SH0ES 73.04 +- 1.04: from the literature (Riess et al. 2022, ApJL 934, L7), not re-derived.

## Not run, and why
- L7K (Omega_k free): killed after 16 min. Curved CAMB at lmax 7000 was too slow for the budget. NOT RUN.
- Pantheon+ as a second SN set: not run (budget). Low-ell likelihood: not on the record's path, nothing downloaded.
- Stage 1 (parts/stage1/, stage1_*.out) is superseded by A2 and is kept as found.
