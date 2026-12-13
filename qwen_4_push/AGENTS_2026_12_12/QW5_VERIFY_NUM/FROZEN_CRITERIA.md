# QW5_VERIFY_NUM — FROZEN CRITERIA (the verification protocol)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM`, wave 2026-12-12. Committed ALONE,
before any script, `.out` capture, results file or rerun exists in this folder.

This lane is the referee. It writes **no physics**, edits **no lane file**, adopts nothing
and changes no gate word. Its only job: take the nine numeric lane folders of
`qwen_4_push/AGENTS_2026_12_11/`, copy each to a scratch directory OUTSIDE the repository,
re-run the lane's own committed scripts there, and diff every headline number printed in
the lane's `REPORT.md` / `<LANE>_results.json` against the fresh run. Plus a provenance
audit from `git log`: was the lane's `FROZEN_CRITERIA.md` committed alone first, and which
commits actually contain the lane's content.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Every lane's numbers are checked
per footing, never averaged.

## 0. Scope, inputs, and what is not done

IN: the nine numeric lanes named by WAVE5.md section "QW5_VERIFY_NUM": QW4_GRID_RATIONALS,
QW4_FORMATION, QW4_G0B_FLUX, QW4_CARRIER_BUILD, QW4_A4_HUD_JOIN, QW4_LENSING_HALF,
QW4_BOLTZ, QW4_A1_CENTRES, QW4_HCK1_JUNCTION.

OUT: every Lean build (owned by QW5_VERIFY_LEAN_A/B); any re-derivation or repair of a
lane's physics; any edit inside a lane folder; any gate word.

Inputs are the lane folders at the HEAD commit this lane starts from, plus the
`qwen_4_push/AGENTS_2026_12_11/BRIEF.md` and `qwen_4_push/AGENTS_2026_12_12/WAVE5.md`
rules. Record files read by the replayed scripts are resolved through the scratch root
(section 3) to the same bytes the lane ran against; their hashes are not re-audited
beyond what each lane's own script asserts.

## 1. The frozen comparison rule

R1. **Printed floats.** A reported float matches iff the fresh run reproduces it at the
precision printed in the lane's `REPORT.md` (or, where the REPORT quotes fewer digits, at
the precision printed in the lane's own captured `.out` / results JSON). Concretely:
round the rerun value to the number of significant digits (or decimal places, whichever
the reported form fixes) of the reported string and compare the strings. `0.9123` matches
`0.9123xx`; `0.990914848` needs nine decimals; `1.98e-6` matches `1.977922e-06`.

R2. **Exact quantities.** Integers, counts, booleans, hashes, and identically-zero
residuals (`0`, `0.000e+00`, `0.00e+00`) must match exactly as strings after whitespace
normalisation.

R3. **Derived numbers.** Ratios and shortfalls that the REPORT computes from primaries
(e.g. `11.669x`, `ratio 76.7`, `4.19e-02`) are recomputed from the rerun primaries at the
reported precision and must round to the reported string. When a derived number is
printed to more digits than its primaries are, the comparison uses the primaries'
precision and the row is marked MATCH (precision-limited) with both values shown.

R4. **Results JSON.** `<LANE>_results.json` must be deep-equal to the rerun JSON after
normalisation: drop keys whose names are timestamps / `*_time` / `*_s` duration /
`python` / `host` / `*_sha256` of the scripts themselves / `wall` / `rss` / `peak` /
`date` / `commit` bookkeeping, and normalise path strings (strip any absolute prefix, keep
the repo-relative tail). Key sets must be identical. Any value difference beyond the
precision printed in that file is a DIFF. If a lane writes several JSONs and only merges
them, every merged component is compared the same way.

R5. **Exit codes.** A lane's expected exit codes are frozen in its own criteria/REPORT
(e.g. GRID twins exit 2 = PREMISE FAILS as planted; G0B MUTATE runs exit 1). A deviation
is a DIFF even if all numbers agree.

R6. **A DIFF is a finding, never a repair.** Every DIFF is reported in
`VERIFY_REPORT.md` with the exact reported value, the exact rerun value, the capture file
and the precision used. The lane is not edited, not "fixed", not re-run to pass.

R7. **No rerun-to-pass.** Each lane is run once. A second run is allowed only to
establish reproducibility (same script twice) when the lane itself claims byte-identical
reruns, and that second run is reported as such.

## 2. The frozen headline numbers (reported values, as printed)

Each row is compared against the fresh run of the lane's own scripts. `capture` names the
rerun file that must carry the number; a row whose rerun capture lacks the string is a
DIFF (missing), not a skip. "JSON" rows are additionally covered by R4.

### 2.1 QW4_GRID_RATIONALS — capture `certify_six_cases.out`, `QW4_GRID_RATIONALS_results.json`

| id | quantity | reported | capture |
|---|---|---|---|
| GRID-01 | c/canonical R (Mpc) | 1.026156 | certify_six_cases.out |
| GRID-02 | c/canonical b = 198R | 203.1789 | certify_six_cases.out |
| GRID-03 | c/canonical x = xta | 112.12474 | certify_six_cases.out |
| GRID-04 | c/canonical A = T(0.8R) | 114.45195 | certify_six_cases.out |
| GRID-05 | c/canonical B = T(0.96R) | 118.95497 | certify_six_cases.out |
| GRID-06 | c/canonical T(R) | 119.97225 | certify_six_cases.out |
| GRID-07 | c/canonical q = B-1 | 117.95497 | certify_six_cases.out |
| GRID-08 | c/canonical gap T-B | 1.017278 | certify_six_cases.out |
| GRID-09 | c/canonical h | 1.089872 | certify_six_cases.out |
| GRID-10 | c/canonical L | 0.222590 | certify_six_cases.out |
| GRID-11 | c/canonical f_worst | 0.990914848 | certify_six_cases.out |
| GRID-12 | m/canonical f_worst | 0.990998438 | certify_six_cases.out |
| GRID-13 | p/canonical f_worst | 0.990826805 | certify_six_cases.out |
| GRID-14 | c/alt R (Mpc) | 1.026252 | certify_six_cases.out |
| GRID-15 | c/alt b | 203.1979 | certify_six_cases.out |
| GRID-16 | m/alt f_worst | 0.991111325 | certify_six_cases.out |
| GRID-17 | alt x = xta | 123.27272 | certify_six_cases.out |
| GRID-18 | largest composite interval width | 1.282e-34 | certify_six_cases.out |
| GRID-19 | T1 catching b (canonical) | 197.08350992252434 | mutate_T1_low_muR.out |
| GRID-20 | T1 catching b (alt) | 197.1019804236191 | mutate_T1_low_muR.out |
| GRID-21 | T2 catching gap m/alt | 1.044043937027613 | mutate_T2_outer_jump.out |
| GRID-22 | C0 replay worst f | 0.990915 | control_C0_unheld_replay.out |

### 2.2 QW4_FORMATION — capture `qw4_formation.out`, `QW4_FORMATION_results.json`

| id | quantity | reported | capture |
|---|---|---|---|
| FORM-01 | R1 tau* (E1 canonical) | 134.4199 | qw4_formation.out |
| FORM-02 | R2 tau* (E1 alt) | 154.9558 | qw4_formation.out |
| FORM-03 | R3 tau* (E2 canonical) | 75.3630 | qw4_formation.out |
| FORM-04 | R4 tau* (E1 mu-var) | 133.1150 | qw4_formation.out |
| FORM-05 | R5 tau* (scale 54.633) | 53.2836 | qw4_formation.out |
| FORM-06 | R6 tau* (scale 218.534) | 323.5038 | qw4_formation.out |
| FORM-07 | R7 tau* (lam_max 50) | 194.7262 | qw4_formation.out |
| FORM-08 | R1 contact depth | 2.60e-12 | qw4_formation.out |
| FORM-09 | R1 contact X | 113.13 | qw4_formation.out |
| FORM-10 | C1 err(1604) | 2.262e-08 | qw4_formation.out |
| FORM-11 | C1 convergence ratios | 4.01/4.01 | qw4_formation.out |
| FORM-12 | C3 exact witness identities | 7/7 | qw4_formation.out |
| FORM-13 | C4 pairwise spread | 2.90e-16 | qw4_formation.out |
| FORM-14 | C4 residuals canonical/alt | 8.57e-14 / 8.19e-14 | qw4_formation.out |
| FORM-15 | C4 max abs p canonical/alt | 3.18e-4 / 2.63e-4 | qw4_formation.out |
| FORM-16 | C5 lambda_min canonical | 2.447744e-04 | qw4_formation.out |
| FORM-17 | C5 lambda_min alt | 2.447286e-04 | qw4_formation.out |
| FORM-18 | C5 seeded draws positive | 200/200 | qw4_formation.out |
| FORM-19 | C6 bulk residuals (120/240/480) | 1.30e-02/1.03e-02/9.39e-03 | qw4_formation.out |
| FORM-20 | C6 refinement factors | 1.27/1.09 | qw4_formation.out |
| FORM-21 | C6b divergence | 3.876e-04 | qw4_formation.out |
| FORM-22 | K-E1 drift | 3.318e-04 | qw4_formation.out |
| FORM-23 | K-E1 shell-leg relative | 2.823e-07 | qw4_formation.out |
| FORM-24 | K-E1 ladder drift (480,961) | 1.915e-04 | qw4_formation.out |
| FORM-25 | K-E2 drift | 3.107e-04 | qw4_formation.out |
| FORM-26 | K-E3 twin shift | 3.3x gate | qw4_formation.out |
| FORM-27 | run tally | 16/20 checks PASS | qw4_formation.out |
| FORM-28 | R1 E_total(0) | 28.123 | qw4_formation.out |

### 2.3 QW4_G0B_FLUX — capture the four `.out` + `QW4_G0B_FLUX_results.json`

| id | quantity | reported | capture |
|---|---|---|---|
| G0B-01 | K1 symbolic residual | 0 | g0bf_identity.out |
| G0B-02 | K3 finest max rel residual | 1.149e-13 | g0bf_identity.out |
| G0B-03 | K3 convergence order | 2.87 | g0bf_identity.out |
| G0B-04 | K4 corr ratio min | 0.9123 | g0bf_cosmo.out |
| G0B-05 | K4 corr ratio max | 1.0068 | g0bf_cosmo.out |
| G0B-06 | K4 slipped ratio min | 0.3526 | g0bf_cosmo.out |
| G0B-07 | K4 slipped ratio max | 0.4281 | g0bf_cosmo.out |
| G0B-08 | K4 canonical logM 9.00 DeltaQ (M_sun) | 8.6221e+08 | g0bf_cosmo.out |
| G0B-09 | K4 canonical logM 9.00 I_corr | 7.8661e+08 | g0bf_cosmo.out |
| G0B-10 | K4 canonical logM 9.00 I_old | 3.6909e+08 | g0bf_cosmo.out |
| G0B-11 | K4 canonical logM 10.45 DeltaQ | 2.4308e+10 | g0bf_cosmo.out |
| G0B-12 | K4 canonical logM 11.50 DeltaQ | 2.7658e+11 | g0bf_cosmo.out |
| G0B-13 | K4 alt logM 10.45 ratio_corr | 0.9719 | g0bf_cosmo.out |
| G0B-14 | benchmark D3 canonical | 0.08570 | make_numbers.out |
| G0B-15 | benchmark D3 alt | 0.07770 | make_numbers.out |
| G0B-16 | strict shortfall canonical | 11.669x | make_numbers.out |
| G0B-17 | strict shortfall alt | 12.870x | make_numbers.out |
| G0B-18 | charitable required canonical | 0.39676 | make_numbers.out |
| G0B-19 | charitable required alt | 0.45352 | make_numbers.out |
| G0B-20 | charitable shortfall canonical | 4.630x | make_numbers.out |
| G0B-21 | charitable shortfall alt | 5.837x | make_numbers.out |
| G0B-22 | best cell D3 canonical (logM 11.5) | 0.12076 | make_numbers.out |
| G0B-23 | best cell D3 alt | 0.10930 | make_numbers.out |
| G0B-24 | worst cell D3 canonical (logM 9.0) | 0.04434 | make_numbers.out |
| G0B-25 | worst cell D3 alt | 0.04025 | make_numbers.out |
| G0B-26 | V1 exact Gaussian finest | 3.418e-13 | g0bf_verify.out |
| G0B-27 | V1 order | 2.53 | g0bf_verify.out |
| G0B-28 | V1 slipped finest | 1.160e+00 | g0bf_verify.out |
| G0B-29 | V2 max ratio difference | 0.0014 | g0bf_verify.out |
| G0B-30 | K12 C0 max relative deviation | 2.220e-15 | g0bf_cosmo.out |
| G0B-31 | 18-seed ratio_corr median | 0.9824 | g0bf_cosmo.out |
| G0B-32 | band w=0.1 corrected median | 0.9106 | g0bf_cosmo.out |
| G0B-33 | band w=0.2 corrected median | 0.8270 | g0bf_cosmo.out |
| G0B-34 | Q_req/M_pass max | 0.2711 | g0bf_cosmo.out |
| G0B-35 | M1 caught (max slipped ratio) | 0.4281 | g0bf_cosmo_MUTATE.out |

### 2.4 QW4_CARRIER_BUILD — capture `QW4_CARRIER_BUILD.out`, `QW4_MACHINERY_CHECK.out`, results JSON

| id | quantity | reported | capture |
|---|---|---|---|
| CAR-01 | K1 worst abs deficit diff | 4.79e-04 | QW4_CARRIER_BUILD.out |
| CAR-02 | K2 worst node error | 0.00e+00 | QW4_CARRIER_BUILD.out |
| CAR-03 | K5 C(first node) worst | 2.220e-16 | QW4_CARRIER_BUILD.out |
| CAR-04 | K5 nodal reintegration error | 1.39e-17 | QW4_CARRIER_BUILD.out |
| CAR-05 | K6 min margin | -2.842e-14 | QW4_CARRIER_BUILD.out |
| CAR-06 | K7 normalised residual (rep. cell) | 7.1063e-02 | QW4_CARRIER_BUILD.out |
| CAR-07 | K7 lambda* (rep. cell) | 1.353e-06 | QW4_CARRIER_BUILD.out |
| CAR-08 | K7 structural kill width (u) | 414.8615 | QW4_CARRIER_BUILD.out |
| CAR-09 | K7 residual restricted u<=x | 1.3588e-01 | QW4_CARRIER_BUILD.out |
| CAR-10 | K7 grid guard drift | 3.22e-03 | QW4_CARRIER_BUILD.out |
| CAR-11 | K7 grid guard worst | 4.309e-03 | QW4_CARRIER_BUILD.out |
| CAR-12 | K7 min residual over 30 cells | 3.4131e-05 | QW4_CARRIER_BUILD.out |
| CAR-13 | K8 planted rho_min | -1.087e-05 | QW4_CARRIER_BUILD.out |
| CAR-14 | K8 planted cell index | 513 | QW4_CARRIER_BUILD.out |
| CAR-15 | K9a min deficit | 23.552283 | QW4_CARRIER_BUILD.out |
| CAR-16 | K9b final abs residual | 2.84e-14 | QW4_CARRIER_BUILD.out |
| CAR-17 | positive-control residual | 2.4859e-12 | QW4_CARRIER_BUILD.out |
| CAR-18 | positive-control lambda* | 1.0000000000489 | QW4_CARRIER_BUILD.out |
| CAR-19 | positive-control rho_0 | 0.031833921916 | QW4_CARRIER_BUILD.out |
| CAR-20 | positive-control convergence ratio | 3.9958 | QW4_CARRIER_BUILD.out |
| CAR-21 | checks passed | 8/9 | QW4_CARRIER_BUILD.out |
| CAR-22 | machinery exact cubic | 2.220e-16 | QW4_MACHINERY_CHECK.out |
| CAR-23 | machinery Simpson | 5.329e-14 | QW4_MACHINERY_CHECK.out |
| CAR-24 | R_rep max carrier C_rep | 1.655347 | QW4_CARRIER_BUILD.out |
| CAR-25 | R_rep rho_max | 9.322e-05 | QW4_CARRIER_BUILD.out |
| CAR-26 | R_rep zero cell densities | 3798 of 4007 | QW4_CARRIER_BUILD.out |
| CAR-27 | S1 literal C(first node) canonical | 59.486124 | QW4_CARRIER_BUILD.out |

### 2.5 QW4_A4_HUD_JOIN — capture `join_qw4_a4.out`, `join_qw4_a4_mutate.out`, both JSONs

| id | quantity | reported | capture |
|---|---|---|---|
| A4-01 | N pairs at 10 arcsec | 0 | join_qw4_a4.out |
| A4-02 | E kNN (primary) | 1.977922e-06 | join_qw4_a4.out |
| A4-03 | P(0) | 0.999998022 | join_qw4_a4.out |
| A4-04 | E bounding box | 1.944620e-06 | join_qw4_a4.out |
| A4-05 | closest sealed-to-HUD separation (arcsec) | 3096.024 | join_qw4_a4.out |
| A4-06 | HUD internal NN min (arcsec) | 1207.482 | join_qw4_a4.out |
| A4-07 | HUD internal NN 5th pct (arcsec) | 3114.411 | join_qw4_a4.out |
| A4-08 | HUD internal NN median (arcsec) | 12730.395 | join_qw4_a4.out |
| A4-09 | frozen set sha256 | f56e02b827c6dcd06bed96c8fd1afd6092270d14b758233a7cb1e29f080d049 | join_qw4_a4.out |
| A4-10 | empty pair-set sha256 | e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855 | join_qw4_a4.out |
| A4-11 | parent sizes L/H/F | 115/105/9 | join_qw4_a4.out |
| A4-12 | L minus (H union F) | {AGC 114905} | join_qw4_a4.out |
| A4-13 | power floor N_min | 46 | join_qw4_a4.out |
| A4-14 | 2-sigma resolution at N=8 (dex) | 0.239 | join_qw4_a4.out |
| A4-15 | 2-sigma resolution at N=46 | 0.100 | join_qw4_a4.out |
| A4-16 | K4' hits | 821 | join_qw4_a4.out |
| A4-17 | K4' measured rate | 8.2100e-04 | join_qw4_a4.out |
| A4-18 | K4' analytic rate | 8.6522e-04 | join_qw4_a4.out |
| A4-19 | K4' ratio +- sigma | 0.9489 +- 0.0331 | join_qw4_a4.out |
| A4-20 | K4' implied 10-arcsec expectation | 1.824e-06 | join_qw4_a4.out |
| A4-21 | duplicate HUD-HUD pairs within 10 arcsec | 0 of 105 | join_qw4_a4.out |
| A4-22 | duplicate parent pairs within 10 arcsec | 0 of 115 | join_qw4_a4.out |
| A4-23 | M1 planted pair separation (arcsec) | 2.9999999999999356 | join_qw4_a4_mutate.out |
| A4-24 | M2 separation at 60 arcsec | 29.999999999999968 | join_qw4_a4_mutate.out |
| A4-25 | M3 duplicate separation | 0.0 | join_qw4_a4_mutate.out |
| A4-26 | K1 self-join pairs | 8 | join_qw4_a4.out |
| A4-27 | K1 max self separation (arcsec) | 0.000000 | join_qw4_a4.out |

### 2.6 QW4_LENSING_HALF — capture `qw4_lensing_sym.out`, `qw4_lensing_num.out`, `qw4_lensing_MUTATE.out`, `qw4_lensing_merge.out`

| id | quantity | reported | capture |
|---|---|---|---|
| LENS-01 | K2a point-mass deflection worst | 1.04e-13 | qw4_lensing_num.out |
| LENS-02 | K2b Plummer kappa worst | 3.38e-10 | qw4_lensing_num.out |
| LENS-03 | K2c Plummer ESD worst | 1.16e-13 | qw4_lensing_num.out |
| LENS-04 | K2d shear identity worst | 3.14e-12 | qw4_lensing_num.out |
| LENS-05 | kappa_bg canonical | -2.3215000734e-02 | qw4_lensing_num.out |
| LENS-06 | kappa_bg alt | -3.3905328634e-02 | qw4_lensing_num.out |
| LENS-07 | kappa_exc canonical | 1.387779e-17 | qw4_lensing_num.out |
| LENS-08 | kappa_exc alt | 6.938894e-18 | qw4_lensing_num.out |
| LENS-09 | ESD contrast canonical | 1.465494e-14 | qw4_lensing_num.out |
| LENS-10 | ESD contrast alt | 1.465494e-14 | qw4_lensing_num.out |
| LENS-11 | kappa_bg ratio 2L/L | 2.0000000000 | qw4_lensing_num.out |
| LENS-12 | uniform Sigma column (kg/m^2) | 0.6140056 | qw4_lensing_num.out |
| LENS-13 | uniform Sigma column (Msun/kpc^2) | 2.94e8 | qw4_lensing_num.out |
| LENS-14 | lens Sigma(100 kpc) (kg/m^2) | 0.0428 | qw4_lensing_num.out |
| LENS-15 | lens Sigma(100 kpc) (Msun/kpc^2) | 2.05e7 | qw4_lensing_num.out |
| LENS-16 | M_spur at 100 kpc (Msun) | 2.7114e+08 | qw4_lensing_num.out |
| LENS-17 | M_spur at 1 Mpc (Msun) | 2.7114e+11 | qw4_lensing_num.out |
| LENS-18 | Sigma_spur (kg/m^2) | -1.1386e-18 | qw4_lensing_num.out |
| LENS-19 | M3c kappa shift canonical | -6.9645e-02 | qw4_lensing_MUTATE.out |
| LENS-20 | M3c kappa shift alt | -1.0172e-01 | qw4_lensing_MUTATE.out |
| LENS-21 | M4 lensing mass from 1 m | 7.4918e+09 | qw4_lensing_MUTATE.out |
| LENS-22 | M1b predicted/measured canonical | -4.643001e-02 | qw4_lensing_MUTATE.out |
| LENS-23 | M1b predicted/measured alt | -6.781066e-02 | qw4_lensing_MUTATE.out |
| LENS-24 | KA2 raw residual | 2.142897e-02 | qw4_lensing_num.out |
| LENS-25 | KA2 rec() residual | 2.083153e-04 | qw4_lensing_num.out |
| LENS-26 | KA1 residual | 0.0 | qw4_lensing_num.out |
| LENS-27 | KA3 residual canonical/alt | 0.0 / 1.11e-16 | qw4_lensing_num.out |
| LENS-28 | check tally | 29 checks, 27 PASS | qw4_lensing_merge.out |
| LENS-29 | twins caught | 12/12 | qw4_lensing_merge.out |
| LENS-30 | controls passed | 4/4 | qw4_lensing_merge.out |
| LENS-31 | Lambda_nd r_M^2 canonical | 7.732e-12 | qw4_lensing_num.out |
| LENS-32 | Lambda_nd r_M^2 alt | 9.344e-12 | qw4_lensing_num.out |
| LENS-33 | Lambda_nd r^2 at 100 kpc canonical | 5.19e-10 | qw4_lensing_num.out |
| LENS-34 | Lambda_nd r^2 at 100 kpc alt | 7.58e-10 | qw4_lensing_num.out |
| LENS-35 | 4GDeltaSigma canonical at 30 kpc | 8.680050e-11 | qw4_lensing_num.out |
| LENS-36 | 4GDeltaSigma canonical at 100 kpc | 1.234298e-11 | qw4_lensing_num.out |
| LENS-37 | 4GDeltaSigma canonical at 300 kpc | 3.907653e-12 | qw4_lensing_num.out |
| LENS-38 | DeltaSigma canonical at 30 kpc | 1.55649834e+08 | qw4_lensing_num.out |
| LENS-39 | DeltaSigma canonical at 100 kpc | 2.21333194e+07 | qw4_lensing_num.out |
| LENS-40 | DeltaSigma canonical at 300 kpc | 7.00716698e+06 | qw4_lensing_num.out |
| LENS-41 | 4GDeltaSigma alt at 30 kpc | 5.278582e-11 | qw4_lensing_num.out |
| LENS-42 | 4GDeltaSigma alt at 100 kpc | 1.347472e-11 | qw4_lensing_num.out |
| LENS-43 | 4GDeltaSigma alt at 300 kpc | 4.285750e-12 | qw4_lensing_num.out |
| LENS-44 | DeltaSigma alt at 30 kpc | 9.46550252e+07 | qw4_lensing_num.out |
| LENS-45 | DeltaSigma alt at 100 kpc | 2.41627361e+07 | qw4_lensing_num.out |
| LENS-46 | DeltaSigma alt at 300 kpc | 7.68516524e+06 | qw4_lensing_num.out |
| LENS-47 | Lambda O(eps2) depletion at 30 kpc (%) | 0.0049 | qw4_lensing_num.out |
| LENS-48 | depletion at 100 kpc (%) | 0.181 | qw4_lensing_num.out |
| LENS-49 | depletion at 300 kpc (%) | 5.01 | qw4_lensing_num.out |
| LENS-50 | r_Lambda truncation (Mpc) | 0.652 | qw4_lensing_num.out |
| LENS-51 | K1a symbolic psi' residual | 0 exactly | qw4_lensing_sym.out |
| LENS-52 | K1b background equation residuals | 0 | qw4_lensing_sym.out |
| LENS-53 | K1c exact de Sitter EB/EN max relative | 1.80e-16 | qw4_lensing_sym.out |

### 2.7 QW4_BOLTZ — capture `checks.out`, `recomb.out`, `einstein_derivation.out`, `rhs_dump.out`, results JSON

| id | quantity | reported | capture |
|---|---|---|---|
| BOLTZ-01 | z_rec | 1281.4 | checks.out |
| BOLTZ-02 | CAMB zstar | 1090.03 | checks.out |
| BOLTZ-03 | eta_rec (Mpc) | 247.99 | checks.out |
| BOLTZ-04 | r_s (Mpc) | 129.47 | checks.out |
| BOLTZ-05 | CAMB rstar (Mpc) | 144.21 | checks.out |
| BOLTZ-06 | l_A | 337.0 | checks.out |
| BOLTZ-07 | CAMB l_A | 301.9 | checks.out |
| BOLTZ-08 | tau(z_rec) | 0.196 | checks.out |
| BOLTZ-09 | visibility FWHM in z | 151 | checks.out |
| BOLTZ-10 | L1(a) flatness | 1.18 | checks.out |
| BOLTZ-11 | L1(b) SW plateau | 9.504e-09 | checks.out |
| BOLTZ-12 | L1(b) A_s T0^2 | 1.239e-10 | checks.out |
| BOLTZ-13 | L1(b) ratio | 76.68 | checks.out |
| BOLTZ-14 | T0 | -0.239 | checks.out |
| BOLTZ-15 | L2 l_peak | 224 | checks.out |
| BOLTZ-16 | L2 l_peak/l_A | 0.66 | checks.out |
| BOLTZ-17 | L3 l_D | 1054.5 | checks.out |
| BOLTZ-18 | C0 TT/EE/TE | 0.032/0.033/0.019 | checks.out |
| BOLTZ-19 | C1 max | 228.142 | checks.out |
| BOLTZ-20 | K1 same-settings max rel diff | 0.00e+00 | checks.out |
| BOLTZ-21 | M1 flatness | 1.43 | checks.out |
| BOLTZ-22 | L4a/L4b/L4c/L4d | 0.000e+00 | checks.out |
| BOLTZ-23 | L4e record MUTATE | 2.511e+01 | checks.out |
| BOLTZ-24 | L1(b) resolution sensitivity | 8.9 at Nk=60/L=300 | checks.out |
| BOLTZ-25 | C1 production settings Nk/L | 80/350 | checks.out |
| BOLTZ-26 | C1 high settings Nk/L | 140/500 | checks.out |

### 2.8 QW4_A1_CENTRES — capture `a1_numbers.out`, `a1_map.out`, `a1_assembly.out`, results JSON

| id | quantity | reported | capture |
|---|---|---|---|
| A1-01 | C0 worst abs diff | 4.91e-3 | a1_numbers.out |
| A1-02 | C0 values reproduced | 16/16 | a1_numbers.out |
| A1-03 | C1 map rows | 21 | a1_map.out |
| A1-04 | C1 frozen classes covered | 19/19 | a1_map.out |
| A1-05 | C1 citation problems | 0 | a1_map.out |
| A1-06 | M1 median q range | 1.87e6 .. 2.15e12 | a1_numbers.out |
| A1-07 | M1' median q_well range | 1.33e18 .. 2.72e23 | a1_numbers.out |
| A1-08 | M1' mu_req range (/Mpc) | 2.28e11 .. 1.03e14 | a1_numbers.out |
| A1-09 | SLACS R canonical/alt | 1.8632 / 1.7895 | a1_numbers.out |
| A1-10 | SLACS rho_bar_b (kg/m^3) | 6.256e-20 | a1_numbers.out |
| A1-11 | SLACS Phi | 2.90e-6 | a1_numbers.out |
| A1-12 | SLACS q generous canonical/alt | 2.147e12 / 1.999e12 | a1_numbers.out |
| A1-13 | SLACS q_well canonical/alt | 2.720e23 / 2.491e23 | a1_numbers.out |
| A1-14 | SLACS mu_req_well canonical/alt | 1.033e14 / 9.882e13 | a1_numbers.out |
| A1-15 | X-COP R canonical/alt | 1.6448 / 1.5153 | a1_numbers.out |
| A1-16 | X-COP q generous canonical/alt | 1.903e7 / 1.524e7 | a1_numbers.out |
| A1-17 | X-COP q_well canonical/alt | 1.705e18 / 1.326e18 | a1_numbers.out |
| A1-18 | X-COP mu_req_well canonical/alt | 2.585e11 / 2.280e11 | a1_numbers.out |
| A1-19 | G13a OUT-M3 R canonical/alt | 1.5612 / 1.4311 | a1_numbers.out |
| A1-20 | G13a q generous canonical/alt | 1.868e6 / 1.434e6 | a1_numbers.out |
| A1-21 | G13a q_well canonical/alt | 1.994e18 / 1.532e18 | a1_numbers.out |
| A1-22 | G13a mu_req_well canonical/alt | 2.796e11 / 2.451e11 | a1_numbers.out |
| A1-23 | clock mass max SLACS (Msun) | 0.10 | a1_numbers.out |
| A1-24 | clock mass max R500 (Msun) | 2.84e6 | a1_numbers.out |
| A1-25 | clock mass max 2 Mpc (Msun) | 1.22e7 | a1_numbers.out |
| A1-26 | missing mass SLACS/R500/2Mpc (Msun) | 1.88e11 / 5.07e13 / 2.27e13 | a1_numbers.out |
| A1-27 | mu/a0 ratio canonical/alt | 6.16e6 / 5.10e6 | a1_numbers.out |
| A1-28 | G13a terciles (inner->outer) | 1.16->0.60, 1.75->0.91, 2.27->1.56 | a1_numbers.out |
| A1-29 | M2a objects with 3+ radii | 0 of 258 | a1_numbers.out |
| A1-30 | M4 rows with free parameters flagged | 5 of 21 | a1_map.out |
| A1-31 | map verdict counts | 14 REFUTED / 1 STATEMENT FALSE / 1 PROVED / 1 OPEN / 1 PARTIAL / 3 NOT DERIVABLE | a1_map.out |
| A1-32 | M5 controls passed | 4/4 | a1_map.out |
| A1-33 | verification checks | 7/7 | a1_assembly.out |

### 2.9 QW4_HCK1_JUNCTION — capture `qw4_counts.out`, `qw4_kl.out`, `qw4_verify.out`, `qw4_mutate.out`, results JSON

| id | quantity | reported | capture |
|---|---|---|---|
| HCK1-01 | C1 graded points | 5,580 | qw4_counts.out |
| HCK1-02 | C2 graded points | 512 | qw4_counts.out |
| HCK1-03 | C3 graded points | 32 | qw4_counts.out |
| HCK1-04 | total graded points | 6,124 | qw4_counts.out |
| HCK1-05 | C1 count failures (per eta) | 0 | qw4_counts.out |
| HCK1-06 | C2 failing states | 0 | qw4_counts.out |
| HCK1-07 | C3 failing states | 0 | qw4_counts.out |
| HCK1-08 | M5 count-claim rejected | every eta | qw4_counts_MUTATE.out |
| HCK1-09 | KL ratio eta=100 | 0.9982 | qw4_kl.out |
| HCK1-10 | KL ratio eta=10000 | 0.9999998 | qw4_kl.out |
| HCK1-11 | eta=100 min abs Delta | 2.281015e-03 | qw4_kl.out |
| HCK1-12 | eta=100 median abs Delta | 2.285164e-03 | qw4_kl.out |
| HCK1-13 | eta=1000 min abs Delta | 2.404590e-04 | qw4_kl.out |
| HCK1-14 | eta=1000 median abs Delta | 2.404634e-04 | qw4_kl.out |
| HCK1-15 | eta=10000 min abs Delta | 2.418351e-05 | qw4_kl.out |
| HCK1-16 | eta x Delta at eta=10000 | 0.2418 | qw4_kl.out |
| HCK1-17 | QZ count mismatches at eta=1000 | 22 of 104 | qw4_kl.out |
| HCK1-18 | QZ-valid points wrong > 1e-2 | 82 of 82 | qw4_kl.out |
| HCK1-19 | worst QZ relative difference | 4.371e+02 | qw4_kl.out |
| HCK1-20 | plateau (0,0) KL ratio 1000/3000/10000 | 0.3614 / 0.3614 / 0.3614 | qw4_kl.out |
| HCK1-21 | V1 certified Delta at eta=100 | 2.283477762e-03 | qw4_verify.out |
| HCK1-22 | V1 vs A5 relative | 1.04e-07 | qw4_verify.out |
| HCK1-23 | V2 A5 lop ratio | 0.998185 | qw4_verify.out |
| HCK1-24 | V2 relative vs A5 | 7.7e-11 | qw4_verify.out |
| HCK1-25 | V3 exact vs float det worst rel | 1.137e-13 | qw4_verify.out |
| HCK1-26 | V4 basis-invariance worst relative | 1.75e-75 | qw4_verify.out |
| HCK1-27 | R-S1 bounded states | 512/512 | qw4_mutate.out |
| HCK1-28 | R-S1 G(1e3)/G(1e4) | 1.131 / 1.131 | qw4_mutate.out |
| HCK1-29 | R-ghost leading coefficient | 3.522812e+03 | qw4_mutate.out |
| HCK1-30 | Row L compensated | 2.190e-12 | qw4_mutate.out |
| HCK1-31 | Row L mutant L1 | 4.906e-02 | qw4_mutate.out |
| HCK1-32 | Row S static response e | 1.962e-08 | qw4_mutate.out |
| HCK1-33 | M1g KL ratio | 6.221e-07 | qw4_mutate.out |
| HCK1-34 | M2 v_max | 2.000000 | qw4_mutate.out |
| HCK1-35 | M2 KL ratio | 0.8578 | qw4_mutate.out |
| HCK1-36 | M1t kinematic coefficient | 3.5228e+03 | qw4_mutate.out |

Total: 22 + 28 + 35 + 27 + 27 + 53 + 26 + 33 + 36 = 287 frozen headline numbers.

## 3. The frozen rerun procedure (no writes inside the repo)

S1. Scratch root, outside the repository:
`$HOME/.hermes/cache/scratch/qw5_verify_num/repo/`, structured as a fake repo root whose
`qwen_4_push/AGENTS_2026_12_11/<LANE>/` entries are **byte-identical copies** of the
committed lane folders (`cp -a`, then remove `_scratch/` and `__pycache__/` only if they
would contaminate outputs; the copies keep the committed scripts and inputs unchanged).
All other top-level record directories the scripts read through `HERE/../../..` are
present at the scratch root as symlinks to the real repository's read-only directories
(the same bytes at the same commits; the repository is never written).

S2. Each lane is run **in its copied folder**, with the working directory as the lane
folder or the scratch repo root as the lane's own run command requires. The lane's
committed scripts are not edited; a harness that must adapt a path does so only outside
the lane copy, and any such adaptation is reported.

S3. Commands, exactly (each lane's own frozen order; `cd` to the lane copy unless stated):

```
GRID      ./run_lane.sh                     (C0, C2, C1, T1, T2; exit OK iff gates hold)
FORMATION python3 qw4_formation.py          (writes qw4_formation.out + results JSON)
G0B       python3 g0bf_identity.py
          MUTATE=1 python3 g0bf_identity.py
          python3 g0bf_cosmo.py
          MUTATE=1 python3 g0bf_cosmo.py
          python3 g0bf_verify.py
          MUTATE=1 python3 g0bf_verify.py
          python3 make_numbers.py
CARRIER   python3 scripts/qw4_build.py       (from the lane folder)
          python3 scripts/qw4_machinery_check.py
A4        python3 -I -B join_qw4_a4.py
          python3 -I -B join_qw4_a4.py --mutate
LENSING   python3 qw4_lensing_sym.py
          python3 qw4_lensing_num.py
          python3 qw4_lensing_MUTATE.py
          python3 qw4_lensing_merge.py
BOLTZ     python3 qw4_boltz_einstein.py
          python3 qw4_boltz_rhs.py --dump
          python3 qw4_boltz_recomb.py
          python3 qw4_boltz_checks.py        (runs prod + high + M1 + M2 + K1 internally)
A1        python3 a1_numbers.py
          python3 a1_map.py
          python3 a1_assembly.py
HCK1      python3 qw4_counts.py
          python3 qw4_counts.py MUTATE
          python3 qw4_kl.py
          python3 qw4_mutate.py
          python3 qw4_verify.py
          python3 qw4_assemble.py
```

S4. Every command's exit code, wall time and peak RSS are recorded in the lane's `.out`
harness capture (`<LANE>_rerun.out`); stdout/stderr of the lane scripts go to
`<LANE>_rerun.log`. If a script writes its own `.out` in the copy, that file is compared
byte-for-byte (modulo the lane's declared nondeterministic fields) against the committed
one as secondary evidence.

S5. The results-JSON comparison (R4) is run by `compare.py` in this lane, which reads the
committed JSON from the scratch copy of the committed file and the fresh JSON from the
rerun, normalises both per R4, and prints every differing path with both values. The
headline-number comparison (section 2) is run by the same script: for each row it asserts
the reported string occurs in the named rerun capture at the frozen precision, and prints
the matched substring as the rerun evidence; a missing match is a DIFF.

## 4. The frozen audit list (provenance, from git log only)

A1. The lane's `FROZEN_CRITERIA.md` exists in the lane folder at HEAD.
A2. The commit that added/modified it touched **only** that file (`git show --name-only`):
no script, number, `.out` or results JSON in the same commit. Where a lane has more than
one criteria commit (A1_CENTRES base + addendum A1), each is checked separately.
A3. That commit is an ancestor of the commit carrying the lane's work product
(`git merge-base --is-ancestor`), and its commit time precedes it.
A4. Content provenance: name the commit(s) whose tree actually contains each lane's
scripts and results (`git log --format=%h -- <file>`); call out, with hashes, the known
shared-index sweeps: QW4_HEALTH_CONST content in `f584195264`;
QW4_CHART_DENSITY + 22 ELV1 files in `189b35c0c3`; QW4_A1_CENTRES content in
`bf55ad6d76` while `b81e486ac3` carries QW4_LENSING_HALF files. A lane whose files
landed in a sibling's commit is NOT a failure of the lane; it is recorded as attribution.
A5. Lane files untouched by this lane: at the end, `git status --porcelain` over all nine
lane folders must be empty (the verification lane writes only in its own folder and in
scratch). If a sibling session modifies a lane folder mid-run, it is reported, not
reconciled.

## 5. Words this lane uses (exactly)

Per number: **MATCH** / **DIFF** (with reported and rerun values) / **MATCH (precision-limited)**.
Per lane audit: **CRITERIA FIRST: PASS** / **FAIL (reason)**; **PROVENANCE: <hashes>**.
Lane-level: **NUMERIC VERIFICATION: N/N lanes re-run; M numbers checked; K MATCH; D DIFF**.
This lane never writes a physics word, never adopts, never changes a gate word.

## 6. Deliverables

- `FROZEN_CRITERIA.md` (this file, committed alone first).
- `compare.py` — the mechanical comparison (section 3 S5), no physics.
- `run_all.sh` + per-lane harness captures `<LANE>_rerun.out` / `.log` and the fresh
  `<LANE>_results.json` copies (in `rerun/`, repo-relative paths only inside committed data).
- `VERIFY_REPORT.md` — the table lane | number | reported | rerun | MATCH/DIFF (section 2
  numbering), the provenance section (A1-A5), the audit table, and a prominent
  discrepancy section (every DIFF, first).
- `verify_results.json` — machine-readable: rows, verdicts, totals, audit results.
- `DEPARTURES.md` — every deviation from this protocol, numbered.

Scratch stays outside the repo. No absolute repo path is written into any committed file.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
