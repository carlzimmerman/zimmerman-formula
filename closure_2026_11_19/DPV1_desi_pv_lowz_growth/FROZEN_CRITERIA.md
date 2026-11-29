# DPV1 FROZEN CRITERIA: low-redshift growth (DESI DR1 peculiar velocities; growth index), graded

Written 2026-11-19 before any graded measurement was read. TEST lane. Adopts nothing, relabels nothing, registers nothing.
Footings graded separately, never pooled. Cold dark energy is a gravitating field component; no particle is added.

## 1. Which prediction (the record's own, frozen; no new growth model is built)

**P-B (primary): form B's linear growth, CO1 (closure_2026_11_09/CO1_form_b_cosmology_computed, RESULT commit 3408454953,
criteria 020522140a).** CO1 computed form B's linear content in CLASS at F1A's B2 cold best fit per footing and graded it
against DESI DR1 f sigma8 (row C3, PASS / PASS). This lane re-uses CO1's exact recipe without change:
- parameters: `co1_linear.json` -> `C1.<footing>.pars` (h, omega_b, omega_cdm, ln 1e10 A_s, n_s, tau), canonical and alt;
- engine: CO1's `class_B` settings (flat, cosmological constant, N_ur 3.046, no massive neutrino);
- statistic: CO1's `fs8(M, z)`: f sigma8(z) = -(1+z) d sigma_8(z) / dz of total matter, R = 8/h Mpc, finite step 0.005;
- the cold component clusters as pressureless matter in the linear regime (CO1's form B linear content); the background is
  flat with constant rho_DE (FRZ2's flat branch), so a0 is constant over the window.

**P-H (reported only, not graded for a word): FINAL4's derived history H_A** (closure_2026_11_11/FINAL4_growth_history,
commit 5924dc95a6), already EXCLUDED by FINAL4 (forest Delta chi^2 9916 / 9009). Its committed table gives
D_m(B)/D_m(ref) at k = 0.1 h/Mpc only at z = 0.295 and 0 (0.87978 / 0.85853 canonical; 0.88042 / 0.85922 alt). The only
low-z use made here: ratio at z_eff by linear interpolation in ln a, and the shift in f from the finite difference of
ln(ratio) over ln a between those two nodes, f_H = f_ref + d ln(ratio)/d ln a. Reported as a multiplicative fσ8 shift on P-B.
No re-integration. Not graded because it is already excluded and the tilt that rescues it is post hoc.

## 2. Comparators (same engine, same fs8 function)
- **LCDM-P18**: CO1's DESI fiducial (`class_desi_fid`: h 0.6736, omega_b 0.02237, omega_cdm 0.1200, A_s 2.083e-9,
  n_s 0.9649, one 0.06 eV neutrino).
- **w0wa-DR2**: DESI DR2 BAO + CMB + DESY5 w0wa best values transcribed from memory (PROVISIONAL): w0 = -0.752,
  wa = -0.86, Omega_m = 0.3191, H0 = 66.74; omega_b 0.02237, A_s 2.083e-9, n_s 0.9649, one 0.06 eV neutrino
  (CLASS fluid with PPF). A second w0wa point (DESI+CMB+Pantheon+: w0 -0.838, wa -0.62, Omega_m 0.3114, H0 67.51) is
  reported as a bracket.
These rows are graded with the same words, so the RESULT says whether the test separates anything.

## 3. Data points (graded), to be read from the papers AFTER this file is written
- **D1**: DESI DR1 PV f sigma8 from maximum-likelihood fields, arXiv 2512.03229, at its stated z_eff.
- **D2**: DESI DR1 PV f sigma8 from correlation functions, arXiv 2512.03230, at its stated z_eff.
- **D3 (if published)**: the DESI DR1 PV consensus / combined value (if either paper states one), used as the headline row.
- **G1**: growth index gamma = 0.633 +- 0.024 (Cortes et al., arXiv 2611.15881, w0wa background). For each model,
  gamma_pred = ln f(z) / ln Omega_m(z), averaged over 0 < z < 1 (CLASS f at k-independent growth, uniform in z,
  step 0.05). If the paper defines gamma at a pivot or with a different form, use that form and say so.
- Errors: published 1-sigma (symmetrised as the mean of upper and lower if asymmetric). No covariance between D1 and D2
  is assumed; D1 and D2 are NOT combined (same galaxies); each is graded on its own. If a consensus D3 exists, the word is
  set by D3; otherwise by the stricter of D1, D2.
- **Definition check (required before grading):** which sigma8 (sigma_8(z_eff) of total matter vs a sigma8 of the fiducial
  at z = 0, or "fσ8(z=0)"), and whether the value depends on a fiducial cosmology. If the published number is f sigma8(z=0)
  extrapolated with a fiducial, compare the model at z = 0 instead and note it. If the definition cannot be determined,
  the row is NOT EVALUABLE.

## 4. Statistic and words
pull = (model - data) / sigma_data per point; chi2 = sum pull^2 over the graded points of a row.
- **PASSES**: |pull| <= 2 on the row's governing point(s).
- **STILL FAILS**: |pull| > 3. (Word "STILL" kept from the record's scorecard vocabulary; it means fails.)
- **NO VERDICT**: 2 < |pull| <= 3, or a known answer (KA) fails.
- **NOT EVALUABLE**: the data's definition cannot be matched, or the record's prediction does not exist at the data's z.
- **FRAGILE**: a PASSES or STILL FAILS is FRAGILE if switching D1 <-> D2 (or w0wa point to bracket) crosses a line.
- **Separation**: the test separates two models iff |pred_A - pred_B| / sigma_data >= 2. Otherwise the RESULT states
  "does not separate".

## 5. Known answers (must pass or the row is NO VERDICT)
- KA1: CO1 C3 fs8_B at BGS z 0.295 reproduced to 1e-4 (canonical 0.49060, alt 0.49195).
- KA2: CO1 DESI fiducial fs8 at z 0.295 reproduced to 1e-4 (0.47033).
- KA3: for LCDM-P18, gamma_pred within 0.545 to 0.56.

## 6. Hand estimate (before running)
Form B is Planck-like with sigma8 0.84: f sigma8(0.07) ~ 0.46-0.47; LCDM-P18 ~ 0.45; gamma ~ 0.55 for all three
(form B's linear growth is GR with a pressureless cold component). Expected: low-z growth does NOT separate form B from LCDM;
G1 pulls ~ -3.4 for every model alike.

## 7. Seen before the freeze (disclosed)
- The task statement gives gamma = 0.633 +- 0.024 (Cortes et al.). Seen.
- The DESI PV f sigma8 values: not read this session; recalled vaguely (~0.4-0.45 at z ~ 0.07 with ~10 % error),
  not used for any choice above.
- CO1 and FINAL4 results (all above) were read to find the prediction.
