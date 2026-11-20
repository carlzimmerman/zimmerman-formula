# CSA1 frozen criteria: the CMB stronghold, one pipeline and one rulebook for LCDM and form B

Written 2026-11-19, before any graded number. Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed. Adopts nothing.
Cold component = "cold dark energy" (the falling-clock state of form B's field); no particle on the framework's side.
Untracked folder; no git state changes; nothing downloaded.

## 0. Seen before freezing (disclosed)
- F1A (closure_2026_11_07/F1A_primary_cmb_audit, f1a.py sha256 d4669c60e4d1...): B2 cold fits, PA chi2 3740.157
  (canonical, h 0.67408 tied to a0) and 3740.301 (alt); best fit omega_b 0.022357, omega_d 0.120942, lnA 3.0752,
  n_s 0.96707, tau 0.0697; omega_d/omega_b 5.410 / 5.412; baryons-only +172,916 / +166,674; HMcode reading 3741.26.
  F1A fit cost about 1.9 s per evaluation (mostly nuisance profiling).
- A CAMB timing call at h 0.674, omega_b 0.02236, omega_c 0.1209 printed theta* 1.04065 (x100) and r_drag 146.87 Mpc.
- MDZ1: MUSE a0(z) weighted ln-slope 0.4262 +- 0.0806 per unit z (bins 0.502/0.824/1.046/1.274, bin errors read as
  1 sigma, "E1"); MDZ1's own label NO VERDICT (brackets span both words).
- LGS1: dropping the 197 legacy low-z Dovekie supernovae moves the flat Omega_m by -0.015.
- Memory notes of the record: DESI DR2 chains exclude freezing histories and prefer thawing (route 5 note, 11-19);
  general literature knowledge: CMB-only LCDM gives H0 near 67-68, SH0ES 73.04 +- 1.04 (Riess et al. 2022, ApJL 934, L7),
  DESI DR2 + CMB prefers w0-wa over Lambda at about 3 sigma, Planck PR3 had A_L above 1, PR4 near 1.
- CFG681 hard-codes the DESI DR2 BAO table (arXiv 2503.14738 Table IV) as data; that is the on-disk BAO vector used here.

## 1. Likelihood (shared, unchanged from F1A)
- F1A's own CamSpec NPIPE P-ACT cut (TT 143/217/143x217, TE, EE; ranges P_CUT in f1a.py) + ACT DR6 CMB-only
  (600 <= ell <= 6500), nuisances profiled by f1a.py's L-BFGS-B (warm start), same priors. Imported from f1a.py,
  not copied or edited. Data: _external_data/qx15_cmb_primary/.
- Theory: CAMB 1.6.6, lmax 7000, lens_potential_accuracy 1, massless neutrinos N_eff 3.046, T_CMB 2.7255,
  LINEAR lensing in every graded number (no HMcode / halofit in a verdict). HMcode reported once at each best fit
  as a bracket only.
- Known answer KA1: my theory call at F1A's canonical best fit must reproduce PA 3740.157 within 0.05.
- No ell < 30 TT, no low-ell EE in the likelihood (row "low-L" is therefore NO POWER for both sides). tau free in
  [0.01, 0.15] on both sides. Reported post hoc only: chi2 of tau against Planck 2018 low-L EE 0.0532 +- 0.0066
  (the record's CO2 pin; literature, Planck's reionisation model).

## 2. Fits (identical procedure)
- L6 (LCDM): (omega_b, omega_c, h, lnA, n_s, tau); flat, constant Lambda.
- B6 (form B, dark-energy field in the constant limit, H0 free): (omega_b, X, h, lnA, n_s, tau); omega_c := X omega_b
  passed to the same CAMB call. Six free numbers each.
- B5 (form B footing-tied, h set by a0 and kappa = 1/2): F1A's B2 fits, reused, not rerun (five free numbers + kappa
  fitted on galaxies).
- L7A (LCDM + A_L free), L7K (LCDM + Omega_k free, if budget allows; run last).
- Optimiser: scipy Nelder-Mead, one start at F1A's canonical best fit (h 0.67408; X 5.4096 for B6), initial simplex
  steps omega_b 3e-4, omega_c 0.01 (X 0.3), h 0.01, lnA 0.05, n_s 0.02, tau 0.02, A_L 0.1, Omega_k 0.01;
  maxfev 350, xatol 1e-5, fatol 0.02; bounds by quadratic penalty (1e6) with clipping, as F1A:
  omega_b [0.020, 0.025], omega_c [0.08, 0.16], X [3.5, 7.5], h [0.55, 0.85], lnA [2.8, 3.4], n_s [0.90, 1.05],
  tau [0.01, 0.15], A_L [0.5, 1.8], Omega_k [-0.15, 0.05]. Each fit checkpointed to parts/<fit>.json on finish.
- Equivalence check E1: B6's code path evaluated at X = omega_c/omega_b of L6's best fit must equal L6's chi2 to
  1e-6 (same linear-era equations). The fitted Delta chi2 (B6 - L6) is reported as found.
- Hessian H1: central finite differences of profiled PA chi2 around L6's best fit, steps (1.5e-4, 1.3e-3, 0.006,
  0.015, 0.005, 0.008); covariance = 2 H^-1. Used only for propagating the CMB-only uncertainty into the BAO and H0
  predictions and into the carried early-time prior of section 4. If H is not positive definite, the run reports it
  and uses the diagonal of the positive part (disclosed).

## 3. LCDM's distinctive CMB claims (same likelihood)
- A_L = 1: profile shift = sign * sqrt(chi2(L6) - chi2(L7A)). Omega_k = 0: same with L7K.
- Words: |shift| <= 2 HOLDS; 2 < |shift| <= 3 TENSION; > 3 FAILS.
- Out-of-sample: L6's best fit (no refit) predicts the 13 DESI DR2 BAO numbers (D_M/r_d, D_H/r_d at six tracers with
  their correlation r; D_V/r_d at BGS), computed by CAMB (r_drag from CAMB). Score chi2_pred with (a) BAO errors only,
  (b) BAO errors + CMB uncertainty propagated through the Hessian covariance (J C J^T). Convert to a Gaussian sigma
  with 13 dof. H0: pull = (73.04 - H0_L6)/sqrt(1.04^2 + sigma_H0^2), SH0ES value FROM THE LITERATURE (Riess et al.
  2022, ApJL 934, L7), not re-derived here. Same words as above (<= 2 / 2-3 / > 3: CONSISTENT / TENSION / FAILS).
- Form B with H0 free makes the identical prediction (same linear era); B5 footing-tied makes its own H0 prediction
  (h fixed by a0 and kappa), scored the same way.

## 4. Late-time sector (dark energy as a field)
- Carried from the L6 CMB fit: omega_b, omega_c (= X omega_b) and 100 theta* as a 3D Gaussian (mean at L6's best fit,
  covariance = the Hessian covariance mapped by the CAMB Jacobian). r_d, r_s(z*) and z* as linear functions of
  (omega_b, omega_c) from CAMB finite differences at L6's best fit. h is solved from theta* = r_s(z*)/D_M(z*) for each
  history (own integral; KA2: own theta* at L6 best fit within 2e-4 relative of CAMB's).
- Histories (flat; radiation as in F1A): Lambda (0 extra parameters); w0-wa CPL (2; w0 + wa < 0 enforced);
  thawing T: CPL with wa = -1.58 (1 + w0) (one-parameter calibration of thawing quintessence, de Putter and Linder
  2008, quoted from memory, flagged); freezing F: CPL with wa = +(1 + w0) (my one-parameter choice, frozen here).
  w0 bounds [-1.6, -0.3].
- Data: DESI DR2 BAO 13 numbers (CFG681 file, parsed from its text), DES-SN5YR Dovekie (CFG684 loader logic: HD csv,
  STAT+SYS, absolute magnitude marginalised analytically) in two samples: full (1820) and des_only (IDSURVEY == 10;
  the low-z legacy bracket). Combinations: BAO+CMBcarry; BAO+CMBcarry+DES5full; BAO+CMBcarry+DES5desonly.
  The BAO distances come from a fiducial-template extraction (a data-team assumption, stated, not removed).
- Scores: chi2, Delta chi2 vs Lambda, Delta AIC (k = extra DE parameters), Delta BIC (N = 13 + 3 + n_SN), implied H0.
  No prior credit to Lambda; the same penalty for every extra parameter.
- MUSE cross-check (form B only): a0(z) proportional to sqrt(rho_DE(z)); model slope = MDZ1's weighted slope
  (weights 1/sigma^2 from MDZ1's E1 bin errors) of 0.5 ln(rho_DE(z)/rho_DE(0)) over z = 0.502, 0.824, 1.046, 1.274.
  Pull = (0.4262 - slope_model)/0.0806. MUSE-pass: pull <= 2. Distance-pass: Delta AIC <= 4 against the best history
  in the same combination AND BAO-part chi2 PTE > 0.0027. Extra row: CPL fitted jointly with the MUSE slope term
  (pull^2 added), reporting its distance-chi2 cost.
- Implied a0 at z 0 with kappa = 1/2: canonical definition (1/2) c sqrt(G rho_DE0), alt definition (1/2) c sqrt(G rho_crit0),
  compared with 9.3603e-11 and 1.1312e-10.

## 5. Scorecard labels (each must follow from a number)
- SHARED: both sides spend the same free numbers on the row and |Delta chi2| <= 0.5.
- LCDM STRONGER / FORM B STRONGER: one side better by Delta AIC > 4 (chi2 + 2 x free numbers spent on that row).
- NOT SEPARATED: |Delta AIC| <= 4 with the data having power on the row.
- NO POWER: the row's data are not in the likelihood, or the sigma exceeds the separation between the two accounts.

## 6. Mutation arms
- M1 (planted): X halved (omega_c / 2) at the L6/B6 best fit, nothing refit: PA chi2 must rise by > 100.
- M2 (planted): DESI LRG2 D_M/r_d shifted by +5 sigma: the BAO prediction chi2 (BAO errors) must rise by > 15.
- M3 (planted, late time): BAO table replaced by a w0 -0.7, wa -1.0 mock built from L6's carried early physics (no
  noise): the w0-wa fit must recover w0 within 0.05 and wa within 0.2, and beat Lambda by Delta chi2 > 10.
- N1 (null): B6 refit from a different start (F1A alt best fit, h 0.69, X 5.0) must reach B6's chi2 within 0.5.
- N2 (null, late time): each history fit run from two starts must agree within 0.05 in chi2.

## 7. Budget
Single process, OMP_NUM_THREADS 4, about 90 minutes in total; order L6, B6, H1, L7A, N1, L7K. Wall time per stage
logged. Anything not run is marked NOT RUN.
