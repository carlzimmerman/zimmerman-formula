# RCZ1 FROZEN CRITERIA: does RC100 read with a constant a0 or with a0 proportional to E(z)?

Written and committed alone before any outcome value is scored, before `rcz1_split.py`, `rcz1.py` or any number of
this lane exists. TEST lane: adopts nothing, relabels nothing, edits no other lane's file. Footings canonical
(a0 = 9.3603e-11 m/s^2, rho_Lambda) and alt (a0 = 1.1312e-10 m/s^2, rho_crit) are graded side by side and never
pooled. kappa = 1/2 FITTED.

## Owner's go
`closure_2026_12_07/OWNER_DECISION_2026-12-07b_RC100_FETCH.md`. His words, verbatim: "Yes, fetch RC100". Scope as
read by the coordinating session: that one paper's per-galaxy tables, public copy, anonymous, no account, no terms,
under 50 MB.

## Question
The record's law has a constant acceleration scale a0 = (1/2) c sqrt(G rho) (form B; AZT1: a0 is a coefficient, the
same at every redshift). Rival family: a0 tied to the Hubble rate, a0(z) = a0 E(z)^p with p = 1. Does the RC100
sample (Nestor Shachar et al. 2023, ApJ 944, 78, arXiv 2209.12199; 100 rotating star-forming discs at z = 0.6 to 2.5)
read with p = 0 or with p = 1?

**What this does not test.** It separates Lambda-tied (constant) rules from Hubble-tied rules. It does NOT test the
coefficient 1/2 against 0.4824 or 0.4607 (KPR1): those differ by 3.5 % and 7.9 % in a0, far below this sample's reach.

## Step 0, record check (headlines read 2026-12-07; none scored RC100; none froze a rule this lane contradicts)
- FRZ2 (closure_2026_11_10): Lyman-alpha forest with a0(z) free; no framework a0(z) passes the forest gate on either
  footing, every power law fails. Not RC100; not a disc test.
- MDZ1 (closure_2026_11_14): MUSE-DARK's binned a0(z) rise against the law; NO VERDICT on both footings (brackets span
  both words); notes the law and constant-a0 MOND are not separated there.
- MSA1 (closure_2026_11_19): 24 MSA-3D JWST discs at 0.57 < z < 1.69; level NO VERDICT on both footings, a0(z) shape
  row has no power (law vs constant a0 separated by 0.15-0.23 sigma). Uses the simple interpolating function; this lane
  uses nu_RAR (below), as the brief directs; the difference is stated, not reconciled.
- AZT1 (closure_2026_12_03): form B's a0 is constant at every redshift (Lambda case, Delta = 0.00 dex); the evolving
  a0(z) belongs to the law with rho_DE(z) put in by hand. RCZ1's p = 0 is that prediction.

## Data (located before freezing; values not inspected, see "Not blind")
- arXiv e-print 2209.12199: served as a PDF (no LaTeX source). Its Appendix B table (Table 3 there) is a raster image.
- Journal (IOPscience, open supplementary ASCII tables of ApJ 944, 78, DOI 10.3847/1538-4357/aca9cf):
  `apjaca9cft3_ascii.txt` = "Table B1, RC100 Galaxy Best-fit Parameters and Characteristics", 100 rows, tab separated.
  Columns (header read): Index, Galaxy, z, FWHM, T_int, delta log(SFR/SFR_MS), log M*, log M_baryon (err),
  log M_bulge (err), R_e [kpc] (err), f_DM(R_e) (err), V_circ(R_e) [km/s] (err), sigma_0 [km/s] (err),
  log M_vir^SMHM, log Sigma_SFR, log Sigma_DM(R_e). Errors are printed in brackets after each value (symmetric 1 sigma,
  the average of the paper's three fitting methods with combined uncertainties). log M* has no error.
- CDS / VizieR `J/ApJ/944/78`: ReadMe returned 404 on cdsarc.cds.unistra.fr and vizier.cfa.harvard.edu.
- Paper definitions (Section 3): f_DM(R_e) = V_DM^2(R_e) / V_circ^2(R_e); bulges spherical Sersic n = 4 with projected
  R_e,bulge = 1 kpc; discs deprojected Sersic, flattened (q0), with their own n_s; NFW halos; pressure support per
  Burkert et al. 2010. M_baryon, B/T, R_e and f_DM are fitted from the kinematics in one joint fit.

## Data-team assumptions named (red team, not fixed here)
- M_baryon is a kinematic fit output, fitted jointly with f_DM under an NFW halo. The pair (M_baryon, f_DM) is
  therefore correlated within each galaxy; the lane does not model that covariance (not in the table). A miss could be
  the fit's degeneracy (baryons traded for halo) as much as the law.
- Pressure-support correction (Burkert 2010) raises V_circ above V_rot; it is the data team's assumption.
- Disc thickness and n_s are not in the table; the lane's geometry (below) is a thin exponential, a stated simplification.

## Law (rule 6: the law is used on galaxy scales only; these are galaxies)
nu(y) = 1 / (1 - exp(-sqrt(y))), y = g_b / a0. This is the record's nu_RAR, as carried in README ("Delta(s) = s /
(exp(sqrt(s)) - 1)", the same kernel in its g_phi form) and as coded in `campaign_fresh_gravity/CFG4_common.py`
line 201, `nu_rar(y) = 1/(-expm1(-sqrt(y)))`, the SPARC-gate kernel there. Information row only: the record's P2 kernel
nu = sqrt(1 + 1/y) (same file, line 195).

## Per galaxy (formulas fixed before reading values)
Constants (SI): G = 6.67430e-11, M_sun = 1.98892e30 kg, kpc = 3.085678e19 m, c = 2.99792458e8.
- Baryons: M_bar = 10^(log M_baryon), M_bul = min(10^(log M_bulge), M_bar), M_disc = M_bar - M_bul.
- Geometry at R = R_e (disc effective radius from the table):
  - disc: thin exponential (Freeman), R_d = R_e / 1.678, V_d^2 = 4 pi G Sigma0 R_d u^2 [I0(u)K0(u) - I1(u)K1(u)],
    u = R / (2 R_d), Sigma0 = M_disc / (2 pi R_d^2);
  - bulge: Hernquist sphere, a = 1 kpc / 1.8153 (projected R_e,bulge = 1 kpc as the paper fixes),
    g_bul = G M_bul / (R + a)^2;
  - g_b = V_d^2 / R + g_bul.
- E(z) = sqrt(Omega_m (1+z)^3 + Omega_Lambda), Omega_Lambda = 0.6847, Omega_m = 1 - Omega_Lambda (Planck 2018, flat,
  radiation neglected); the same E(z) on both footings (the footings differ in a0 only).
- f_pred(p) = 1 - 1 / nu(g_b / (a0 E(z)^p)), p in {0, 1}.
- sigma_pred,i: standard deviation of f_pred over 2000 seeded Monte Carlo draws of log M_baryon, log M_bulge (Gaussian
  in dex with the table errors) and R_e (Gaussian, truncated at 0.1 kpc).
- f_obs = the table's f_DM(R_e) with its error sigma_obs (floored at 0.01). Not clipped.
- Weights w_i = 1 / (sigma_obs,i^2 + sigma_pred,i^2(p)).

## Sample
All rows of Table B1 with z, log M_baryon, log M_bulge, R_e, f_DM and their errors parseable. A row is dropped only
if one of these is missing or unparseable; every drop is listed. No other cut. The lensed galaxy J0901+1814 is used as
tabulated.

## Statistics, per hypothesis p (each footing separately)
- D_abs(p) = weighted mean over all galaxies of (f_obs - f_pred(p)).
- D_diff(p) = weighted mean of (f_obs - f_pred(p)) for z >= 1.5 minus the same for z < 1.5.

## Errors
- sigma_boot: standard deviation over 5000 seeded bootstrap resamples of galaxies (weights recomputed per resample).
- Registered systematics (judgement values, stated as such):
  - D_abs: common baryonic mass scale 0.15 dex: sigma_sys,abs(p) = |D_abs(p; M_bar, M_bul x 10^+0.15) -
    D_abs(p; x 10^-0.15)| / 2.
  - D_diff: 0.10 dex between the bins: sigma_sys,diff(p) = |D_diff(p; z >= 1.5 masses x 10^+0.10) - D_diff(p; x
    10^-0.10)| / 2.
- sigma_tot = sqrt(sigma_boot^2 + sigma_sys^2), per statistic, per p, per footing.

## Power forecast (from inputs.csv only, committed before the outcome is read)
The outcome errors are in `outcome.csv`, so the forecast assumes sigma_obs = 0.10 for every galaxy (judgement value)
and sigma_stat = sqrt(1 / sum w_i) in place of the bootstrap. D_pred = weighted mean of (f_pred(1) - f_pred(0)) for
D_abs, and its bin difference for D_diff (the value the p = 0 statistic would show if p = 1 were true).
S = |D_pred| / sqrt(sigma_stat^2 + sigma_sys^2), per statistic and footing. S < 2 is NO POWER for that statistic: it is
still read once, printed as INFORMATION ONLY, and gives no word. The forecast also prints S with sigma_stat x 1.5
(information only; the word uses the unscaled S).

## Words (per footing, per powered statistic), z_p = D(p) / sigma_tot(p)
- CONSTANT a0 STANDS, HUBBLE-TIED DOES NOT: |z_0| < 2 and |z_1| >= 2.
- CONSTANT a0 FAILS ON THIS FOOTING: |z_0| >= 2 (the print says whether |z_1| < 2).
- NOT SEPARATED: |z_0| < 2 and |z_1| < 2.
- NO POWER: forecast S < 2.
- NOT EVALUABLE: columns missing, or a control below fails.
If the two statistics give different words on one footing, both are printed and the footing's line is MIXED.
A FAILS reads against "form B's law with constant a0 on this sample at the registered systematics", not against the
coefficient 1/2. Any miss is printed with the law reading and the data-systematics reading at equal strength.

## Controls (run at score time, at the real inputs and real errors)
- C1 (p = 0 planted): f_obs,mock = f_pred(0) + N(0, sigma_obs,i), 200 seeded realisations. For each powered statistic
  the median |z_0| must be < 2 and the median |z_1| >= 2.
- C2 (p = 1 planted): f_obs,mock = f_pred(1) + N(0, sigma_obs,i), 200 realisations. For each powered statistic the
  median |z_1| must be < 2 and the median |z_0| >= 2.
  (Mocks carry no systematic offset, but sigma_tot includes sigma_sys, as in the real read.)
- C3 (shuffle): in the p = 1 planted mocks, the redshifts are shuffled among galaxies (galaxy values kept); the median
  |z| of D_diff(0) over 200 shuffles must be < 1.
- A control that fails makes that statistic NOT EVALUABLE on that footing.
- Information: the real data with redshifts shuffled (200 times): distribution of D_diff(0) printed.

## Information rows (no words)
- a0(z) = c H(z) / 6 and a0(z) = c H(z) / (2 pi), H0 = 67.4 km/s/Mpc, each at its own normalisation: D_abs, D_diff, z.
- Galaxies with V_circ / sigma_0 < 3 dropped (the table gives V_circ, not V_rot; the paper's pressure-support
  correction is a data-team assumption): D_abs, D_diff, z for p = 0 and 1.
- Spherical geometry: g_b = G (M_disc / 2 + M_bul (R_e / (R_e + a))^2) / R_e^2.
- P2 kernel nu = sqrt(1 + 1/y).

## Not blind
- NOT BLIND to the paper's published headline: the dark fraction inside R_e falls toward high redshift; abstract-level
  numbers are known.
- While checking the table's print format (values in brackets) before this file, the last two rows were printed by
  mistake: both at z = 2.47 and 2.52 with f_DM(R_e) = 0.08. No other row value was seen. Nothing above was changed
  after that.

## Order
(1) this file, committed alone; (2) fetch log + `rcz1_split.py` -> `inputs.csv`, `outcome.csv` (column names and row
counts only); (3) `rcz1.py forecast` -> `forecast.out` (inputs only); (4) `rcz1.py score` (one run, refuses a second)
-> `score.out`, `rcz1.json`, `RESULT.md`. Any change after (1) is a dated entry in `DEPARTURES.md`, committed alone
before use.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
