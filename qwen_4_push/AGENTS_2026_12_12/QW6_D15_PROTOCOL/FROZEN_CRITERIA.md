# QW6_D15_PROTOCOL — FROZEN CRITERIA

Lane QW6_D15_PROTOCOL, qwen_4_push wave 2026-12-12. Written before any script, mock, number or output
exists in this folder; committed alone. Changes after this commit go in a new dated file, never by editing
this one. Information only: **adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* are FITTED.
Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. No network. No DR4/D15
data are read or unblinded by this lane; every mock number is a MOCK.

## 0. The frozen question

Can a pre-registered estimator built from (i) a 66-month epoch-astrometry triple veto and (ii) a
radial/tangential velocity-anisotropy term recover the wide-binary velocity-boost asymptote gamma-hat
**unbiased** with a **total sigma_b <= 0.020** on a synthetic DR4-like Newton sky containing **5% residual
hidden inner triples**, and recover a **MOND-like boost truth (gamma 1.16-1.18 above 2 kAU)** at **>= 3
sigma_b separation**, on **each footing separately**? If yes, freeze the protocol for DR5. If no, name the
exact surviving systematic and the achievable sigma_b. Words: **PROTOCOL FROZEN (sigma_b = ...)** /
**NOT REACHABLE (blocker, floor)** / **OPEN (missing datum)**. No other outcome word is used.

## 1. Mock generation (frozen)

### 1.1 Population

The velocity/orbit population is the registered DR4 forward model, imported read-only:
`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (`make_population`, sha256 7c884e0e...) — M1 ~ U(0.45,1.25) Msun,
q ~ U(0.30,1.00), M2 = max(q M1, 0.15), d volumetric in 25-250 pc, a ~ a^-1.6 over 1-60 kAU before selection,
thermal e (f(e)=2e), uniform mean anomaly, isotropic orientation, projected separation selected to 2-30 kAU,
G < 17 both, 5% Gaussian mass scatter. The lane implements an arithmetic copy that returns the same 10 frozen
fields plus the 3-D orbit (r3, v3) it needs for the anisotropy decomposition; control C1 checks byte identity
of the 10 frozen fields on a shared seed. Every mock catalogue is a **matched resample** of a large generator
pool (pool 400,000 selected pairs, seed block 7100) to the **stored registered DR4 catalogue's pair statistics**
(`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`, 7,416 pairs): for each
target row, draw a pool pair with projected separation within +-2% (widening to 5% then 10% only if the window
holds < 20 pool pairs, and the widening is recorded), total mass within +-10%, and distance within +-10%.
The matched pair contributes its orbit (e, phase, orientation) and its noise draw; the target's s/M_tot/d set
the sample frame. Control C5 checks the mock marginals (deciles of s, M_tot, d) against the stored catalogue.

### 1.2 Primary and secondary sizes

- **Primary: N_cat = 7,416** — the registered DR4 catalogue's own size; the DR4-like case.
- Secondary sensitivity only: **N_cat = 30,000** — the preregistration's frozen N. The pass rule of section 5
  is evaluated on the primary. The 30,000 row is reported beside it and can never substitute for it.

Both footings are generated separately because a0 enters the y-bin and the boost shape; the pair population
is footing-independent. Footings are never pooled.

### 1.3 Truths

- **T_N (Newton):** gamma = 1 exactly.
- **T_M (MOND-like boost):** the registered EFE-saturated shape `gamma(y) = 1 + (gamma_inf-1) y_extN/(y_extN+y)`
  with y = g_true/a0, y_extN = y_newt_from_obs(GEXT_PHYS/a0), and **gamma_inf = 1.1614 canonical /
  1.1917 alt** (Arm A's frozen band floor on each footing). Above 2 kAU this is the registered 1.16-1.18
  boost; it is a scale on the true 3-D relative velocity (both sky components multiplied), which is the frozen
  `vtilde_of` model.
- A scale-boost invariance control (C6) verifies that this truth leaves the radial/tangential ratio unchanged.

### 1.4 Hidden inner triples

The DP2 A-T model verbatim (`dr4_push_2026_11_05/DP2_n_forecast_triples/FROZEN_CRITERIA.md` section 2.1),
applied to a fraction **f_triple in {0.00, 0.05, 0.18}** of catalogue pairs, understood as the **residual**
hidden-triple fraction that survived the registered NSS/RUWE screens (the mocks are post-screen DR4-like
catalogues):

- host: primary or secondary with probability 1/2; companion mass m = q M_host, q ~ U(0.1,1);
- inner period log10 P[d] ~ Normal(5.03, 2.28), redrawn until P >= 1 d and a_in <= r3D/3;
- circular inner orbit, isotropic orientation, uniform phase; light ratio q^4; photocentre fraction
  beta = q/(1+q) - q^4/(1+q^4);
- proper-motion kick: beta v_rel projected on the sky, times the 66-month baseline average
  |sin(pi T/P)/(pi T/P)|, T = 5.5 yr, added to the host star's PM (the sign enters the relative PM by host);
- mass term: the outer orbit's true velocity scaled by sqrt((M_tot + m)/M_tot); photometric mass unchanged.

Injected triple velocity amplitudes are therefore the model's own beta v_rel distribution; no amplitude
rescaling is applied. The model's limitation (no triples below 1 d, no false positives) is stated, not repaired.

### 1.5 Noise

The registered DR4 error model: per-star sigma_pm and sigma_plx from Lindegren+2021 interpolated at G, scaled
by the frozen DR4 APPROX factors (66/34)^-1.5 = 0.372 (PM) and (66/34)^-0.5 = 0.718 (parallax); per-pair 5%
Gaussian mass scatter; observed distance from the noisy parallax. No RV, NSS, RUWE or ipd false positives are
modelled: the mocks are clean apart from the injected triples. Stated as a limitation of every number.

### 1.6 Epoch-astrometry model

Where the mock models the epoch signal, it is the registered DP2 A-D model on the 66-month baseline:
alpha = beta a_in parallax [mas]; S = alpha for P <= T; S = alpha (1 - cos(min(pi T/P, pi))) for P > T;
**detection iff S >= 0.10 mas** (DR4 at G < 17). No false positives. The model's known blind spot
(log P ~ 4.5-6.0 d, low q: long-period, unresolved companions that still kick the wide orbit) is stated;
the veto is not credited with detecting it.

## 2. Estimators (frozen)

### 2.1 E0 — the frozen DR4 protocol (control)

The registered estimator verbatim, imported read-only: per-bin median of vtilde in 8 bins of
log10 y_proj = log10(g_proj/a0) with EDGES = [-1.5,-1.1,-0.8,-0.5,-0.2,0.1,0.5,1.0,2.2], VTCAP = 6.0,
MINBIN = 80, 200-resample bootstrap per-bin sigma; 1-parameter fit of gamma_inf on GRID 0.90-1.50 step 0.0025
with the nuisance kappa anchored on log10 y_proj >= 0.5 (window 0.95-1.05) and profiled analytically over the
deep bins; model medians are the frozen CFG943 master (`campaign_fresh_gravity/CFG943_dr4_readiness/
cfg943_model_medians.npz`, sha256 497992db..., built from a 3,000,000-pair frozen master). E0 is applied to
every mock unchanged. E0 is the **control protocol**; it is not the proposed estimator.

### 2.2 E1 — the proposed estimator: epoch veto + radial/tangential anisotropy

**Step 1 — epoch-astrometry triple veto.** Remove every pair with a modelled epoch detection (section 1.6).
The veto uses the mock's true inner-orbit parameters (the best-case detector; a real DR5 orbit fit adds its
own false negatives and false positives, which are outside this lane's model). The veto is applied before any
statistic is formed; the model vectors of step 3 are built on the same post-veto selection.

**Step 2 — observables.** In each of the same 8 y-bins, on the pairs surviving the veto and with vtilde < 6.0:

- Level: L_b = median(vtilde).
- Pair-frame components: for each pair, s_hat is the sky direction of the projected separation
  (r3_x, r3_y)/|(r3_x, r3_y)| in the same east/north axes as the observed PM vector; u_par = (v_p . s_hat)/v_c,
  u_perp = (v_p . n_hat)/v_c with n_hat perpendicular to s_hat, v_c = sqrt(G M_obs / s_obs).
- Anisotropy: A_b = (S_par - S_perp)/(S_par + S_perp), with S_par = mean(u_par^2), S_perp = mean(u_perp^2)
  over the bin (both components use the same vtilde < 6.0 cap). A_b is dimensionless, self-normalising
  (insensitive to the overall velocity calibration) and invariant under a common scale of the velocity vector.

**Step 3 — model vectors.** One footing-independent master of 400,000 selected pairs (seed block 7200) with
triple parameters drawn for every pair, resampled to the same stored-sample marginals and carrying the same
noise. For each model triple fraction f_m in {0.00, 0.02, 0.05, 0.08, 0.12, 0.18, 0.25, 0.30} (a fixed random
subset of the master at each f_m), each footing and each gamma on a model grid 0.90-1.50 step 0.01, apply the
truth boost shape and the epoch veto, and store L_b^mod(gamma, f_m) and A_b^mod(gamma, f_m). The fit grid is
the frozen 0.0025 grid, reached by linear interpolation in gamma between model nodes. The model's finite-MC
error (median bootstrap 100 resamples at the reference point, and the analytic mean-square error) is added in
quadrature to the data errors; it is not fitted away.

**Step 4 — joint fit.** Per mock, compute L_b and A_b in the 8 bins with a paired 200-resample bootstrap;
form the per-bin 2x2 covariance [[sigma_L^2, rho sigma_L sigma_A],[rho sigma_L sigma_A, sigma_A^2]]. Minimise

    chi2(gamma, f) = sum_b d_b^T C_b^-1 d_b ,  d_b = (L_b - L_b^mod(gamma,f), A_b - A_b^mod(gamma,f))

over the 2-D grid (gamma on the 0.0025 grid, f on the 8 frozen values). Report gamma-hat = best-fit gamma,
f-hat = best-fit f, and sigma_fit = half-width of the Delta-chi2 = 1 profile over f (the interval of gamma
values whose chi2, minimised over f, is <= chi2_min + 1). f-hat is clipped to [0, 0.30] by the model grid;
a best fit at a grid edge is flagged, never repaired.

**Step 5 — additive calibration.** Measure the estimator's additive offset c_foot on an independent
**calibration ensemble** of T_N, f=0.00, N_cat=7,416 mocks (K_cal = 20 per footing, seed block 9100, not used
anywhere else), c_foot = mean(gamma-hat) - 1. Apply gamma_corr = gamma-hat - c_foot to every cell. The
calibration is truth-independent by construction (T_N only); its uncertainty is sd_cal/sqrt(K_cal) and enters
the systematic budget. No other correction is applied.

## 3. Validation ensemble (frozen)

- Primary: per footing, per truth {T_N, T_M}, per f_triple {0.00, 0.05, 0.18}: **K = 40 mocks** at N_cat=7,416.
  Seeds `default_rng([2026, 1212, 7416, truth_index, f_index, k])` with truth_index 0/1, f_index 0/1/2, k = 0..39;
  the calibration block uses k = 9100+ and is disjoint.
- E0 is run on every primary mock (the control and the baseline whose bias/sigma are quoted beside E1).
- Secondary: per footing, per truth, per f_triple {0.00, 0.05}: K = 20 mocks at N_cat=30,000, seeds
  `[2026, 1212, 30000, truth_index, f_index, k]`.
- Every mock number is a MOCK. No DR4/D15 data enter any fit, veto or calibration.

## 4. Blinding rule (frozen)

1. `qw6_run.py --blind` writes `blind_outputs.json` containing per-mock (gamma-hat, f-hat, sigma_fit,
   diagnostics) and **no truth label, no bias, no aggregate**. The runner prints only counts, checksums and
   wall time; it never prints a recovered value beside a truth.
2. The single comparison script `qw6_compare.py` is run **once** after the blind file exists; it joins the
   frozen truth map (seed index -> truth) and writes every table to `QW6_COMPARE.out` and
   `QW6_D15_PROTOCOL_results.json`. Its output is read, not recomputed by hand.
3. The pass rule, thresholds, estimator, mock model and seeds in this file are frozen before the blind file
   exists. Any change is a new dated criteria file and voids the run.

## 5. Pass rule (frozen; per footing, never pooled)

For each footing separately, on the primary ensemble:

- **P1 (bias, Newton):** at f_triple = 0.05, |mean(gamma_corr) - 1| <= **0.005**.
- **P2 (total sigma_b, Newton):** at f_triple = 0.05, **sigma_b <= 0.020**, where
  sigma_b = sqrt(sigma_fit^2 + sigma_sys^2),
  sigma_fit = mean per-mock Delta-chi2=1 error,
  sigma_sys = sqrt(sigma_cal^2 + max(0, sd_mock^2 - sigma_fit^2)),
  sd_mock = mock-to-mock standard deviation of gamma_corr,
  sigma_cal = sd of the calibration ensemble mean.
- **P3 (MOND bias):** at f_triple = 0.05, |mean(gamma_corr) - gamma_inf(footing)| <= **0.005**.
- **P4 (MOND separation):** at f_triple = 0.05, (mean(gamma_corr) - 1)/sigma_b >= **3.0**.
- **P5 (guard):** f-hat lies inside [0, 0.30] in >= 95% of the f_triple=0.05 mocks on both truths; no more
  than 10% of fits sit at a grid edge; kappa of E0 (where printed) inside [0.95,1.05] for >= 95% of mocks.

**PROTOCOL FROZEN** iff P1-P5 hold on **both** footings. Otherwise the outcome is **NOT REACHABLE**, with the
failing systematic named, the achievable sigma_b printed, and the N required for sigma_fit <= sqrt(0.020^2 -
sigma_sys^2) printed. If a needed datum (e.g., real epoch astrometry to calibrate the detector) is missing, the
outcome is **OPEN** with that datum named. No other word.

## 6. Twins (each must FAIL on content)

Each twin is a mutated protocol run through the same validation cells and check script; a twin that does not
deviate from the declared invariant is reported as **TWIN DOES NOT BITE** in DEPARTURES.md (the criteria were
wrong about what is load-bearing), never repaired silently.

- **T1 NO-VETO:** E1 with the epoch veto disabled. Invariant: Newton bias at f=0.18 within +-0.005; bites if
  the twin's |bias| exceeds it.
- **T2 NO-ANISO:** E1 with A_b removed (level-only fit over the same model grid). Invariant: f-hat recovery on
  the f=0.05 Newton cell within +-0.10; bites if it fails, or if the twin's Newton bias exceeds 0.005.
- **T3 UNBOUNDED-PRIOR:** E1 with f extended to [0,1] on a flat grid (the unbounded companion prior).
  Invariant: f-hat <= 0.30 in >= 95% of f=0.05 mocks and Newton bias within 0.005; bites if either fails.
- **T4 SIGN-FLIP:** E1 with A_b replaced by -A_b in the likelihood. Invariant: the fit is not driven to the
  gamma grid edge and the Newton bias stays within 0.005; bites if either fails.

## 7. Controls (each must PASS)

- **C1 known answer:** E0 on T_N, f=0, N_cat=30,000 reproduces the committed CFG943 A0 value
  gamma-hat = 1.0037 within max(3 x 0.0168/sqrt(K), 0.005).
- **C2 generator identity:** the lane's population copy returns the 10 frozen `make_population` fields
  byte-identically to the frozen function on a shared seed.
- **C3 veto calibration:** the veto's removed fraction of all pairs reproduces DP2's Dphys model at f=0.05,
  f=0.10 and f=0.20 (committed 0.026, 0.051, 0.102) within +-0.01 absolute.
- **C4 determinism:** three fixed mocks rerun to bit-identical gamma-hat and f-hat.
- **C5 sample statistics:** the mock catalogue's s, M_tot, d deciles match the stored registered DR4
  catalogue's within the matched-resampling windows (2%/10%/10%).
- **C6 scale-boost invariance:** mean A_b under T_M minus mean A_b under T_N is within +-0.003 in every bin
  (the anisotropy is blind to the registered scale boost; this is the physical fact the lane turns on).
- **C7 degenerate input:** a bin below MINBIN is dropped, not silently fitted; the empty claim set is rejected.

"Controls compile" means each control runs to completion and passes; a control that fails voids the lane.

## 8. What is reported (every number with source file and hypothesis set)

- The gamma-hat table: truth x f_triple x footing, mean, sd, bias, sigma_fit, sigma_b, sigma_sys components,
  E0 and E1 side by side.
- The anisotropy table: A_b per bin for T_N, T_M and the f_triple cells; the C6 difference.
- The veto table: removal fractions per f_triple and the residual kick-variance share.
- The f-hat table and the grid-edge flags.
- Twin and control results; the exact failing systematic and the achievable sigma_b if the rule fails.
- The remaining open steps, named.

## 9. House rules

No network; no fabricated numbers; a negative result is a deliverable. Pathspec-only commits; this file was
committed alone before any other file in this folder existed. Scratch stays in `_scratch/` (untracked). No
absolute repo paths in committed outputs. Every deliverable file ends with the termination line:

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
