# RAW2 FROZEN CRITERIA: G2 and G15 rebuilt from raw Gaia DR4 astrometry with our own analytic steps

Frozen 2026-12-09, committed alone (with `ASSUMPTIONS_LEDGER.md` and the lane's `.gitignore`) before any script of the
lane reads data. Opened on Carl's words "Yes, GO on downloads" (relayed by the opening session). Information only:
adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. Canonical a0 9.3603e-11 and alt 1.1312e-10 m s^-2,
never pooled.

**Not blind.** The registered DR4 gamma-hat (1.1375 / 1.1575, sigma_b 0.0629 / 0.0572, UNDECIDED) and the DLC/EBM
results are known to the author. By PRX1 section 2 (a) any DR4-built sample is post hoc: RAW2's label is information
printed beside G2 and G15, never a D15.

## 1. Data

- **R0 (RAW, in hand):** `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/stage_A_nss0.npz`, sha256
  2bc0ea726dd7da275c4eecc3091913e7496abf46cf4f72815e7babf64c916e4e (checked equal to EXCLUDED_FROM_GIT.md before this
  file). 5,013,512 `gaiadr4.gaia_source` rows from our ADQL (`G3_queries.adql`: parallax > 3.5, parallax_over_error > 5,
  parallax_error < 2, G not null, |b| > 10). Columns: positions, parallax, pm, their errors, pmra_pmdec_corr, G, BP-RP,
  RUWE, ipd_frac_multi_peak, RV and error, l, b. Its `non_single_star` column is a placeholder 0 (not fetched).
- **R1 (RAW, to fetch):** for every star in any RAW2 candidate pair (real or shifted sky), from ESA's TAP
  (`https://gea.esac.esa.int/tap-server/tap/sync`, anonymous, `gaiadr4.gaia_source`): source_id, parallax, pmra, pmdec
  (transport check against R0), and the correlations parallax_pmra_corr, parallax_pmdec_corr. ID lists of at most
  1,000 per query, one connection at a time. Expected size under 50 MB. Saved under `raw/esa_tap_cov/` (git-ignored),
  each response file kept with its query and UTC; a transport mismatch with R0 (any |difference| > 1e-9 relative in
  parallax or pm) stops the lane before any fit.
- **R2 (EXTERNAL flag, in hand):** `G5_superset_ids.npz` (sha256 8c8c62d4...), ids present in ESA's DR4 NSS tables.
  Used only as the NSS screen (primary ON, flip F9).
- Download rules: official archives only, data files only, `raw/` git-ignored, read with `python3 -I` from scripts in
  this folder. Stop and report to the opening session before any single file > 5 GB or > 20 GB in total. No personal
  details in queries or User-Agents (generic `python-tap-client`).

## 2. Pipeline (OURS unless marked)

### 2.1 Star list
Stars of R0 with G < 17, |b| > 15 deg, parallax > 4 mas (d < 250 pc), parallax / error >= 40 (flip F12: 20),
RUWE < 1.4 (flips F7: 1.2, F8: 2.0; NaN RUWE excluded), ipd_frac_multi_peak <= 2 (flip F13: no cut), not in R2
(flip F9: no NSS screen).

### 2.2 Distances, separations, velocities (the perspective-exact step)
- Common distance d = 1000 / w, w the inverse-variance mean of the two parallaxes (plus the zero-point sweep S4).
- s_proj = d x theta (theta the exact great-circle separation). y_proj = G M / (s_proj^2 a0), M = M1 + M2.
- **Relative sky velocity, exact in 3-D:** for star i with unit vector n_i and local basis (e_alpha, e_delta), its
  velocity v_i = 4.74047 d (pmra_i e_alpha,i + pmdec_i e_delta,i) + RV_sys n_i, both stars at the common d; RV_sys is
  the inverse-variance mean of the available RVs of the pair; with none, RV_sys = 0 and its uncertainty
  sigma_RVsys = 40 km/s (S11) enters as noise. Delta v = v_1 - v_2 projected on the plane normal to
  n_0 = (n_1 + n_2)/|n_1 + n_2|, in the (e_alpha, e_delta) basis at n_0. v~ = |Delta v_perp| / v_c,
  v_c = sqrt(G M / s_proj). The RV difference is not used (orbital RV lies along n_0 to first order).
- Flip F1 reproduces the registered builder: v_perp = 4.74047 |Delta mu| d, no correction.

### 2.3 Masses (EXTERNAL, kept)
M_i = Banik+2024 eq. 6 cubic inverse at M_G = G - 5 log10(d/10) (the registered `mass_of_MG`, re-implemented
identically), no extinction. Total-mass cut 0.464 < M < 4.31 Msun (registered B5). Swept: S1 slope
M -> M (M / 0.8 Msun)^beta, beta = -0.15 / +0.15; overall scale is left to kappa.

### 2.4 Per-pair noise (OURS)
2x2 covariance of Delta v_perp from both stars' pm errors and pmra_pmdec_corr (times the inflation S3, primary 1.0),
plus the distance term (Delta v_perp scaled by sigma_d / d, from the parallax errors and parallax-pm correlations of R1),
plus, for pairs without RV, sigma_RVsys x |n_1 - n_2| along the separation direction. Flip F2 replaces it by the
registered G-table error model.

### 2.5 Pair search and isolation (OURS)
- Candidate edge: theta corresponding to s_proj < 50 kAU at the brighter star's parallax; |w1 - w2| < 3 sigma_dw;
  v~ < 6 + 3 sigma_v~ (with v~ from 2.2 and M from 2.3).
- A star in more than one candidate edge removes all its edges (resolved triples and denser groups).
- Cluster rule: a pair is dropped if 3 or more other R0 stars lie within 3 pc projected of the brighter star with
  |w - w_pair| < 3 sigma + depth term (3 pc in parallax) and tangential-velocity difference < 3 km/s.
- Domain: **G2 sample** 2 <= s_proj < 30 kAU; **P1 (the passing row)** 1 <= s_proj < 2 kAU.

### 2.6 Chance alignments (OURS)
Eight shifted skies: one copy of the star list moved 0.5 deg along position angles 0, 45, ..., 315 deg (RA step
scaled by cos dec), each matched against the unshifted list with the identical candidate-edge test of 2.5 (geometry
from the shifted position; the isolation step is not applied to shifted pairs, disclosed). Expected chance counts
c_jk per (log y, v~) cell = mean over the eight. Subtracted inside the likelihood, never as a per-pair cut. Flip F4:
chance term off.

### 2.7 The model of v~ (OURS, with the swept population ranges)
For each selected pair i, K = 64 mock realisations at its own s_proj, M1, M2, d, covariance and RV status:
- **Outer orbit:** unit orbits (a = 1) with f(e) proportional to e^alpha, uniform mean anomaly, isotropic
  orientation; conditioned on s_proj by weights rho^(lambda - 1), rho = s_unit / a (exact for dN/da proportional to
  a^-lambda); v~_orb = v_unit sqrt(rho), r/s = r_unit / rho. **lambda** = maximum-likelihood power-law slope of the
  selected G2 pairs with v~ < 1.5 on [2, 30) kAU (S5: +-0.3). **alpha** profiled on {0, 0.5, 1.0, 1.5, 2.0} (flip F5:
  alpha = 1 fixed).
- **Boost (the framework's declared shape, D5/D6):** gamma(y_true) = 1 + (gamma_inf - 1) yE / (yE + y_true),
  y_true = y_proj x mfac x (s/r)^2, yE = the registered y_extN(a0) at g_ext 1.9 a0 (canonical and alt). The boost
  multiplies the true orbital velocity.
- **Hidden companions (fraction f_trip, FITTED in [0, 1]):** host = star 1 or 2 with probability 1/2;
  q_in ~ U(0.1, 1); log10 P_in [d] ~ N(5.03, 2.28) (Raghavan+2010, EXTERNAL; S6 mean 4.0 / 6.0; S7 width 1.5),
  truncated to P_in > 1 d and a_in < r_3D / 3; circular inner orbit, isotropic orientation, uniform phase.
  Host true mass M_h = M_phot,h / (1 + q^4)^(1/4); photocentre factor f_ph = q/(1+q) - q^4/(1+q^4); the measured
  photocentre velocity is the least-squares slope over T = 66 months (24 uniform epochs) of the projected photocentre
  orbit. Removed (pair not selected) if the projected inner separation exceeds theta_res = 0.7" (S8: 0.4" / 1.2"), or
  if the rms residual wobble after the linear fit exceeds eps_thr = c_R x 0.98 x 5.9 x sigma_parallax(host), with
  0.98 = sqrt(RUWE_cut^2 - 1) for RUWE 1.4 (0.66 for F7, 1.73 for F8) and c_R = 1 (S9: 0.5 / 2). Outer orbital
  velocity scaled by sqrt(mfac), mfac = M_true / M_phot.
- **Mass scatter** 5 % Gaussian on v_c (S2: 0 % / 10 %). **Noise** drawn from the pair's own covariance (2.4).
- Mocks with v~ >= 3 are dropped; data likewise.
- Flip F3: companions off (f_trip = 0). Flip F11: an unbound co-moving component (2-D Gaussian relative velocity,
  sigma_u = 1 km/s per axis) with its own fraction fitted.

### 2.8 Likelihood and estimator (OURS)
Cells: log10 y_proj bins of the registered EDGES (per footing) x v~ bins of width 0.1 on [0, 3) with linear
(cloud-in-cell) assignment. Expected count mu_jk = A_j P_jk(theta) + c_jk, A_j = max(N_j - C_j, 0), P normalised
per y-bin on v~ < 3, floor 1e-6. Poisson -2 ln L. Parameters: gamma_inf on 0.85-1.45 (step 0.01, parabolic refinement
at the minimum), kappa FREE in [0.85, 1.20] (multiplies the orbital term; flip F6: kappa fixed at kappa_P1), f_trip
profiled, alpha profiled on its grid. **gamma-hat** = profile minimum; **sigma_stat** = half-width of the
-2 Delta ln L <= 1 interval.

### 2.9 P1, the passing row (Carl's symmetry rule, 11-13)
P1 pairs (1-2 kAU, log y >= 1.3) are fitted with gamma_inf = 1 fixed (every reading, the law's included, gives
|gamma - 1| < 0.003 there) and kappa_P1 free (alpha, f_trip profiled). **P1 word: NEWTON-CONSISTENT** if
|kappa_P1 - 1| <= 3 sigma_P1 + 0.05 (0.05 = disclosed mass-scale allowance, 10 % in mass); else **P1 OFF**. Every
sweep and flip of sections 3-4 is run on P1 too.

## 3. Swept nuisances (set S; enter sigma_sys)
S1 mass slope beta +-0.15; S2 mass scatter 0 / 10 %; S3 error inflation 1.3; S4 parallax zero point -0.04 / +0.04 mas;
S5 lambda +-0.3; S6 inner-period mean 4.0 / 6.0; S7 inner-period width 1.5; S8 theta_res 0.4" / 1.2"; S9 wobble
threshold factor 0.5 / 2; S11 sigma_RVsys 20 / 60 km/s.
**sigma_sys** = sqrt(sum over S of (half-range of gamma-hat over that nuisance's values including the primary)^2).
**sigma_b** = sqrt(sigma_stat^2 + sigma_sys^2).

## 4. Flipped assumptions (set F; not in sigma_sys; each read with the primary sigma_b)
F1 perspective correction off (registered); F2 G-table errors (registered); F3 companions off (registered); F4 chance
term off; F5 alpha = 1 fixed (registered thermal); F6 kappa fixed at kappa_P1; F7 RUWE < 1.2 (mirrored in mocks);
F8 RUWE < 2.0 (mirrored); F9 NSS screen off (not mirrored); F10 registered RV screen on (not mirrored); F11 unbound
co-moving component on; F12 parallax S/N >= 20; F13 no ipd cut; **F14 the registered 7,416 pairs** (matched by
source_id, through every RAW2 step from 2.2 on; isolates selection from estimator).

## 5. Label (same lines as PRX1 section 2 / `dr4_outcome_map.py`, k = 3; anchors 1.1614 canonical, 1.1917 alt)
LAW_FIRST_EXCLUDED if anchor - gamma-hat >= 3 sigma_b; SCREENED_EXCLUDED if gamma-hat - 1 >= 3 sigma_b; BOTH_EXCLUDED
if both; UNDECIDED otherwise; NO VERDICT (guard) if gamma-hat > 1.23 or gamma-hat <= 1 - 3 sigma_b.

## 6. Controls (built from the SAME selected pairs: their s, M, d, covariances, RV status; chance pairs resampled
from the shifted-sky lists in the expected numbers; a seed different from the fit's templates)
- **K1** planted Newton, alpha 1.2, f_trip 0.25: |gamma-hat - 1| <= max(3 sigma_stat, 0.02).
- **K2** planted Arm A at the footing's anchor (1.1614 / 1.1917), alpha 1.2, f_trip 0.25: |gamma-hat - anchor| <=
  max(3 sigma_stat, 0.02).
- **K3** planted Newton, alpha 1.8, f_trip 0.5: same line (failure is a printed flag, not a gate).
- **K4** planted Newton, no companions, no chance pairs: same line.
- **K5** P1 planted kappa 1: |kappa_P1 - 1| <= max(3 sigma, 0.02).
- **MUTATE** K1's mock fitted with companions off (F3): must read gamma-hat - 1 >= 3 sigma_stat ("bites"). If it does
  not bite, the word stands with the flag "companion term has no bite at f_trip 0.25".
- **Lean:** `RAW2.lean` re-derives each footing's label by `decide` from x1e-4 integer twins; `RAW2_MUTATE.lean`
  claims the next label code and must fail (exit 1).
- A footing whose K1, K2, K4 or K5 fails reads **NOT EVALUABLE (Kx)**.

## 7. Words (per footing)
- **RAW2 label** (section 5), information only.
- **G2:** FAILS, unchanged (form B predicts Newton; the line is Arm A's band; a DR4 build cannot be D15). Printed
  beside: RAW2's label, and whether it is the data side of G2-R (LAW_FIRST_EXCLUDED).
- **G15:** CANNOT BE DECIDED WITH DATA IN HAND, unchanged (registered label frozen). RAW2's label printed beside.
- **Per assumption (S and F):** gamma-hat, the label at the primary sigma_b, **MOVES THE WORD** if it differs from the
  primary label; for every mover, the P1 word under the same change: **CREDIBLE** if P1 stays NEWTON-CONSISTENT,
  **NOT CREDIBLE** otherwise.
- **Anchor check (information):** kappa-hat (G2) against kappa_P1 within 3 combined sigma: ANCHOR AGREES / ANCHOR
  DISAGREES.

## 8. Run rules
One real read per footing (the primary fit and its S/F runs are that read, run once). Footings never pooled. At most
4 worker processes, `nice -n 10`, every fit checkpointed to its own json (a rerun skips finished fits; SIGTERM saves
and exits). Any change after the first real number is a departure in `DEPARTURES.md` with its reason; the frozen
primary stays the word. Commit with explicit paths only; no home paths or usernames in committed files (grep before
each push).
