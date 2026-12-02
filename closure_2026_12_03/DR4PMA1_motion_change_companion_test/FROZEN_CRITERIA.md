# DR4PMA1 frozen criteria: does the DR4 wide-binary excess follow the change of proper motion between Gaia DR3 and DR4?

POST HOC, INFORMATION ONLY. Statistical errors only. No registered label changes (the registered label stays UNDECIDED on both
footings; registered gamma-hat 1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt). Nothing in this lane may say the data confirm,
support or rule out a theory of gravity. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Committed ALONE, before any statistic that involves the wide-binary excess (r_b, gamma, vtilde) is computed on any S split.
Already computed before this file, and reported in `pma1_build.out` / `pma1_sensitivity.out` (none involves the excess): the
star match (step 1), the detector (step 2), its validation numbers (step 3), its sensitivity range (step 7), and the S
distribution of the catalogue's stars (both-quiet fraction 0.391, S_pair terciles 1.094 / 1.580, 170 pairs with S_pair > 3).
The validation thresholds below were therefore written after seeing the validation numbers; that is stated, not hidden.

## Step 1: match (done; definitions)

- DR4 reference epoch J2017.5 (data model `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/datamodel/gdr4_doc_index.html`);
  DR3 reference epoch J2016.0 (Gaia DR3 documentation; used in the record at `closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md`
  item I3). dt = 1.5 yr.
- Match = same source_id, verified by the DR3 position propagated with the DR3 motion to J2017.5 within 50 mas of the DR4 position
  and |G4 - G3| < 0.3. DR4 stars whose identifier is absent from the DR3 extract are matched by the same propagated-position test
  against the DR3 stars not already matched, unique both ways; false-match rate from the same query moved 30 arcsec north.
- Result: 3,730,659 verified by id; 99,995 by position (offset control 0 false matches); catalogue 14,832 of 14,832 stars matched
  (14,717 by id, 115 by position, identifier changed), all 7,416 pairs.

## Step 2: detector (frozen)

- d_mu = mu_DR4 - mu_DR3 (pmra, pmdec), DR3 motion corrected for perspective acceleration over dt where an RV exists (median
  0.01 uas/yr; negligible). A frame term is removed: the median d_mu per (G bin of 0.2 mag x HEALPix nside-4 cell), cells with
  >= 30 stars, else per G bin.
- chi2 = d_mu^T C3^-1 d_mu with C3 the DR3 2x2 proper-motion covariance; k = median(chi2) / (2 ln 2) in each (G bin 0.2 mag x
  bp_rp bin {<0.8, 0.8-1.2, 1.2-1.8, 1.8-2.5, >=2.5, no colour}) cell with >= 200 stars (else the G bin), computed on all
  3.83 million matched stars of the extract; S = sqrt(chi2 / k). For pure noise S follows a chi distribution with 2 degrees of
  freedom: median 1.1774, P(S > 3) = 0.011. Field median S (frozen threshold for "quiet") = 1.1774.
- Physical size per star: dv = 4.74047 |d_mu| / parallax (km/s); per pair dv_max beside v_circ = sqrt(G M_tot / s).
- Per pair: S_pair = max(S1, S2). Variant (information): P_pair = max of each star's percentile of S among field stars (no nss_ids
  entry) of its own G bin.

## Step 3: validation rule (thresholds written after the numbers; see `pma1_build.out`)

PASS needs all three:
(a) stars in any DR4 `nss_ids` file: fraction S > 3 at least twice the G-matched field fraction and at least 5 sigma above it
    (measured 0.488 +- 0.007 vs 0.120). Also reported, not gating: the same against a G- and RUWE-matched field (0.411); DR3's
    non_single_star flag (0.689 vs 0.125); the NSS-off-rung components absent from the registered catalogue (0.051 vs 0.114
    G-matched, 0.041 G+RUWE-matched: NOT heavier; these stars passed the catalogue's RUWE cut and are mostly in tables whose
    solutions the detector does not see; this group, which the brief named, fails as a positive control and is reported so).
(b) in the field (no nss_ids entry) fraction S > 3 rises monotonically over the six frozen RUWE bins and over the six
    over-luminosity bins, top bin / bottom bin >= 2 in both (measured 0.0104 -> 0.549; 0.046 -> 0.226).
(c) after calibration the median S lies within +-5 % of 1.1774 in every G (1 mag), parallax and HEALPix nside-1 bin (measured
    1.150 to 1.222: within 4 %). The tail fraction P(S > 3) is NOT flat in G (0.20 at G 4-5, 0.036 at G 20) or parallax (0.085 to
    0.142): stated; the companion-detection reach is larger for bright and near stars. The magnitude twin T1 and the variant P_pair
    address this.
If the rule fails, every word below is NO POWER.

## Step 4: the test (frozen)

Estimator: DP8's registered binned r_b (`dp8.sepbins_data`) on each sub-sample; Newton + noise prediction = mean over R = 64
mocks of DR4NZ1's machinery (catalogue's own pairs, each star's real covariance; imported through DR4HC1's `mock_obs` /
`rb_fast` unchanged). Excess of a group = weighted mean r_b over the seven bins (weights 1 / sigma_b^2 of the data) minus the same
weighted mean of the prediction; error = data error (+) MC error. DD(A, B) = excess_A - excess_B, error in quadrature. gamma per
footing through `nz.gfit` (frozen pipeline fit, bootstrap seed 1), against the mean of the mocks' gamma on the same group; error =
sigma_fit (+) mock SD / sqrt(R).

Groups, in the whole catalogue (frozen): Q = both components S < 1.1774; NQ = not Q; T1 / T2 / T3 = terciles of S_pair; X3 =
S_pair > 3; B3 = S_pair <= 3. Inside the cleanest RUWE third (RUWE_max <= HC1's edge 1.0127) and inside the low-mass half (M_tot <
1.2535 Msun): the same groups, with terciles recomputed inside the sub-sample. Variant (information): terciles of P_pair.

## Step 6: words (frozen; r_b word footing-free; gamma word per footing)

Main contrast: T3 vs T1 (top minus bottom S tercile), and Q against Newton + noise, in the whole catalogue.
- `EXCESS FOLLOWS THE MOTION CHANGE`: DD(T3, T1) >= 3 sigma AND |excess(Q)| <= 2 sigma.
- `EXCESS INDEPENDENT OF THE MOTION CHANGE`: |DD(T3, T1)| < 1.5 sigma AND excess(Q) >= 2 sigma AND validation PASS.
- `MIXED` otherwise, with the numbers.
- `NO POWER` if validation fails.
The r_b word is the lane's word; the same rule on gamma (data minus Newton + noise, per footing) gives one word per footing.
Inside the RUWE-clean third and the low-mass half the same rule gives information words.

What each reading predicts (written before step 4): unseen companions INSIDE THE DETECTOR'S WINDOW (below) predict the excess
concentrated in high-S pairs and small or absent in Q; a law of gravity acting on the pair predicts the same excess in Q and NQ and
in every tercile. Companions OUTSIDE the window (periods of centuries and longer, which add a nearly constant velocity over both
spans) predict NO dependence on S either; so `EXCESS INDEPENDENT` speaks only about companions inside the window, never about
long-period ones.

## Step 7: the detector's window (computed before step 4, `pma1_sensitivity.out`)

Calibrated per-axis 1-sigma of the motion change for the catalogue's stars: 0.030 km/s median (0.016 to 0.062, 10th to 90th pct);
S = 3 needs about 0.09 km/s. Dark companion, circular orbit, around the median star (0.55 Msun), median over phase and
orientation: seen for P about 3 to 100 yr at stellar masses (0.1 Msun: P <~ 80 yr; 0.23 Msun at 130 yr; 0.5 Msun at 200 yr) and
down to 0.007 to 0.03 Msun for P 5 to 30 yr; blind below about 2 yr (averaged) and above a few centuries. A companion that adds
0.14 km/s of reflex speed (0.1 km/s per axis, DR4HC1 H8's best setting) is NOT seen at any period; one adding 0.28 km/s is seen
only for P 5 to 20 yr (companion mass 0.01 to 0.02 Msun). Stellar companions that add 0.1 to 0.3 km/s have P of 10^3 to 10^4 yr
and are invisible to S.

## Twins and checks (frozen)

- K1: the registered seven r_b reproduced to 4 decimals on the whole catalogue; K2: every catalogue star matched; K3: DR4HC1's
  identity checks re-run (mock identity, fast r_b identity).
- T1: S_pair shuffled among pairs within bins of the fainter star's G (0.5 mag), 20 seeds (11-30); PASS if at most 3 of 20 |DD(T3,
  T1)| exceed 2 sigma and the mean shuffled DD is within 1 sigma / sqrt(20) x 3 of zero.
- T2: in each Newton + noise mock add a Gaussian velocity of 0.2 km/s per axis to the pairs in T3; PASS if the T1 group's r_b
  shift is exactly 0, the T3 group's shift equals the planted DD to MC precision, and the planted DD >= 3 sigma of the data DD.

## Step 5 (information, frozen definitions)

Relative proper motion of each pair from DR3 (same distance d, masses, separation): v_perp3 = v_perp4 x |d_mu_rel,DR3| /
|d_mu_rel,DR4| (K5 check: 4.74047 |d_mu_rel,DR4| d / 1000 reproduces the catalogue's v_perp to 1e-3 relative in >= 99 % of pairs).
Pair change score Q_pair = |delta_rel| / sqrt(calibrated variance), delta_rel = d_mu1 - d_mu2 (frame term cancels to first order),
variance = k1 C3_1 + k2 C3_2, Q_pair = sqrt(chi2) with no further scaling (noise alone: median 1.1774, P(Q > 3) = 0.011); its distribution; r_b and gamma from DR3
motions against a Newton + noise mock with DR3 proper-motion covariances; DD between Q_pair terciles.

## Limits

Memory < 20 GB; at most 3 fit processes at nice 10. No network. Nothing pushed.
