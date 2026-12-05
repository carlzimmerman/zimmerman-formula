# DR4FM1 inventory: the pairs on disk, their columns, and which velocities earlier lanes have already seen

**POST HOC (earlier lanes saw these velocities). Information only.** The registered Gaia DR4 wide-binary label stays
UNDECIDED on both footings whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

Written before the criteria. No velocity was formed for it: `fm1_inventory.py` builds the configuration of every pair with
the data's relative proper motions set to zero (they do not enter separation, distance or the catalogue masses) and counts
pairs (`fm1_inventory.json`). Paths are relative to the repository root.

## 1. The samples (the same two every recent per-pair lane used)

| sample | file | pairs | distance | used by |
|---|---|---|---|---|
| U | `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (git-ignored scratch; DR4SX1's sample U, sha256 d33195d2...) with star columns from `real_research/data/widebinaries/dr4_extract/stage_A.npz` | 23,524 | 8.9-250.0 pc | DR4SX1, DR4EC1, DR4JM1, DR4ML1, DR4TD1, DR4PG1, DR4PG2 |
| V | `_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv` (sha256 f1e214a6aaa8221a...) with star columns from `real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/stage_A.npz` | 27,418 | 250.0-500.0 pc | DR4UX1, DR4ML1, DR4FA1/FA2, DR4TD1, DR4PG1, DR4PG2 |

Both are read through DR4PZ1's loader (`closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/pz1_scan.py`,
`load_sample`), as DR4FA2 / DR4TD1 / DR4PG1 do. Neither carries cut 12 (NSS screen) or cut 15 (vtilde-error cut) below
1.5 kAU (DR4SX1 RESULT.md, "Cuts not applied").

## 2. Counts (no velocity; before the vtilde < 6 cap, which needs the velocity and is applied in the statistics)

| | U (< 250 pc) | V (250-500 pc) | U + V |
|---|---|---|---|
| Newtonian window 0.3-2 kAU | 14,899 | 10,944 | 25,843 |
| of which TRAINING half (frozen split, criteria section 3) | 7,298 | 5,447 | 12,745 |
| of which HELD-OUT half | 7,601 | 5,497 | 13,098 |
| wide 2-30 kAU | 8,409 | 15,360 | 23,769 |
| 30-100 kAU (not used) | 216 | 1,114 | 1,330 |

Newtonian window by distance slice: U 0-150 pc 6,318, 150-250 pc 8,581; V 250-350 pc 6,131, 350-500 pc 4,813.
By separation (0.3-0.5 / 0.5-0.75 / 0.75-1 / 1-1.5 / 1.5-2 kAU): U 3,221 / 3,509 / 2,628 / 3,465 / 2,076; V 472 / 1,596 /
1,986 / 3,858 / 3,032.
By pair RUWE (ruwe_max; bins < 1.0127, 1.0127-1.0386, 1.0386-1.15, >= 1.15): U 3,216 / 3,812 / 6,030 / 1,841; V 2,462 /
2,576 / 4,109 / 1,797.
By angular separation (< 2.5, 2.5-4, >= 4 arcsec): U 1,478 / 3,349 / 10,072; V 2,910 / 4,419 / 3,615.
Wide by separation (2-3 / 3-5 / 5-7 / 7-10 / 10-15 / 15-20 / 20-30 kAU): U 2,440 / 2,377 / 1,156 / 938 / 775 / 399 / 324;
V 4,133 / 4,219 / 2,148 / 1,855 / 1,450 / 785 / 770.
Absolute G of the fainter star, equal-count tercile edges over the U + V window pairs: 7.99, 9.58 mag.

## 3. Columns available per star and per pair

- Per star (stage_A + DR4PZ1 loader): parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,
  parallax_pmra_corr and parallax_pmdec_corr (only where the 2-30 kAU correlation cache has them; 0 elsewhere, as DR4SX1),
  phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, radial_velocity, l, b; A_V (SFD98) in the extract folder.
- Per pair (catalogue): sep_kAU, catalogue masses, d_pc, theta_arcsec, pa_deg, R_chance, ruwe_max, n_rv; U also
  in_registered, g5_covered, cut12_flag; V also R_new. The catalogue's v_perp_kms column is a velocity and is not read here.
- **Multiplicity flags.** The NSS membership (cut12_flag) exists only for U's G5-covered pairs (1.5-30 kAU); in the
  Newtonian window it covers only 1.5-2 kAU of U. The forward model has no prediction for ipd_frac_multi_peak > 0 (it models
  only the veto at > 2). So "the share of pairs with multiplicity flags" cannot be compared model-to-data in the window:
  it is printed as information only (window pairs with max ipd_frac_multi_peak > 0: U 15.8 %, V 24.0 %), not fitted.

## 4. Which velocities earlier lanes have already looked at (this lane is POST HOC with respect to all of them)

- U, 0.3-100 kAU: DR4SX1 (binned r_b; close excess +0.0377 +- 0.0063, `closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md:16`),
  DR4EC1 (angles, alpha), DR4JM1 (per-pair joint fit, `closure_2026_12_03/DR4JM1_joint_boost_companion_model/RESULT.md:39`),
  DR4ML1 (close-pair mass scale), DR4OF1, DR4SR1, DR4CP1.
- V and U + V, 0.3-30 kAU: DR4UX1, DR4UX2, DR4ML1, DR4FA1 / DR4FA2 (near-far difference), DR4TD1 (distance trend with
  companions), DR4TD2, DR4PG1 (per-pair likelihood; goodness of fit about 1e-131, `closure_2026_12_04/DR4PG1_most_precise_gamma/RESULT.md:16,22`).
- DR4PG2 made no data run. DR4PG3 is running (its work files not read here).
- Hence: every velocity of both halves of the Newtonian window and of every wide pair has been seen in aggregate by earlier
  lanes. The training / held-out split below is new, and the held-out half's velocities are not looked at by this lane
  until its validation step, but the split protects only against this lane's own tuning, not against what the record
  already knows (for example the close-pair width and the flat ~4 % velocity scale of DR4JM1).

## 5. Record numbers this lane leans on (priors and diagnostics; quoted, not recomputed)

- DR4TR1 companion population: central sf 1.0, muP 5.03, sdP 2.28, flat q (gq 0), inner e uniform on [0, 0.9]; brackets
  sf 0.75-1.5, muP 4.6-5.4, gq -0.5..+0.5 (`closure_2026_12_03/DR4TR1_hidden_triples_forward_model/tr1_core.py:22-24`);
  corners HI (sf 1.5, muP 4.6, gq -0.5, e < 0.5) and LO (sf 0.75, muP 5.4, gq +0.5, thermal) (`tr1_corners.json`).
- Mass scale: DR4 SB2 dynamical masses / chain masses r = 0.958 +- 0.010, evaluable bins 56 % of the weight
  (`closure_2026_12_02/BMS1_binary_mass_scale_and_veto/RESULT.md:9-10`); 61.5 % of pairs extrapolated beyond the last bin
  (`closure_2026_12_03/WMC1_wide_binary_mass_calibration/RESULT.md:39-40`).
- Parallax zero point: shift that brings DR4 onto DR3 +0.0362 mas (U) / +0.0357 (V); allowed range -0.0045 to +0.0764 mas
  (`closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/RESULT.md:25-27,31-32`).
- Eccentricity law: alpha = 1.39 +- 0.06 (0.3-2 kAU), p(e) ~ e^alpha, thermal alpha = 1
  (`closure_2026_12_03/DR4EC1_eccentricity_law_from_angles/RESULT.md:20-22`); its quoted error at low alpha is about 30 %
  too small (`:16-18`).
- Proper-motion error scale: x 1.3 scanned (`closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md:125`).
- Close resolved pairs: velocity scale 1.070 +- 0.013 against the thermal model
  (`closure_2026_12_02/RPC1_resolved_pair_newtonian_control/RESULT.md:7`).
- DR4JM1: flat scale k = 1.038 +- 0.005 needed with companions; close-pair q75/q25 2.8 sigma above its model
  (`closure_2026_12_03/DR4JM1_joint_boost_companion_model/RESULT.md:39,60`).
- DR4TD1 / DR4TR1: the forward model misses the close pairs through the RUWE a close partner's light adds and a detection
  that depends too strongly on distance (`closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/RESULT.md:27-43`).
- a0: canonical 9.3603e-11, alt 1.1312e-10 m/s^2 (the record's library `wbp` carries 9.36e-11 / 1.13e-10; this lane's
  TP6 and declared-shape templates use the five-figure values, the bare law uses the library's `B_M1` as every earlier lane).

## 6. Compute and resources measured for the inventory

Configuration build of both samples: 4 s wall, peak resident 0.93 GB (one process). Free disk at the start: 158.6 GB
(decimal). System memory free at the start of the lane: 33-35 %; 21 % at the inventory run (other lanes).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
