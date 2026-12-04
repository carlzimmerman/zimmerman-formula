# MWK1 FROZEN CRITERIA: kernel census of form B's gate rows, and the Gaia DR4 Milky Way rows re-graded with form B's own law

**POST HOC, information only.** Every Milky Way number and word re-graded here was published before this lane began, and
was read while writing these criteria (published values only; no number with the simple kernel has been computed). The
sealed predictions (CFG553, sha256 f8bea44f...) and every registered or lane label stay exactly as they are; this lane
writes nothing outside its own folder and changes no word in any other file. The coordinating session and the owner
decide what is recorded. kappa = 1/2 and the share 5.41 are FITTED. Footings never pooled (canonical a0 = 9.36e-11,
alt 1.13e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.
Adopts nothing.

Record read at commit a8a66eeab0.

## 0. Kernels

- nu_simple(y) = 1/2 + sqrt(1/4 + 1/y): form B's law g^2 / (a0 + g) = g_N read pointwise
  (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md:24`).
- nu_mono(y) = 1 / (1 - exp(-sqrt y)): the galaxy (RAR) kernel. Defined for the Milky Way chain at
  `campaign_fresh_gravity/CFG514_directional_milky_way/cfg514_directional.py:91-93`
  (`def nu_mono(y): y = np.maximum(y, 1e-30); return 1.0 / (-np.expm1(-np.sqrt(y)))`).
- v3s W: W(u) = (a0^2/K)(-u/a0 - ln(1 - u/a0)), form B's action; isolated, spherical and at L* = 0 it reduces exactly to
  g^2/(a0 + g) = g_N, i.e. nu_simple.
- Twin kernel nu_10(y) = [(1 + sqrt(1 + 4 y^-10)) / 2]^(1/10), the n = 10 member of the family whose n = 1 member is
  nu_simple (mu_10(x) = x / (1 + x^10)^(1/10), as in KLP2's `klp2_calibrate.py:56`).

## 1. Census (stage 0, reading only)

Rows G0-G15 and the record's outside rows, from ARA3 `formB_full_gates/TABLE.md` and GTL1 `LEDGER.md`.

| row | kernel | where (file:line) |
|---|---|---|
| G0a, G0b, G7, G8a-c | none (derivations, structure) | - |
| G1 S3 quadrupole | v3s W (= nu_simple in the isolated spherical limit) | `covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini.py:91`; solver `c6_solver.py:3-5`; V3X `v3x_solver.py:26` imports it |
| G2 wide binaries, form B's number | v3s W, screened (gamma_v - 1 = 8.1e-6) | `c6_literal_cassini.py:239`, `c6_solver.py:42-45` |
| G2 registered band 1.1614-1.1814 / 1.1917-1.2267 | **nu_mono** (Arm A; not form B's prediction) | `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py:138-141` |
| G3 PPN, planets | v3s W; Mars / Saturn ratios kernel-free (hedgehog GM/L*^2) | `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py:39-40` |
| G4 c_T | none (principal part) | `w4_health_gw.py:97-99` (background only) |
| G5 lensing | none (Psi = Phi structural); A test nu_simple | `V3W/w3_lensing.py:62` |
| G6 globulars L* floor | v3s W in a0 units; nu_simple | `doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar.py:197`, `d10_solver.py:3` |
| G9 alpha1, alpha2 | none | `covariant_push_2026_10_22/C8_instantaneous/README.md:75` |
| G10a SPARC | nu_simple | `closure_2026_11_09/PD1_phantom_is_dust/pd1.py:26` |
| G10b FG1 tilt | nu_simple | `closure_2026_11_06/QX11_fg1_tilt_exact/qx11.py:54-55` |
| G10c LSB discs, HUDs | nu_simple | `closure_2026_11_19/UDP1_udg_population_host_field/udp1.py:38-41` (CDT1 uses it) |
| G10d X-ray ellipticals | nu_simple | `closure_2026_11_06/QX18_elliptical_gate/qx18.py:17` |
| G11a KiDS outer | nu_simple | `pd1.py:26-29`; `closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py:28` |
| G11b | none (carried NO POWER) | - |
| G11c KiDS isolated A | nu_simple | `rebuild_2026_10_22/F2_outer_lensing/f2_aqual.py:22-25` |
| **G12 Milky Way: CFG553 RM-v (MWB1, LFL1)** | **nu_mono** | `campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predict.py:122-124` (`self.Mc = RS * (RS * nu_mono(g / a0) * g) / G - mix.Menc`) |
| G12 beside: CFG553 RM-phi, PD (KZD1 bracket) | **nu_mono** | `campaign_fresh_gravity/CFG516_round_cold_energy/cfg516_mw.py:197` (build_PD), boundary `cfg514_directional.py:197` |
| G12 beside: KDR4 | **nu_mono** | `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py:53` |
| G12 beside: KZD1 | **nu_mono** (through CFG553's Pred) | `closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_predict.py:37-47` executes cfg553's head |
| G12 beside: DR4MJ1, MWD1 | **nu_mono** (through LFL1 / MWB1's sealed curves and KZD1's predictions) | `closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.py:84-95`; MWD1 `run/mwd1_run.py:408-411` |
| G13a cluster shear | nu_simple | `rebuild_2026_10_22/X30_sheet_cluster_profile/x30_sheet_cluster_profile.py:111` |
| G13b-d | none (carried words) | - |
| G14 CMB | none | `closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/csa1_cmb.py:54` |
| G15 DR4 label | none (gamma-hat fitted to data); the law-first anchor is the nu_mono band of G2 | `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py:27,79` |
| R21 | nu_simple | `closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_hm.py:85-86` |
| R36 DF2 / DF4 | nu_simple | `closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py:167-169` |
| RKZ K_z(1.1 kpc) | mu_simple AQUAL disc (= nu_simple) | `rebuild_2026_10_22/P4_v3_galaxy_tiles/p4_solver.py:235-238` |

So the rows computed with nu_mono for form B are the Milky Way rows only. G2's band (and G15's anchor) is nu_mono, but
it is Arm A's registered band, not form B's prediction; form B's G2 number is screened and Newtonian under any kernel.
G2 and G15 are therefore not re-graded here.

## 2. Rows re-graded (each on both footings, never pooled)

| id | source | published number(s) | published word |
|---|---|---|---|
| R-LFL1 | LFL1 on `release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` | chi2 form B 7.72 (s 1.025) / 7.01 (0.988); best halo 7.24; Delta -0.48 / +0.23; scalars P2_Vc_R0, P2_V20 | vector LEVEL, scalars LEVEL, both footings |
| R-MWB1 | MWB1 on the same file | P2_vector, P2_slope_15_22, P2_slope_15_27.5, P2_V20, P2_Vc_R0 | NOT DIAGNOSTIC on every row, both footings |
| R-G12 | ARA3 rule (FROZEN_CRITERIA.md:50 of ARA3) on R-LFL1, R-MWB1 | - | PASSES, both footings |
| R-KDR4 | KDR4 `kdr4_scan.py` on the same file | 68 % B1 envelope 0.4675-0.7350 (canonical), 0.3875-0.6075 (alt); B1_s1 best 0.580 / 0.4825 | kappa = 1/2 INSIDE the B1 envelope on both footings; so is 0.551 |
| R-KZD1 | KZD1 MW12 vector (9 cells) and scalars Kz11_R0, Sigma11_true, Sigma11_dark, rho_dark_slab; headline H | vector chi2 RM-v 3.0 / 2.9; Delta -0.5 / -0.4; form B brackets of the RESULT table | form B kill-only NO VERDICT, like for like LEVEL, every row both footings; H LEVEL (B vs LCDM) |
| R-MJ3, R-MJ4 | DR4MJ1 joints J3, J4 | J3 Delta +1.34..+1.88 / +3.05..+3.06; J4 -5.15..-5.58 / +0.34..+0.66 | LEVEL / LEVEL on both |
| R-MWD1 | MWD1 design B: LFL1 + MWB1 on `run/mwd1_dr4_mwb1.json`, its 19 FRAGILE files and the random-only file | Delta -0.43 / +1.62; gspphot bracket -11.24 (canonical) | NO VERDICT (DISTANCE SCALE); as computed LEVEL, FRAGILE (canonical) / not FRAGILE (alt) |

## 3. The swap rule

Same construction, same baryons (CFG553's census mixes B1 at its five s values), same grids, same data files, same
covariances, same scorer code (imported read-only; functions copied only where the kernel or the sealed table must be
passed in, each copy noting its source path and commit), same thresholds. Only the kernel function is replaced:
- CFG553's `Pred` RM-v phantom mass (cfg553 namespace `nu_mono`);
- for KZD1's bracket also RM-phi and PD, i.e. the QUMOND phantom source in CFG516's `build_PD` and its spherical boundary
  `phi_qumond_sph` (CFG516 and CFG514 namespace `nu_mono`);
- KDR4's `vc_rmv` (its module's `nu_mono`).
No pointwise swap: the disc construction is solved again in the new kernel. The swapped sealed-like table is a new file in
this lane (`mwk1_sealed_<kernel>.json`); the sealed file is never edited. The predicted halo, the NFW comparator and the
measurement files are kernel-free and are used unchanged.

Words are recomputed by the source lane's own rules: LFL1 (|Delta| >= 9 for a preference, p < 0.0027 for EXCLUDED, R0
robustness over MWB1's R0 set), MWB1 (its label rule and R0 robustness), KDR4 (Delta chi2 = 1 interval, envelope over
the five B1 mixes), KZD1 (its score() and headline rules), DR4MJ1 (word() over the four R0 values, J3 carries), MWD1
(gate prefix from G1' / G2', which are kernel-free pipeline gates and are carried as published; FRAGILE = any of the 19
bracket files gives a different LFL1 vector word), G12 (ARA3's rule).

Known limits stated in advance:
- KZD1: the full bootstrap covariance and the five robustness runs need the raw DR4 rows and KZD1's full pipeline. They
  are not re-run. The vector uses the covariance DR4MJ1 built from `kzd1_dr4.json` (diag stat^2 + sum of systematic
  outer products); scalars and H use the stored values and sigmas, which are exact. KZD1's robustness relabelling is
  carried from the published run, not repeated.
- DR4MJ1: the calibrated odds need the posterior-predictive mocks; they are not re-run. Only the Delta words (which carry
  the lane's word) and the raw ln BF are re-graded.
- MWD1: G1' and G2' are carried (G2' injects truths through the curve pipeline; it is a pipeline test, not re-run).

## 4. Calibration (stage 2, before any swap)

With nu_mono the lane's code must reproduce:
- C0: CFG553's sealed RM-v (and, for KZD1, RM-phi and PD) P2 V_c, P5 V_c and P1 K_z for every B1 mix and both footings,
  and RM-v's bands, to 1e-4 relative.
- C-row: each row's published numbers to the digits printed, or to 1e-4 relative: LFL1's chi2 and Delta (2 decimals),
  MWB1's labels, KDR4's kappa_best and envelope (4 decimals), KZD1's scalar d values and vector chi2 / Delta (as printed,
  1 decimal), DR4MJ1's J3 and J4 Deltas (2 decimals), MWD1's primary Deltas and the 19 FRAGILE Deltas (2 decimals).
A row that is not reproduced gets **NOT RE-GRADED (reason)** and is never swapped.

## 5. Twin (must bite)

The same runs with nu_10 in place of nu_simple. It bites if, for each re-graded form-B number that the swap moves (form
B's chi2, Delta, s_best, kappa_best and envelope edges, K_z and V_c bands), |shift(nu_10)| >= 3 |shift(nu_simple)|, and
the direction is the expected one: nu_10 < nu_mono at every y of the disc, so form B's V_c(R0) and K_z(R0, 1.1) fall and
KDR4's kappa_best rises. (nu_simple >= nu_mono for y > 0, so nu_simple should move them the other way, by little.)
A twin that does not bite is reported, and the affected row's swapped word is then printed with "(twin failed)".

## 6. Words

Per row and footing: **WORD HOLDS** / **WORD CHANGES (old -> new)** / **NOT RE-GRADED (reason)**.
For the record as a whole: **THE MILKY WAY ROWS HOLD WITH FORM B'S OWN LAW** if every re-graded word holds, else
**A WORD CHANGES (which)**. G12 is reported separately: whether its word (PASSES on both footings) holds with nu_simple.

## 7. Order and housekeeping

Criteria alone, then code, then calibration and twin, then the swaps, then RESULT.md. Departures only in an
append-only DEPARTURES.md, each saying which numbers had been seen. At most 2 processes, nice -n 15. Nothing written
outside this folder; nothing pushed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
