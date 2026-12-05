# KESC1 INVENTORY: what the record already holds on measuring kappa at kiloparsec scales in the Milky Way system

2026-12-05. FORECAST AND FEASIBILITY lane. No new data, no fetch, no download, no fit to any data not already scored by
the record. Written before the criteria and before any number of this lane. kappa = 1/2 and 5.41 FITTED; footings never
pooled; Rule 6 and P9 stay ADOPTED. Adopts nothing.

The request (owner, pasting outside advice): kappa in a0 = kappa c sqrt(G rho) can only be measured; with everything
below L* = 25 pc screened, it has to be measured on kiloparsec scales; three Gaia DR4 routes are proposed: (1) the Milky
Way's outer rotation curve at 15-30 kpc; (2) the LMC's disc rotation curve, called "a clean, Milky-Way-independent
measurement"; (3) the Milky Way escape-speed curve from high-velocity halo stars.

## 1. kappa as already measured

- Galaxies, three routes combined: `campaign_fresh_gravity/CFG493_kappa_combined/README.md:8` "Canonical footing (ρ_Λ):
  **κ = 0.417 ± 0.095**." and `:28` (alt) "0.345 ± 0.078".
- Systematics floor: `:15` "the shared systematics alone still leave **0.0385 dex (9.3%)**".
- Kernel: `:18` "Switching ν_mono to the quadrature form moves every route by +0.06 to +0.09 dex (κ_Λ 0.417 → 0.489).
  That is more than the whole ½ vs 1/√π gap (0.052 dex)."
- Named rivals (CFG493 `cfg493_kappa_combined.py:42-44`): 1/2, 1/sqrt(pi), 0.6, cH0/2pi (Milgrom) and, canonical only,
  cH_Lambda/2pi. In kappa units (from that script's constants, H0 67.4, Omega_Lambda 0.685): canonical 1/sqrt(pi) 0.5642,
  0.6, Milgrom 0.5567, cH_Lambda/2pi 0.4607; alt 1/sqrt(pi) 0.5642, 0.6, Milgrom 0.4607 (computed in this lane's code
  from the same constants; printed in the outputs).

## 2. Route (1): the Milky Way curve. Already DONE (cite as KDR4)

- `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/ID_NOTE.md`: "**Cite this lane as KDR4**".
- `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_frozen.out:5` "[canonical] B1_s1 kappa_best 0.5800 ... 68%
  [0.4975, 0.6775]"; `:12` "[alt] B1_s1 kappa_best 0.4825 ... 68% [0.4125, 0.5600]".
- `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md:21-23` "across the registered +-10.5 % census, kappa_best
  moves from 0.545 to 0.630 (canonical) and 0.450 to 0.520 (alt). The curve's own 68 % width at fixed stellar mass is
  about +-0.09." / "So DR4's Milky Way curve cannot tell kappa = 0.50 from 0.55 on either footing."
- Model (`kdr4_scan.py`): CFG553's RM-v form B curve (CFG532 machinery, nu_mono, no external field), a0 = A0[footing] x
  kappa / 0.5; MWB1's covariance diag(sigma_stat^2 + (0.02 M)^2) + (0.03 V)(0.03 V)^T; census stellar mass 5.43 +- 0.57
  x 10^10. This lane imports `kdr4_scan.py` read-only.
- Note: KDR4's RESULT.md:4 and FROZEN_CRITERIA.md:6 print "0.551 +- 0.043" as "record". That is a superseded figure; this
  lane does not quote it as the record's kappa.
- Kernel census: `closure_2026_12_04/MWK1_kernel_census_and_milky_way_regrade/RESULT.md:27` every Milky Way row,
  KDR4 included, used **nu_mono**; with form B's own nu_simple, `:53-54` KDR4's B1_s1 kappa_best moves 0.580 -> 0.5925
  (canonical) and 0.4825 -> 0.4900 (alt). This lane keeps KDR4's nu_mono and carries that shift as a kernel term.
- Distance scale: `closure_2026_12_03/MWD1_milky_way_decision_design/RESULT.md:57-61` "The distance scale beyond about 13
  kpc is not settled. ... 4 % at 13-14 kpc, 10 % at 17-18 kpc, 20 % at 20-21 kpc and 23 % at 21-22 kpc."
  `closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/RESULT.md:28-31` the Cepheid gate D1 fails on DR4 ("the DR4
  parallaxes sit 0.044 mas below DR3's"); `:34` "the 19.5-35 kpc bin hit the dispersion bound and is NOT MEASURED".
- Lanes beneath: `closure_2026_11_24/MWB1_milky_way_dr4_scorer/` (scorer and covariance), `closure_2026_11_28/
  LFL1_like_for_like_milky_way/` (form B against the predicted halo, prediction against prediction), the frozen
  release-day curve `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`
  (READ ONLY; 39 bins, 5-27 kpc).

## 3. The external field (owner's reading)

- `campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md:8` "Actual-field reading"; `:14` e_N
  "**0.000160 (canonical) and 0.000110 (alt)**"; `:21-22` "The field takes over near 790 kpc (canonical) / 870 kpc (alt).
  Inside 300 kpc the Milky Way line is the no-field line: 5.69 / 6.22 at 80 kpc, 13.7 / 15.0 at 200 kpc".
- `closure_2026_11_12/EFC1_external_field_convention/efc1.py:17-20` the hot-gas profiles (MB15: 4.3e10 Msun at 250 kpc,
  enclosed mass ~ r^1.5); `:169-173` takeover radius sqrt(G M_b / (e_N a0)) and saturation mass (nu(e) + e nu'(e)/3) M_b;
  census total 6.6814e10 Msun.

## 4. Route (3): escape speed, in the record

- `closure_2026_11_12/DPR1_distinctive_predictions/RESULT.md:56` row 14: "490 / 507 km/s from 30 kpc to infinity" against
  451 (the predicted halo, R1); "NO DATED DATA; depends on the escape convention (to 460 kpc: 408 / 427 against 401);
  DR3-era measurements exist". Model there (`dpr1_candidates.py:116-118`): a point-mass law line with census baryons,
  capped where the mass reaches 60.49 M_b; conventions to 300, 460 kpc and infinity (`:137`).
- `closure_2026_11_12/LIT1_milky_way_prior_art/RESULT.md:63-65` (PROVISIONAL, web reads of that lane) "Escape speed:
  Famaey et al. 2007 and Wu et al. 2008 (local 544 km/s, LMC bound), Banik and Zhao 2018 (8 to 50 kpc, Williams et al.
  2017 data; model 521 km/s locally)"; `:116` Famaey et al. 2007 "v_esc 550 km/s"; `:71` Banik and Zhao 2018 corona
  "prefer about 2e10 or none (escape speed)". LIT1 quotes no measurement error for any escape speed; this lane therefore
  uses the 3 / 5 / 10 % grid the request names and quotes no published error.

## 5. Route (2): the LMC, in the record

- Reflex and mass, not the internal curve: `closure_2026_11_12/RFX1_lmc_reflex_momentum_bound/RESULT.md:68` "K1 r_GC
  49.0820 kpc, speed 320.085 km/s"; `FROZEN_CRITERIA.md:38-39` LMC baryons "3.2e9 (stars 2.7e9 + HI 5e8 x 1.33
  helium ...)" (PROVISIONAL inventory). Row 34 of the scorecard: `closure_2026_12_05/HSG2_hosted_systems_independent_review/
  REVIEW.md:55` "row 34 | LMC reflex | EQUALS THE LAW (RFX1 FRAGILE)".
- `closure_2026_11_12/LMC1_lmc_pull_on_halo_stars/` (the LMC's pull on halo stars; no label as frozen) and
  `closure_2026_11_12/SAT1_satellite_directions/` (satellite directions beyond 150 kpc). Neither measures the LMC's
  internal rotation.
- `real_research/data/dsph/lvd_dwarf_mw.csv` (LVD) row "lmc": distance modulus 18.477 (Pietrzynski 2019), galactocentric
  distance 49.08 kpc (column read by position only, matching RFX1's K1). No rotation speed for the LMC anywhere in the
  record that I found; this lane uses textbook values, labelled TEXTBOOK (PROVISIONAL).
- The frame question an LMC curve meets:
  - `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:138-142` rule 6: "In a system
    slower than v*(z) the cold component is the law's own halo, unscaled, inside the third caustic"; `:264-267` "The
    clock's rest frame for systems inside a host is not fixed by an adopted statement. ... It is not adopted."
  - `closure_2026_12_04/KFR2_khronon_frame_independent_review/REVIEW.md:185-196` the recommended text ends: "Not decided: a
    captured core inside R_A, whether the clock shocks, and hosted systems with an extended halo of their own (satellite
    galaxies inside a host's R_3), which are NOT GRADED." R_A = 2GM/w^2.
  - `closure_2026_12_05/XF2_moving_disc_own_clock/RESULT.md:12-13` "**The words are NOT DECIDED (ARTEFACT) on both
    footings.**"; `:15-16` "The two low-gpar cells read **LOST** at every readout. These are M1e+08_w90 (gpar 0.09, both
    footings) ..."; `:25-27` "Inside about R_A the charge is retained ... It falls off beyond about 3 R_A" (information,
    not words). gpar = G M_b / (R_d w^2) (`XF2 FROZEN_CRITERIA.md:39`).
  - `closure_2026_12_05/HSG2_hosted_systems_independent_review/hsg2.py:35-41` R_3 from RGK1's grid
    (`closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz`); `hsg2.out:4` "KA1 MW R_3 at log M_b 10.825:
    99.49 / 99.45 kpc". The LMC (49 kpc) lies inside the Milky Way's R_3.
  - `closure_2026_12_05/FCG2_group_member_test_independent_review/REVIEW.md:150` lists row 34 (LMC) among items not
    recomputed there.

## 6. Star-level Gaia DR4 data on disk (listing only; contents not read beyond column headers)

- `../_external_data/mwd1_dr4/` (7.1 GB, `mwd1_dr4_chunk_NN.csv`; columns include parallax, proper motions,
  radial_velocity, logg, mh, distance_gspphot): MWD1's disc-giant sample for the rotation curve.
- `../_external_data/kzd1_dr4/` (236 MB): KZD1's vertical-force sample near the Sun.
- `../_external_data/sb1_dr4/` (99 MB; `sb1_pm_dr4.csv`) and `../_external_data/sb1_dr4_bulk/` (573 MB parquet of bulk
  astrometry): the SB1 curve's inputs.
- `real_research/data/mw_rc_eilers2019_table1.tsv`, `mw_rc_ou2024_table1.tsv`, `mw_halo_bird2022_jeans.txt`: published
  curves (not DR4).
- Not on disk: any LMC star-level DR4 sample (astrometry or epoch RVs of LMC members); any halo high-velocity-star sample
  selected for an escape-speed analysis; DR4 epoch radial velocities for such stars. `real_research/data/widebinaries/
  dr4ea1/` was not opened (house rule).
