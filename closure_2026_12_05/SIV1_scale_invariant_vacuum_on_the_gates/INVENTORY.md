# SIV1 inventory: what the record holds on scale invariance, Weyl geometry, Maeder's SIV and an evolving a0

> **Information only.** A test of a published theory (the scale-invariant vacuum, SIV), not a proposal to replace the
> adopted one. Changes no row or gate word; adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
> and P9 stay ADOPTED.

Read at origin commit cbed0ff69e (HEAD when the lane started). Lines are `path:line`.

## A. Formula-level SIV entries (the only graded ones)

| path:line | what it says |
|---|---|
| `why_4_puzzle/W4_19_literature_addendum/README.md:15` | row L2: Maeder 2023, a0 = ((1 - Omega_m)^2 / 4) n c H0, n = 1; kappa = Omega_L^(3/2) sqrt(pi/6) = 0.410; class "free (Omega-dependent; a0 evolves)" |
| `why_4_puzzle/W4_19_literature_addendum/README.md:25` | "the only entry inside the window"; not a constant kappa, a0 changes over time |
| `why_4_puzzle/W4_19_literature_addendum/FROZEN_CRITERIA.md:19` | source pin: arXiv 2302.06206 (MNRAS 520, 1447) eq. 80, with "n ~ 1 for Omega_m 0.2-0.3" |
| `why_4_puzzle/W4_19_literature_addendum/w4_19.py:37` | the tabulated 0.410 uses Omega_L = 0.685 (MUTATE 0.70) |
| `why_4_puzzle/W4_19_literature_addendum/w4_19.py:48-51` | kappa computed against rho_Lambda (the canonical footing's density) |
| `campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_ATTEMPTS_LEDGER.md:752` | K739 = W4-19/L2, FREE, kappa 0.410 today, Omega-dependent |
| `campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_ATTEMPTS_LEDGER.md:491` | K755: a classical two-scalar scale-invariant vacuum (not Maeder's), TRADE: modulus and response map unfixed |
| `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/lookups/lit_L3_kernel_constraints.md:136` | Maeder 2017 (1710.11425) defines no a0; outward term with (rho_c / rho)^(1/2) (its eqs. 26-30); later a0 "not read at source" |
| `closure_2026_12_03/ARA1_arm_a_relativistic_inventory/lookups/lit_L3_kernel_constraints.md:193-194` | pages read then: 1710.11425 full HTML (first 100k characters), 1804.04484 abstract |

## B. Weyl geometry as a source (not SIV itself)

| path:line | what it says |
|---|---|
| `why_4_puzzle/W4_08_positive_mond_amplitudes/formal/geometric_source/RESULT.md:72` | "Weyl geometry leaves a physical invariant unfixed" (Scholz's integrable-Weyl scalar, arXiv 2510.17704) |
| `why_4_puzzle/W4_08_positive_mond_amplitudes/formal/geometric_source/WEYL_SOURCE.md:199` | the continuous deformation lambda -> c lambda preserves every Weyl-invariant operator, so no normalisation is fixed |

## C. Older, ungraded SIV notes (June 2026; not audited; their numbers are NOT used here and are re-derived from source)

| path:line | what it says |
|---|---|
| `real_research/reviews/framework_vs_siv.py:14-15` | uses a0_SIV(z)/a0_SIV(0) = (1+z)^-1.5 ((1-Om)/(1+z)^1.5 + Om)^(-4/3), attributed to eq. 16 of arXiv 2409.11425 |
| `real_research/reviews/geometric_theories_and_siv.py:22-35` | same formula; quotes a0_0 = c (1 - Om^(1/3))(1 - Om) / (2 tau0) from the SIV literature |
| `real_research/reviews/project_predictions_table.py:28` | SIV ratios 0.70 / 0.52 / 0.42 at z 1 / 2 / 3 |
| `real_research/z3_a0_Measurement_Proposal_2026.tex:130-133,192-194` | SIV a0(3)/a0(0) ~ 0.42; citations 2409.11425 (MNRAS Lett 535, L13) and MNRAS 520, 1447 |
| `real_research/GEOMETRIC_FRAMEWORKS_SEARCH_2026-06-05.md:98` | "~42 % down by z = 2" |
| `real_research/reviews/ESTABLISHED_PATHS_LEDGER.md:75-82` | SIV described as containing a MOND limit and predicting a falling a0(z) |
| `real_research/papers/A0Z_NONMONOTONIC_DISCRIMINANT_2026.md:31` | SIV's a0(z) is a monotonic decline at Omega_m ~ 0.3 |
| `real_research/STATE_OF_THE_FRAMEWORK.md:77`, `real_research/MOND_NO_GOLDSTONE_NOTE.md:87` | SIV named as the "closest cousin"; arXiv 2001.04978 cited |
| `citations/works/gueorguiev-2024-elucidating-the-z-dependence-of-the-mond-acceler.md:3`, `citations/works/maeder-2017-an-alternative-to-the-cdm-model-the-case-of-sc.md:3` | bibliographic records (2409.11425; ApJ 834, 194) |

## D. The record's rows on a0 at high redshift

| path:line | what it says |
|---|---|
| `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:184` | row 26 "Flat a0 at z 2.33" (AZ2, AZ2R, MDZ1); MDZ1 "As published, the rise excludes the law on both footings." |
| `closure_2026_11_12/AZ2_flat_a0_lya_ap/FROZEN_CRITERIA.md:5` | AZ2's statistic is sqrt X(2.33) = rho_DE(2.33)/rho_DE(0) under the tracking law, from BAO + SN geometry |
| `closure_2026_11_12/AZ2_flat_a0_lya_ap/FROZEN_CRITERIA.md:46-48` | flat band [0.90, 1.10]; "says nothing about a kinematic a0 measurement at z 2.33" |
| `closure_2026_11_12/AZ2R_blind_flat_a0_regrade/RESULT.md:5-6` | FLAT HOLDS / EXPANSION-MODEL DEPENDENT both footings (sqrt X 1.320 / 1.322 at Om 0.30) |
| `closure_2026_11_14/MDZ1_muse_dark_a0_of_z/RESULT.md:3-14` | MUSE-DARK binned a0 rises 0.43 +- 0.08 per unit z; NO VERDICT both footings (brackets span both words) |
| `closure_2026_11_14/MDZ1_muse_dark_a0_of_z/FROZEN_CRITERIA.md:37-40` | the four bins (z 0.502 / 0.824 / 1.046 / 1.274; a0 1.99 / 2.200 / 2.572 / 2.71 e-10) |
| `closure_2026_11_14/MDZ1_muse_dark_a0_of_z/mdz1.py:50-61,125-132` | f(z) cases and the word function (AGREES / EXCLUDES / EXCLUDES, FRAGILE / NO VERDICT) |
| `closure_2026_12_03/L189Z1_highz_btfr_zero_point/RESULT.md:11-14` | form B's BTFR zero point at z 2-2.5: Delta = 0.00 dex under Lambda (a prediction, no data) |
| `closure_2026_12_03/L189Z1_highz_btfr_zero_point/FROZEN_CRITERIA.md:85-92` | words SEPARATES (gap >= 0.26) / SEPARATES AT 0.10 ONLY (0.20-0.26) / DOES NOT SEPARATE (< 0.20) against LCDM's +0.23 lower edge at z 2.5, and against a0 ~ H(z) |
| `closure_2026_12_03/AZT1_a0_of_z_consistency/RESULT.md:1,25-31` | form B's a0 is constant at every redshift (Lambda cannot evolve in the action) |

## E. Solar-System lines

| path:line | what it says |
|---|---|
| `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md:50-53` | S1 PPN (2.3e-5, 1e-4), S2 static anomalous radial acceleration <= 1.4e-15 (Mars), 7.0e-15 (Saturn), S3 Q2 <= 5.2e-27 s^-2, S4 alpha1, alpha2 |
| `prep_2026/planetary_doors/BOUNDS.md` (section 1.2) | S2's bounds come from supplementary perihelion precession (a radial, static perturbation) |
| `closure_2026_12_04/JDB1_dust_band_at_p9_consequences/FROZEN_CRITERIA.md:74` | M1, the same ephemeris bounds |
| `campaign_fresh_gravity/CFG507_cold_energy_origin/FROZEN_CRITERIA.md:63` | C-GDOT: \|Gdot/G\| today <= 2e-13 per yr (lunar laser ranging, declared): the record's only secular-drift line |
| `RETRACTIONS.md:234` | lunar ranging \|alpha1\| < 1e-4 |

## F. Gates, kappa, wide binaries

| path:line | what it says |
|---|---|
| `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:36-53` | the sixteen gates G0-G15 |
| `closure_2026_12_05/LCG1_lcdm_on_the_same_gates/TABLE.md:31-65` | form B's words (G8 as decided 2026-12-04): PASSES G1, G3-G9, G12, G14; FAILS G0, G2, G10, G11, G13; NOT DECIDED G15 |
| `closure_2026_12_03/KHS1_kappa_half_status_note/FROZEN_CRITERIA.md:37` | measured kappa 0.417 +- 0.095 canonical, 0.345 +- 0.078 alt (CFG493) |
| `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:59-61,150-154` | kappa = 1/2 FITTED; L* 25 pc as run, a floor not a derived length |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out:3,6,9,13` | gamma-hat 1.1375 (sigma 0.0629) canonical, 1.1575 (0.0572) alt; LABEL UNDECIDED both |
| `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:57` | the registered gamma is the velocity variable gamma_v (G_eff/G_N is its square) |
| `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05_DR4_FORKS.md:25,100` | Arm A anchor 1.1614 / 1.1917; Newton 1.000 |

Nothing else found under `closure_*`, `campaign_fresh_gravity`, `rebuild_*`, `why_4_puzzle` for "Maeder", "scale-invariant
vacuum" or "SIV" (git grep, case-insensitive, excluding the forbidden folders and `ai_slop/`). No lane has ever written
SIV's equation of motion, its Solar-System drift or its wide-binary prediction.
