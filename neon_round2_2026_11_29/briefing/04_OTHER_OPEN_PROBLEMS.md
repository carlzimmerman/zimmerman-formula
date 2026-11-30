# 4. The other open problems, and what has been tried on each

The open problems other than rule 6 (the joint, `03_THE_OPEN_PUZZLE.md`), with the scorecard at the end. Extracted on
2026-11-29; a sample was checked back against the lane files. Every number and verdict word below is copied from the
file and line given; where this page and a source differ, the source is right. Paths are relative to the repository root. Footings: canonical a0 =
9.3603e-11, alt a0 = 1.1312e-10 m/s^2, written "canonical / alt" and never pooled. kappa = 1/2 and the share X = 5.41
are FITTED. Cold dark energy is a gravitating field component, not a particle. A NO VERDICT is not a fail. Nothing here
says the data favour the framework or LCDM. Most lanes of 15 to 29 November were not blind and were committed after they
ran (STANDING.md:153-155).

---

## 1. Deriving kappa = 1/2

**(a) The problem.** The law needs a0 = kappa c sqrt(G rho_DE), and the record sets kappa = 1/2 by fit. The empirical
target is Lambda l0^2 = 32 pi. Measured kappa, on one H0 convention: 0.450 +- 0.073 (BTFR), 0.58 +- 0.18
(distance-free), 0.417 +- 0.095 combined (STANDING.md:400-405; the older 0.465 +- 0.076 and 0.551 +- 0.043 quoted in
kappa_closure/README.md:3 mixed two H0 values and are superseded). The only convention-free content of "32 pi" is 1/kappa^2 = 4: "the vacuum energy density is
exactly 4a0^2/G" (kappa_closure/README.md:62).

**A related decision.** The owner decision of 2026-11-01 "T DONE (located, not derived)" is about the switch threshold T
(a basin mass near 10^12.3 Msun), not about kappa (rebuild_2026_10_22/OWNER_DECISION_2026-11-01_T_ONLY.md:3, :11). It
is listed in the table for completeness.

**(b) Routes tried.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| k01 | 2026-09 | Look for an equation of the local MOND action that ties a0 to Lambda, and a Lambda-free vacuum. | "no equation of the action relates a₀ to Λ"; "κ = ½ is an empirical boundary condition that this class of local MOND actions cannot derive" | needed J(0) is 100 a0^2 against the primitive's span 0.45 a0^2, a factor 220; needed coefficient 7.7 against (2-K_B) in [1.75, 2] | kappa_closure/README.md:10, :12, :14, :16 |
| k02 | 2026-09 | A global (sequestering-type) constraint that fixes Lambda from the field Lagrangian average. | "Closed on magnitude by five orders" | <L_phi>/rho_Lambda = 0.6-2.3 x 10^-5 | kappa_closure/README.md:24, :28 |
| k03 | 2026-09 | Gibbons-Hawking / Unruh horizon coefficient kappa = 0.461 as a rival to 1/2. | 4 FAIL of 4 (data cannot separate) | 3 sigma needs 2.8 % on a0, floor 9.47 %; combined ln LR = +1.4 for 1/2, "undecided" | kappa_closure/README.md:30, :36, :38 |
| k04 | 2026-09 | Promote a0 to a conserved four-form flux. | "Not a derivation; the cleanest statement of the open problem so far." | the half becomes Z/beta^2 = 7.96, "a ratio of two couplings that nothing in the action fixes" | kappa_closure/README.md:45, :54 |
| k05 | 2026-09 | Ask whether 32 pi or 1/2 is geometrically special (de Sitter horizons, look-elsewhere census). | "H1 FAILED"; "H2 FAILED: the data do not single out ½"; "κ = ½ stays FITTED." | 104 simple constants within 1 sigma; nearest natural construction 0.461, 8 % away | kappa_closure/README.md:63-65, :71 |
| A72-A75 (Revision 12) | 2026-10-22 | Reduced Gibbons-Hawking wavelength on the de Sitter horizon, a0 = cH_Lambda/2pi. | "an **external postulate**"; a "**rival** of the R = 4 (κ = ½) closure" | kappa_DE = 0.460659; Delta chi^2 = 1.82-1.86 (1.35 sigma), "undecided until a 2.9% a0 measurement" | STANDING.md:227-233 |
| "Forcing kappa" | (section 4 table) | Force kappa from ghost-freedom, unitarity, holography. | "provably unforceable ... CKN bridge closed" | none given | STANDING.md:1153 |
| VR1 | 2026-11-08 | One physical premise on the vacuum's response to the khronon acceleration that forces 1/2. | "NO IDENTITY" | none gives 1/2 "except by putting in the record's known posit (xi = 1)" | closure_2026_11_08/VR1_vacuum_response_identity/RESULT.md:1, :4-6 |
| FINAL6 | 2026-11-11 | Is kappa an output of the formation reading? | "KAPPA NOT DERIVED (FITTED) + FORMATION REFUTED (per-galaxy)" | form a0 = Phi c sqrt(G rho_*) forced; value not (forward correction of 2026-11-12 qualifies the uniqueness) | closure_2026_11_11/FINAL6_kappa_formation/RESULT.md:1, :7, :11-13 |
| FINAL16 | 2026-11-11 | Same question on real inputs. | "KAPPA NOT DERIVED (FITTED) -- FORM OUTPUT" | Q1 (form) OUTPUT; Q2 (kappa = 1/2) NO | closure_2026_11_11/FINAL16_kappa_real/RESULT.md:3-4 |
| FINAL18 | 2026-11-11 | A matching condition at the fold. | "KAPPA NOT DERIVED (FITTED) -- FOLD MATCHING FALSIFIED, NO SOLUTION IN THE VALID RANGE." | mismatch moves 0.511 dex per dex of a0 | closure_2026_11_11/FINAL18_kappa_fold/RESULT.md:10, :12-14 |
| KAP1 | 2026-11-12 | New routes from the collapse, the fold reach and static-state identities. | "KAPPA NOT DERIVED" (R1 NOT DERIVED, R2 NUMEROLOGY, R3 NOT DERIVED) | R1 kappa 1.7e-4 to 2.4e-3; R2 0.52 at z 0 (0.0170 dex, window 0.0178), a0-blind; R3 1.0e4 to 1.5e5; "none of them carries c" | closure_2026_11_12/KAP1_kappa_new_routes/RESULT.md:9-17 |
| OUT4 | 2026-11-12 | T*: the saturation as the surface gravity of the vacuum's Jeans sphere, a0 = c^2/(2 lambda_Lambda). | "KAPPA NOT DERIVED (FITTED) — T* FALSIFIED AS A DERIVATION; WINDOW 9.2x TOO WIDE." | window 9.2x too wide | closure_2026_11_12/OUT4_kappa_window/RESULT.md:7, :21-24 |
| THE COMPLETION v10 | 2026-11-25 | (errata) Its a0-to-dark-energy link. | "a target relation, not a derivation; κ = ½ is fitted" | none | STANDING.md:110-113 |
| TD1 (threshold T, not kappa) | 2026-11-01 | Derive the switch threshold T (three attempts, stop rule frozen). | "T LOCATED, NOT DERIVED" | A1 lands at log M 13.942 against target [12.19, 12.39]; "Kappa=1/2 is separately fitted and not rescued by this exercise" | rebuild_2026_10_22/OWNER_DECISION_2026-11-01_T_ONLY.md:11; compatibility_matrix_2026_11_01/LANE_MATRIX.md:1495-1497 (not under `sources/`; see also rebuild_2026_10_22/TD1_threshold_derivation/README.md) |
| Scorecard row 42 | 2026-11-13 | Row "kappa = 1/2" on the candidate-completion scorecard. | "NOT GRADED FOR THIS FORM" (note: "FITTED") | none | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:167 |
| Do not cite | | deepseek PD01-PD22. | "do not cite ... deepseek PD01–PD22 ("κ = ½ derived")" | none | STANDING.md:359, :361 |

**(c) What an answer must satisfy.** "no mechanism counts unless a₀ and Λ begin independent and the equations remove one
degree of freedom. No 32π in a coupling, no vacuum constant chosen after integrating, no convention changes"
(kappa_closure/README.md:3). A derivation "needs a structure outside the present action: a principle that fixes the
absolute zero of the scalar's primitive **and** reverses its sign relative to the gradient term"
(kappa_closure/README.md:16). "The one-half can only come from dynamics" (kappa_closure/README.md:70). KAP1: any input
set without c cannot fix a universal kappa (closure_2026_11_12/KAP1_kappa_new_routes/RESULT.md:10). The README lists "a
derivation of κ and of the share" among what a derived closure would need, "none of which exists" (README.md:108-109).

**(d) Marked open.** Separating 1/2 from 0.461 is a precision problem: Gaia DR4 gives 21 % on a0, 4.3 % is needed for
2 sigma (kappa_closure/README.md:39, :41); the 1/2 vs Gibbons-Hawking fork is "undecided until a 2.9% a₀ measurement"
(STANDING.md:233).

---

## 2. Deriving X = 5.41 (the charge per baryon) and the cosmic budget

**(a) The problem.** 5.41 is what the CMB acoustic peaks need, fitted on this framework's background (standard fit 5.364
+- 0.065); in the adopted action the cosmic amount "is an integration constant" (closure_2026_11_10/R541_why_the_cold_share/NOTE.md:13-16).
CSA1 reads omega_c = 0.1175 +- 0.0010 = 5.214 +- 0.058 x omega_b on the P-ACT cut, "SHARED" with LCDM
(closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md:22). The galaxy halo holds about 11 times the cosmic
share per baryon (59.5 M_b to about 60 r_M) while the flow delivers about 1 (closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:18).

**(b) Routes tried.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| R541 note | 2026-11-10 | Five-part inquiry: record, action, the law's own halo, literature, relation hunt. | "NOT DERIVED. In the adopted action it is FREE (an integration constant)" | no simple expression matches more often than chance | closure_2026_11_10/R541_why_the_cold_share/NOTE.md:1, :13-20 |
| R541A | 2026-11-10 | Clock-matter coupling alpha rho_b f(Q) and beta (Q-1) T. | "EXCLUDED / EXCLUDED" | Eotvos parameter 6.6e11 times the MICROSCOPE line; effective a0 falls to 0.156 | closure_2026_11_10/R541_why_the_cold_share/NOTE.md:182 |
| R541B | 2026-11-10 | An early potential V(tau) that switches off. | "TRADES / TRADES" | R = V0 a_s^3 / rho_b0; two or three new constants and two initial conditions | closure_2026_11_10/R541_why_the_cold_share/NOTE.md:183 |
| R541C | 2026-11-10 | Gauss-Bonnet source made in inflation. | "EXCLUDED / EXCLUDED" | forcing it breaks the gravitational-wave speed bound by 8.5e13 | closure_2026_11_10/R541_why_the_cold_share/NOTE.md:184 |
| R541D | 2026-11-10 | Baryon-current cogenesis eps (d tau).J_B. | "EXCLUDED / EXCLUDED" | sphalerons make antibaryons, 4.3e6 times too many | closure_2026_11_10/R541_why_the_cold_share/NOTE.md:185 |
| R541E | 2026-11-10 | The B minus L variant. | "EXCLUDED / EXCLUDED" | Q - 1 = 8.7e45 at the epoch needed; needs Dirac neutrinos | closure_2026_11_10/R541_why_the_cold_share/NOTE.md:186 |
| FINAL3 / CLOSE3_A, D1 | 2026-11-11 | Parameter-free share closure X_s = R. | "SHARE DERIVED AND REFUTED"; "SHARE NOT DERIVED" | fails K2 (KiDS host-free row, +4.85 / +4.93 sigma) | closure_2026_11_11/FINAL3_share_derivation/CLOSE3_A_SHARE_DERIVATION.md:235-239 |
| FINAL3 / CLOSE3_A, D2 | 2026-11-11 | The share from the fold. | "SHARE DERIVED AND REFUTED" | fails G1 by Delta chi^2 38.7, G4 by 0.003 / 0.04 sigma | closure_2026_11_11/FINAL3_share_derivation/CLOSE3_A_SHARE_DERIVATION.md:240-241 |
| FINAL3 / CLOSE3_A, D3 | 2026-11-11 | The basin, PD1's rule iterated. | "NOT COMPUTED" | one-shot reproduces 59.4861 / 59.5029 "by construction" | closure_2026_11_11/FINAL3_share_derivation/CLOSE3_A_SHARE_DERIVATION.md:242-244 |
| FINAL3, lane level | 2026-11-11 | | "NO VERDICT" | | closure_2026_11_11/FINAL3_share_derivation/CLOSE3_A_SHARE_DERIVATION.md:245 |
| Scorecard row 43 | 2026-11-13 | Row "The share 5.41". | "NOT GRADED FOR THIS FORM" (note: "FITTED") | | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:168 |

**(c) What an answer must satisfy.** "A value for it needs a new ingredient (section 7), and none has been tested"
(R541 NOTE.md:23-24; the five lanes of section 8 tested those ingredients, NOTE.md:26-27). The cold component must stay
"cold, pressureless, photon-decoupled share 5.41 x baryons (CSA1 P-ACT-cut 5.214 +- 0.058); baryons-only fails by
~1.7e5" (SLR1 REQUIREMENTS.md:25). Sixty e-folds of inflation dilute any earlier charge by about 1e-78, so "the amount has
to be made afterwards" (R541 NOTE.md:193-194). FINAL3's forward correction: in general X_c = 5.41 F_c/F_b
(CLOSE3_A_SHARE_DERIVATION.md:1).

**(d) Marked open.** D3 NOT COMPUTED; FINAL3 lane NO VERDICT (rows above). R541B's passing gates "were not re-graded by
a second, blind party, and it had no Boltzmann run" (R541 NOTE.md:190-192).

---

## 3. Galaxy clusters

**(a) The problem.** Scorecard row 20, outer cluster shear, reads FAILS: PAPER72 "FAIL, about 3σ with systematics", OTA1
"STILL FAILS / STILL FAILS (canonical / alt)" (closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:139). On eRASS1 x
HSC the form B level gap is +0.239 dex (closure_2026_11_19/CAG1_cluster_amplitude_input_red_team/RESULT.md:1); the gap
grows toward group masses (eFEDS +0.44 dex at 2e14, +0.66 at 5e13) and vanishes on massive SPT clusters
(closure_2026_11_19/CAG5_efeds_spt_lensing_amplitude/RESULT.md:1). In form B the cluster prediction does not take the
footing in "fs" mode (closure_2026_11_19/KXR1_kids_stack_replication/RESULT.md:18-19; OCS1 RESULT.md:20).

**(b) Lanes.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| RT20 | 2026-11-19 | Red team of row 20; LCDM on the identical stacking chain. | "FAIL STANDS (not FRAGILE)" | LCDM matches 2.06-3 Mpc: log(data/LCDM) +0.031 / +0.014 (h 0.672 / 0.686); form B needs +0.24 | closure_2026_11_19/RT20_red_team_outer_cluster_shear/RESULT.md:1, :9, :11 |
| KXR1 | 2026-11-19 | Replicate the record's KiDS stack and the eRASS team's KiDS profile. | "test 2 (internal) NO VERDICT, test 1 (eRASS team's KiDS profile) NO VERDICT" | slope Z_B +2.71 / +2.70 honest; +1.0 to +1.8 sigma under three variants | closure_2026_11_19/KXR1_kids_stack_replication/RESULT.md:1, :6-10, :29 |
| ESH1 | 2026-11-19 | Same eRASS1 clusters on independent HSC-SSP shear. | shape "does NOT replicate (PASSES)"; level "STILL FAILS, +0.24 dex, not FRAGILE"; "LCDM passes both" | +0.24 dex, reaches inward to 0.5-1.4 Mpc | closure_2026_11_19/ESH1_erass1_independent_shear_outer/RESULT.md:1 |
| OCS1 | 2026-11-19 | Independent outer shear (HSC-Y3, Planck x HSC). | "MIXED as frozen"; D2 "NO VERDICT (K3 fails)" | D1 combined +0.118 / +0.105 (Z +3.1 / +2.8): NO VERDICT; D2 FAILS LOW -0.113 / -0.125 computed | closure_2026_11_19/OCS1_independent_outer_cluster_shear/RESULT.md:1, :18, :20 |
| OCS1R (blind) | 2026-11-19 | Blind re-run on Planck x HSC-Y3 and ACT x HSC-Y3. | Planck "NO VERDICT [CELL-DEPENDENT] [FRAGILE]"; ACT "STILL FAILS [FRAGILE]"; shape "DOES NOT REPLICATE" | ACT +0.18 to +0.21 dex; Planck Z_out -1.9 to -2.2 | closure_2026_11_19/OCS1R_blind_independent_outer_shear/RESULT.md:1, :23 |
| SPL1 | 2026-11-19 | Outer shape on high-S/N cluster stacks. | KiDS-1000 AMICO "STILL FAILS [FRAGILE]"; KiDS-DR3 AMICO "PASSES"; DES Y1 redMaPPer "STILL FAILS [FRAGILE]" | "Row 20's KiDS flattening is not reproduced on another KiDS stack" | closure_2026_11_19/SPL1_outer_shape_high_sn_stacks/RESULT.md:1 |
| SHP20 | 2026-11-19 | Shape changes from the record's principles (C1-C4). | "NO SHAPE CHANGE CONSISTENT WITH MID (AND HSC) EXISTS AMONG THE RECORD'S PRINCIPLES TRIED HERE (C1-C4)" | C1, C4: "NO VERDICT (reads STILL FAILS)" | closure_2026_11_19/SHP20_outer_profile_shape/RESULT.md:1, :24, :27 |
| CAG1 | 2026-11-19 | Decompose the eRASS1 x HSC amplitude gap into input assumptions. | "CLOSED [FRAGILE]" | supported corrections remove 0.105 dex (44 %) of +0.239; central +0.143 remains, Z +1.7 | closure_2026_11_19/CAG1_cluster_amplitude_input_red_team/RESULT.md:1 |
| CAG2 | 2026-11-19 | Per-cluster gas on LoCuSS, CCCP, CLASH, XXL. | "GAP NOT GENERAL"; S1, S2 "PASSES [FRAGILE ...]"; S4 XXL "NO VERDICT (cells disagree)" | LoCuSS +0.005 to +0.029 +- 0.016; XXL +0.082 to +0.108 +- 0.047 | closure_2026_11_19/CAG2_per_cluster_lensing_amplitude/RESULT.md:1, :15-18 |
| CAG3 (K1-K5) | 2026-11-19 | Five principled changes to form B's cluster level. | "NO PRINCIPLED CHANGE TRIED HERE CLOSES IT (K1-K5)"; K2 "BREAKS X-COP, FRAGILE" | K2 misses X-COP by 0.003 dex at f* 0.0615; K3, K4 "NO VERDICT" | closure_2026_11_19/CAG3_form_b_cluster_amplitude_diagnosis/RESULT.md:1, :47-48 |
| CAG4 (blind) | 2026-11-19 | Blind eRASS1 x HSC amplitude. | "NOT EVALUABLE (frozen check K2 failed by 0.003 dex)" | 0.003 dex | closure_2026_11_19/CAG4_blind_erass1_hsc_amplitude/RESULT.md:1 |
| CAG5 | 2026-11-19 | eFEDS and SPT amplitude by mass and redshift. | "the gap SCALES WITH MASS, not with redshift"; SPT "PASSES"; eFEDS "NO VERDICT (no power)" | SPT L_S +0.01 +- 0.07 | closure_2026_11_19/CAG5_efeds_spt_lensing_amplitude/RESULT.md:1, :26, :32 |
| K2B1 (blind) | 2026-11-19 | Blind reimplementation of candidate K2. | "NO VERDICT (cells disagree), FRAGILE"; "It trades the failures and does not close them." | HSC gap +0.24 -> +0.10-0.12 (3.6-4.4 sigma); LoCuSS -0.069 to -0.046 (Z -5.1 to -3.3) | closure_2026_11_19/K2B1_blind_k2_reimplementation/RESULT.md:1, :14, :18 |
| K2S1 | 2026-11-19 | K2 (NOT ADOPTED) with measured stars. | "BREAKS KiDS G-OUT-all, X-COP [STRAINS LoCuSS, CCCP, CLASH] [FRAGILE ...]"; XXL "FAILS LOW" | XXL -0.149 / -0.136 +- 0.046 | closure_2026_11_19/K2S1_k2_with_measured_stars/RESULT.md:1, :50 |
| SBC1 | 2026-11-19 | Measured stellar masses in place of f*. | "PARTLY [FRAGILE: IMF x 1.78 -> BREAKS G-OUT-all]" | +0.239 -> +0.152 / +0.165 +- 0.028, STILL FAILS | closure_2026_11_19/SBC1_cluster_stellar_budget/RESULT.md:1, :40 |
| GPC1 | 2026-11-19 | Is eRASS1 gas underestimated at low counts? | "GAS-POOR REAL [FRAGILE, a power flip only]" | deep gas 0.047 +- 0.031 dex LOWER than catalogue | closure_2026_11_19/GPC1_gas_poor_clusters_real/RESULT.md:1 |
| GLC1 | 2026-11-19 | Required charge against gas lost, q = d^-p. | "HS, NO SINGLE p" | p = +0.98 +- 0.09 / +0.98 +- 0.14 (close to an identity); XXL p = -0.12 +- 0.22 | closure_2026_11_19/GLC1_required_charge_vs_gas_lost/RESULT.md:1 |
| GLC2 | 2026-11-19 | Charge of expelled gas = X x baryons that fell in. | G2 closes eRASS1 x HSC and eFEDS "then BREAKS ten KiDS keys and strains LoCuSS / CCCP / CLASH [FRAGILE]"; G4 "NO VERDICT" | HSC L_anc -0.074 / -0.061 | closure_2026_11_19/GLC2_charge_of_expelled_gas_rule/RESULT.md:1, :15, :69 |
| GLC3 | 2026-11-19 | Where the gas went. | "DOES NOT CLOSE [FRAGILE: the P24 gas variant BREAKS X-COP; IMF x1.78 stars BREAK KiDS G-OUT-all]" | | closure_2026_11_19/GLC3_where_the_gas_went/RESULT.md:1 |
| CDT1 | 2026-11-19 | Form B's own charge machinery for diffuse-system deficits (applies to clusters' UDGs and dwarfs). | "NO." | see section 5 | closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md:1 |
| TR1 | 2026-11-09 | Does any tracer follow the cluster missing mass? | "NO TRACER FOLLOWS (canonical) / NO TRACER FOLLOWS (alt)" | | closure_2026_11_09/TR1_cluster_tracer/RESULT.md:1 |
| horizon_cluster_2026_11_05 | 2026-11-05 | BH / hot-halo / horizon-area associations. | "original physics question remains open"; "not a completed explanation of ... galaxy clusters" | | horizon_cluster_2026_11_05/STATUS.md:1, :13 |
| STANDING section 4 | earlier | Cluster no-particle theory programme. | "Residual is **real**, ~50–71% covered with no new particle" | | STANDING.md:1156 |
| Scorecard rows 14-20 | 2026-11-13 | X-COP, groups, Bullet, outer shear. | 14 "PASSES TRIVIALLY"; 15 "DEPENDS ON AN UNTESTED ASSUMPTION"; 16 "PASSES TRIVIALLY"; 17, 18 "NO POWER"; 19 "DEPENDS ON AN UNTESTED ASSUMPTION"; 20 "FAILS" | X-COP R500 bracket fails (1.057) | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:133-139 |

**(c) What an answer must satisfy.** CAG6: no single pattern (constant step, hot-gas fraction, mass, g_bar) fits the
law's deficit across scales; "H4 HETEROGENEOUS" (closure_2026_11_19/CAG6_cross_scale_lensing_deficit/RESULT.md:1, :19).
Massive clusters must stay within 0.03 dex (LoCuSS, CCCP, CLASH: PASSES) while the gap appears only where gas per lensing
mass is low (CAG2 RESULT.md:1). K2B1 shows a rule that closes HSC over-predicts massive clusters (K2B1 RESULT.md:1).
GLC2: "no observable on disk fixes 'fell in' predictively" (GLC2 RESULT.md:1).

**(d) Marked open / NO VERDICT.** CAG4 NOT EVALUABLE; K2B1 NO VERDICT; OCS1 D2 and OCS1R Planck NO VERDICT; KXR1 both
tests NO VERDICT; GLC2 G4 NO VERDICT (no per-cluster ICM abundances on disk); CAG5 eFEDS NO VERDICT (no power) (rows
above).

---

## 4. The hot-branch rule (rule 5 for groups and clusters)

**(a) The problem.** Rule 5: "A halo is made of the charge its region brought. A hot system holds 5.41 times the baryons
that fell into it. A body that brought no charge has no halo. (The hot branch is a rule, not a solution of the action.)"
(closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md:29-30). The bounded closure statement lists it as "One rule
that is not a solution" (closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md:194-195).

**(b) Attempts.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| EDG1 | 2026-11-11 | Hold real cold dark energy charge in an edge layer (frame dust, isotropic pressure, collisionless shell, rotation). | "FAILS AT E3 / FAILS AT E3" | (a), (b), (d) fail E2; (c) fails E3 | closure_2026_11_10/EDG1_held_edge_layer/RESULT.md:3-5 |
| SHK2 | 2026-11-22 | Shock heating plus cooling as the channel for a held hot halo. | "OVER-CONCENTRATES / OVER-CONCENTRATES"; "Cooling never puts the hottest charge on the law here. That is not a pass for the hot branch" | f_held <= 0.54 in every finished MAIN run; c_psi 0.3, 1, 3 "NOT EVALUABLE" as frozen | closure_2026_11_22/SHK2_shock_plus_cooling/RESULT.md:16-18, :160-162 |
| CAG3 K4 GAL1 | 2026-11-19 | The galaxy branch (law, 59.5 cap) applied on clusters. | "NO VERDICT" (reads "BREAKS MID-T2, MID-b, OUT-b, X-COP, HSC shape") | | closure_2026_11_19/CAG3_form_b_cluster_amplitude_diagnosis/RESULT.md:48 |
| GLC2 | 2026-11-19 | Derive the hot-system charge from expelled gas. | the record's rules "FORCE 'charge = X x baryons that fell in' (no new constant)"; G1, G3 "NOT PR[EDICTIVE]" (title truncated in file view) | | closure_2026_11_19/GLC2_charge_of_expelled_gas_rule/RESULT.md:1 |
| FBC1 | 2026-11-20 | Lean certificate of the whole form. | lists "a rule that is not a solution (the hot branch)" | halo to 60 r_M is 10.99 to 11.0 times the share | closure_2026_11_20/FBC1_form_b_whole_theory_certificate/RESULT.md:21, :69-70 |
| DRQ1 (dwarf side of rule 5) | 2026-11-22 | Which route meets the dwarf deficit. | "NO CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES"; the one route "amends rule 5 ('59.5 M_b at every mass')" | F_b 0.02-0.06 in dwarfs, below the floor 0.0909 | closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:17, :34-36 |
| DR4LP1 / owner D2 | 2026-11-28 | Does rule 5 make star clusters Newtonian? | "not computed, not scored"; the hot-system clause: "neither reading was computed" | | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md:46-53, :140-141 |

**(c) What an answer must satisfy.** README: "The hot branch is a rule and not a solution of the action"
(README.md:81-82). No file found that states a requirement sheet specific to deriving rule 5; SLR1's W2 amount wall
applies (halo about 11 x the cosmic share per baryon, flow delivers about 1, "baryon loss as the fix excluded by GAS1")
(closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:18).

**(d) Marked open.** SHK2 low-c_psi points NOT EVALUABLE; star-cluster reading of rule 5 not computed (rows above). No lane
found that claims a derivation of rule 5 from v3s.

---

## 5. Dwarfs and ultra-diffuse galaxies

**(a) The problem.** Scorecard row 36 (DF2, DF4, NGC 147, IC 1613) reads FAILS (closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:159).
RT36 baseline R: DF2 -0.743 / -0.781, DF4 -0.943 / -0.981, NGC 147 -0.554 / -0.585, IC 1613 -0.535 / -0.573 dex
(closure_2026_11_19/RT36_red_team_df2_df4_low_rows/RESULT.md:13-16). HI-rich UDGs sit at -0.64 / -0.68 against matched
SPARC rows at +0.005 / -0.03 (closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md:14-17). Separately, the
supply side: dwarfs miss 4-13 M_b of charge inside R_k (closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:23-25).

**(b) Lanes.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| DFJ1 | 2026-11-19 | Per-tracer likelihood for DF2 and DF4, form B against Newton. | "FORM B EXCLUDED, FRAGILE" (all four galaxy x footing cells) | LR DF2 4.8e-12 / 1.1e-13; DF4 2.5e-7 / 3.9e-8; KCWI sigma predicted 23.1 vs measured 8.5 (DF2) | closure_2026_11_19/DFJ1_df2_df4_joint_tracer_likelihood/RESULT.md:22-25, :39-40 |
| RT36 | 2026-11-19 | POST HOC red team of the data behind row 36. | DF2 "NO VERDICT, FRAGILE"; DF4 "FAIL STANDS"; NGC 147 "NO VERDICT"; IC 1613 "NO VERDICT, FRAGILE"; "The scorecard row's FAILS is not overturned" | DF4 red-team max -0.581 / -0.619 | closure_2026_11_19/RT36_red_team_df2_df4_low_rows/RESULT.md:13-18 |
| RB36 | 2026-11-19 | Frozen re-grade of NGC 147 and IC 1613 with the same rules for every Local Group class. | NGC 147 "NO LONGER LOW, FRAGILE / LOW, FRAGILE"; IC 1613 "LOW, FRAGILE / LOW, FRAGILE"; MW classical "B FAILS HIGH on both footings" | NGC 147 -0.164 / -0.196; MW classical +0.281 -> +0.355 canonical | closure_2026_11_19/RB36_local_group_low_rows_rebuild/RESULT.md:15-16, :19 |
| EFR1 | 2026-11-19 | Search for an external-field rule that fixes row 36. | "NO EXTERNAL-FIELD RULE FIXES ROW 36 (both footings)" | NGC 147 needs 5.6 a0, M31 gives 0.118 / 0.107 a0; IC 1613 needs 0.45 / 0.50 a0, has 0.013 / 0.012 | closure_2026_11_19/EFR1_external_field_rule_search/RESULT.md:1, :13-17 |
| EFR1 R5 | 2026-11-19 | Rule 5 read with a formation tag (DF2, DF4 charge-less). | row 36 "PARTIAL ... so row 36 still FAILS" | NGC 147 and IC 1613 stay LOW | closure_2026_11_19/EFR1_external_field_rule_search/RESULT.md:28-30 |
| EFR1R (blind) | 2026-11-19 | Blind re-run of the field rules R0-R8. | "NO RULE WORKS (both footings)"; every rule "FAILS" | R8 breaks SPARC (154 of 175 Newtonian) | closure_2026_11_19/EFR1R_blind_external_field_rules/RESULT_BLIND.md:1, :21-29 |
| LTH1 | 2026-11-19 | Is the dwarf inner overprediction general or specific? | "NO VERDICT, FRAGILE" (SPARC, both footings) | median Delta_in -0.045 / -0.063 dex | closure_2026_11_19/LTH1_dwarf_inner_overprediction/RESULT.md:12-13 |
| HIW1 | 2026-11-19 | Red team of the HI-width to circular-speed conversion. | "NO VERDICT (not FRAGILE); in substance the conversion does not explain the low" | HUD class below -0.10 in every corner (best -0.30) | closure_2026_11_19/HIW1_udg_hi_width_red_team/RESULT.md:1, :33 |
| INC2 | 2026-11-19 | Inclination selection bias as the cause of the UDG low. | "CANNOT (FRAGILE toward PARTLY)" | | closure_2026_11_19/INC2_udg_inclination_selection/RESULT.md:1 |
| RDU1 | 2026-11-19 | What observable predicts the HI-rich UDG residual. | "OBSERVATIONAL, VOID by the frozen MUTATE line; in substance NO VERDICT (MEMBERSHIP-ONLY)" | the -0.62 dex gap | closure_2026_11_19/RDU1_udg_residual_drivers/RESULT.md:1, :10 |
| MIR1 | 2026-11-19 | Mirashi six uGMRT UDGs and AGC 242019. | pooled "NO VERDICT"; AGC 191707 "STILL FAILS LOW on both footings ... not FRAGILE"; AGC 242019 sealed | form B needs D = 14.5 / 13.2 Mpc for AGC 242019 | closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/RESULT.md:1 |
| FRD1 | 2026-11-19 | Sealed rotation-speed prediction for 12 FRIDA gas-rich UDGs. | "sealed, pre-data" (no outcome) | | closure_2026_11_19/FRD1_frida_udg_sealed_prediction/PREDICTION.md:1-5 |
| CDT1 | 2026-11-19 | Can form B's own charge machinery produce the diffuse-system deficit? | "NO."; C1 "NO VERDICT (FOOTING), PARTIAL on both, breaks MW / M31 satellites"; C2 "NO VERDICT" | a halo would need ~0.55 M_b inside R against 59.5 M_b brought | closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md:1, :14-17, :34 |
| CLA1 | 2026-11-21 | Clumpy assembly of law-off dust delivering the law's demand inside R_k. | "NO VERDICT on both footings" (three frozen gates fail) | | closure_2026_11_21/CLA1_clumpy_assembly_inner_halo/RESULT.md:11 |
| CLA2 | 2026-11-22 | Clean rerun of CLA1. | "NO VERDICT on both footings" (two frozen gates fail) | | closure_2026_11_21/CLA2_clumpy_assembly_clean/RESULT.md:12 |
| CLA3 | 2026-11-22 | Clumpy delivery at exact dwarf masses, resolved. | "NO VERDICT on both footings", behind it "NOT RESOLVED"; P1 (POST HOC) "DWARFS SHORT" | Richardson C = -44 % +- 0.18 dex | closure_2026_11_21/CLA3_clumpy_dwarf_delivery/RESULT.md:12-19 |
| CLA4 | 2026-11-22 | Is CLA3's fall with softening relaxation or physics? | "NO VERDICT on both footings (KA-S fails)", behind it "NOT DECIDED" | | closure_2026_11_21/CLA4_relaxation_or_physics/RESULT.md:12 |
| DRQ1 | 2026-11-22 | Spec of the missing dwarf ingredient and a screen of candidates. | "DWARF DEFICIT CONFIRMED" (8 / 8 cells); "NO CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES" | 0.10-0.26 dex too little g at R_k, 2-5 times the law's 0.054 dex tightness | closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:16-17, :23-25 |
| EFD1 | 2026-11-23 | Earlier dwarf formation (small-scale boost of the linear spectrum). | "NO VERDICT" (KA-M fails), behind it "BOTH FAIL"; forest "FOREST BROKEN" | Delta chi^2 ~ 26,000 vs gate 4; giants oversupplied 1.53 / 1.90 (canonical, A3) | closure_2026_11_21/EFD1_earlier_dwarf_formation/RESULT.md:14-17, :25 |
| DTR1 | 2026-11-22 | Does the dwarf shortfall show in SPARC's last points? | "NO VERDICT on both footings" (KA3 fails as frozen); POST HOC A2: R "INVISIBLE IN ROTATION CURVES", P "VISIBLE BUT CONSISTENT (not robust)" | only DDO170 cut inside its last point (k 3) | closure_2026_11_22/DTR1_dwarf_truncation_sparc/RESULT.md:3, :11-12 |
| Scorecard rows 35-37 | 2026-11-13 | Satellites and UDGs. | 35 "NO POWER"; 36 "FAILS"; 37 "PASSES" | | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:158-160 |

**(c) What an answer must satisfy.** CDT1: "No f(M_b, R / r_M) serves both" HUDs and SPARC (RESULT.md:14-17). EFR1: any
switch monotone in field dominance that turns on for DF2 / DF4 turns on for rows 35 and 37 too (RESULT.md:18-21). DRQ1:
"The charge is there; it sits too far out" and "Charge has to move inward"; the one route meeting the spec needs
dwarf retention F_b 0.02-0.06, below the record's floor 0.0909, "ΛCDM's own answer to the Tully-Fisher relation carried
into form B" (DRQ1 RESULT.md:30-36). EFD1: "What the forest allows does nothing for dwarfs": A_allow ~ 0.04 against the
boost that delivered (EFD1 RESULT.md:28-31).

**(d) Marked open.** DRQ1: "Three routes stay open on paper: an energy sink at the k-th crossing, post-switch inward
transport from the shell, and earlier dwarf formation" (RESULT.md:37-38); EFD1 later reads the third as NO VERDICT, behind
it BOTH FAIL. CLA1-CLA4, LTH1, HIW1, MIR1 (pooled), DTR1 as frozen: NO VERDICT. FRD1 sealed, awaiting FRIDA II.

---

## 6. KiDS large-radius lensing and the weak-lensing amplitude

**(a) The problem.** Beyond 0.5 Mpc around isolated KiDS lenses, form B's rule-5 truncated halo is short: at the frozen
central corner by 0.68-0.77 dex at 0.5-1 Mpc (5-17 sigma) (closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:18-19).
Weak-lensing amplitude (scorecard row 25): "AMPLITUDE EXCLUDED BY RAW KiDS AT 3 SIGMA" (CO2), later readings NO VERDICT /
CONSISTENT (closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:146); under the adopted third-caustic layout WLJ2
reads "ROW FAILS WITH THE EXACT JUNCTION" on both (closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md:38).

**(b) Lanes.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| KRR1 | 2026-11-24 | Re-read B21's raw ESD(R) (isolated KiDS-bright, 4 mass bins, 0.09-2.6 Mpc) for form B's truncated halo. | Form B "STILL FAILS / STILL FAILS"; Form A "FAILS / FAILS"; LCDM comparator (unfitted Moster + Duffy) "FAILS / FAILS" | most favourable corner still short by 0.16-0.18 dex at 0.5-1 Mpc (6.4-7.0 sigma) | closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:13-15, :18-21 |
| CAG6 | 2026-11-19 | One-axis fit of the law's deficit across scales. | H1 "FAILS"; H2 "FAILS"; H3 "FAILS"; "Overall: H4 HETEROGENEOUS" | isolated early types +0.243 / +0.204; late types +0.009 / -0.032 | closure_2026_11_19/CAG6_cross_scale_lensing_deficit/RESULT.md:10-19, :25-28 |
| ILC1 | 2026-11-19 | Isolated-galaxy lensing, law vs LCDM halos. | host-free "NOT SEPARATED / NOT SEPARATED" | law amplitude 1.636 +- 0.070 / 1.493 +- 0.064; late types law A 1.02, early types 1.75 | closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/RESULT.md:1-8 |
| SLS1 | 2026-11-19 | Which galaxy property carries the early-type lensing excess? | H1 neighbours "CARRIES PART / CARRIES PART"; H2 "NO POWER / NO POWER"; H3 "CARRIES PART (0.20) / CARRIES PART (0.23)"; H4 "NO VERDICT / NO VERDICT (z null failed)" | | closure_2026_11_19/SLS1_second_law_lensing_search/RESULT.md:18-21 |
| SLS2 | 2026-11-19 | An object rule G on hosted lenses. | "RULE G HOLDS ON HOSTED LENSES / RULE G HOLDS ON HOSTED LENSES" | KiDS-N s -0.47 +- 0.14 vs KiDS-S +1.51 +- 0.25 | closure_2026_11_19/SLS2_object_rule_hosted_lenses/RESULT.md:8, :38 |
| SLS3 | 2026-11-20 | Neighbours with measured redshifts in GAMA. | "NO POWER / NO POWER" (regional split and s) | | closure_2026_11_19/SLS3_specz_neighbours_gama/RESULT.md:8-11 |
| SLS4 | 2026-11-20 | Measured-redshift neighbours over the northern KiDS strip (DESI + GAMA). | "NOT SEPARATED, NOT ROBUST / NOT SEPARATED, NOT ROBUST" | s = +0.188 +- 0.524 / +0.184 +- 0.523 | closure_2026_11_19/SLS4_specz_neighbours_desi/RESULT.md:8-10 |
| NFS1 | 2026-11-19 | The adopted action's own field equation around a galaxy with neighbours. | "TOTAL FIELD / TOTAL FIELD"; environment trend "REPRODUCES / REPRODUCES" flagged "NOT ROBUST" | s_stack -0.20 / -0.20; needed about 0.8 (gap ~6 sigma) | closure_2026_11_19/NFS1_neighbour_field_solve/RESULT.md:63-68, :71-73 |
| KXR1 | 2026-11-19 | (see section 3) | NO VERDICT, both tests | | closure_2026_11_19/KXR1_kids_stack_replication/RESULT.md:1 |
| LTP1 | 2026-11-19 | Sealed prediction for isolated late-type lensing. | sealed: "A = 1.00 on each footing" | window [0.891, 1.122] | closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md:3, :12-20 |
| Scorecard rows 11-13, 25 | 2026-11-13 | KiDS rows and amplitude. | 11 "PASSES"; 12, 13 "NOT GRADED FOR THIS FORM"; 25 "NO POWER" | | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:129-131, :146 |
| README summary | 2026-11-15 | Weak-lensing amplitude. | "raw KiDS excludes it at 3σ as frozen, and it reads as a tension once the reference run's noise is corrected" | | README.md:89-90 |

**(c) What an answer must satisfy.** NFS1: a second rule "must make each galaxy's halo an additive, object-carried
source" adding linearly through Poisson, "with no merging by the J(Y) non-linearity" (NFS1 RESULT.md:71-76). SLS1's
design constraint: it "must not depend on M_b inside 10.75-11.0" (SLS1 RESULT.md:56). SLR1 W2: "KiDS rejects 5.41 at
+4.85 / +4.93 sigma" for the halo amount (SLR1 REQUIREMENTS.md:18).

**(d) Marked open.** LTP1 awaits stacks; SLS1 H4, KXR1 NO VERDICT; SLS3 NO POWER; RSC1 lists rows 12 and 13 as "not graded
for the adopted rule" (RSC1 RESULT.md:24, :55-56).

---

## 7. The Milky Way outer rotation curve (Gaia DR3 slope; sealed DR4 predictions)

Sealed files are reported as they read; nothing here alters them. The Gaia DR4 predictions are scored as frozen when
the data arrive (2026-12-02). They are context for this handoff, not something to re-derive or re-tune.

**(a) The problem.** On DR3 (Ou+24 with Jiao+23) form B's 15-27.5 kpc slope reads Z -3.63 / -3.90; measured decline about
-0.32 against the law's sealed -0.148 / -0.136 (prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md:62-66).
"Said against interest ... on Gaia DR3 a fitted NFW halo scores better than form B" (STANDING.md:124-125). DR4 is listed
for 2 December 2026 (STANDING.md:116).

**(b) Lanes and seals.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| CFG553 seal via owner 2026-11-24b | 2026-11-24 | Seal form B (CFG553 RM-v rows) against an NFW fitted to Ou+24. | labels FRAMEWORK-SUPPORTED, FRAMEWORK-EXCLUDED, BOTH EXCLUDED, NOT DIAGNOSTIC; wording "FRAMEWORK-SUPPORTED vs the NFW fitted to DR3", never "confirmed" | slope -0.148 / -0.136 sealed; "expected to read against form B" | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md:24, :36-43, :62-66 |
| MWB1 | 2026-11-24 | Build and self-test the DR4 scorer; DR3 rehearsal (NON-SCORING). | "READY, with one finding against the seal's own wording"; "C7 FAILED AS FROZEN" | external field a dipole, V shifts -3.44 % / +3.33 % at 60 kpc (canonical; alt -3.17 / +3.07); DR3 P2 vector "NOT DIAGNOSTIC" (chi^2 8.3 / 7.9 vs NFW 6.6) | closure_2026_11_24/MWB1_milky_way_dr4_scorer/README.md:8, :15-19, :31 |
| SB1 | 2026-11-25 | Self-built curve from Ou's catalogue, DR3 gate before DR4. | "GATE PASS"; "MUTATE bites" | chi^2/N 0.72; SB1 slope -0.354 +- 0.162 against form B's sealed -0.148 / -0.136 and NFW -0.174 | closure_2026_11_25/SB1_self_built_dr4_curve/RESULT.md:17-19, :27-30 |
| SB1 A2 | 2026-11-28 | Correction of an error in the sealed code's DR4 path. | records "one error in the sealed code's DR4 path ... names a corrected copy (A2.10)" | | closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md:1-6 |
| SBP1 v1.1 DR3 compare | 2026-11-25 | Post hoc, informational chi^2 against DR3. | "(post hoc, informational; the NFW was fitted to these data, form B was not)" | form B canonical 134.1, alt 33.3, NFW 24.9 (chi2, 2 % floor) | closure_2026_11_25/SBP1_seal_paper/SBP1_dr3_compare.out:1-4 |
| LFL1 | 2026-11-28 | Like-for-like: form B against a halo predicted in advance (four masses), DR3 rehearsal NON-SCORING. | "LEVEL" (all four curve x footing cells); "It cannot read FORM B PREFERRED" inside 27 kpc | Delta -0.40 / -0.02 (Ou+24), -0.63 / -0.88 (Eilers+19) | closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md:1, :23-26, :41-43 |
| STANDING correction | 2026-11-29 | Synthetic curve at another allowed normalization. | "FORM B PREFERRED on both calibrations under the registered rule"; "The actual DR3 rehearsal gives LEVEL." | | STANDING.md:130-132; README.md:46-48 |
| DR4LP1 / owner 2026-11-28 | 2026-11-28 | Last pre-data items: escape speed, star clusters, naming rule, predicted halo. | escape speed "registered as information, not scored"; clusters "not computed, not scored"; predicted halo "carries no label and no weight" | escape from 30 kpc to infinity 490 / 507 vs NFW reference 451 km/s | prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md:25-44, :114 |
| Scorecard rows 27-34 | 2026-11-13 | Milky Way rows. | 27, 28 "DEPENDS ON AN UNTESTED ASSUMPTION"; 29-34 "EQUALS THE LAW" | DESI DR2 "9 of 12" | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:149-156 |

**(c) What an answer must satisfy.** As sealed: CFG553's rules verbatim, per row x footing, never pooled
(OWNER_DECISION_2026-11-24b...:36-39). LFL1: form B's best outcome inside 27 kpc "is a tie"; its footings reproduce
predicted haloes at 0.85e12 (canonical) and 1.17e12 (alt) (LFL1 RESULT.md:41-48).

**(d) Marked open.** "The case where the NSS-off rung itself is not built ... it is left to the owner"
(OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md:147-150). MWB1's external-field figure is an "Algebraic estimate, not
a QUMOND solve" (MWB1 README.md:19). Vertical structure, local density, Oort constants, K_z: "none is scored"
(STANDING.md:177).

---

## 8. Wide binaries, Solar System, external field rules, the Oort cloud

**(a) The problem.** v3s wide binaries are screened and Newtonian; "Through the frozen pipeline v3s and Newton are not
separable" (STANDING.md:167-169). "A Newtonian sky is survival for the adopted theory, never confirmation" (STANDING.md:175-176).
Form B's "no external field effect" is "rule 5's choice, not a consequence of the action"
(closure_2026_11_19/EFR1R_blind_external_field_rules/RESULT_BLIND.md:14).

**(b) Items.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| CQ2 / DR4 addendum | 2026-11-04/15 | Sealed v3s wide-binary prediction and its scoring. | "v3s wide binaries are screened and Newtonian" | Arm A floor 1.1614 / 1.1917 (law-first anchor, not the adopted theory) | STANDING.md:167-172 |
| DR4 fallback | 2026-11-24 | Rule if the seed-mean sweep cannot finish. | "UNDECIDED, which is 'not survival, not exclusion'" | | STANDING.md:118-120 |
| Scorecard row 38 | 2026-11-13 | Wide binaries. | "EQUALS THE LAW" | "Can kill the adopted theory, cannot confirm it." | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:161 |
| Scorecard row 2 | 2026-11-13 | Solar System. | "EQUALS THE LAW" | "Carried, not recomputed." | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:118 |
| EFR1 | 2026-11-19 | External-field rule search for row 36. | "NO EXTERNAL-FIELD RULE FIXES ROW 36 (both footings)" | see section 5 | closure_2026_11_19/EFR1_external_field_rule_search/RESULT.md:1 |
| EFR1R R1 | 2026-11-19 | External field everywhere, forced by the static limit. | "FAILS" (breaks rows 35, 37) | | closure_2026_11_19/EFR1R_blind_external_field_rules/RESULT_BLIND.md:22 |
| EFR1R R2 | 2026-11-19 | Hosted Newtonian, forced by the dust identity. | "FAILS" | | closure_2026_11_19/EFR1R_blind_external_field_rules/RESULT_BLIND.md:23 |
| NFS1 | 2026-11-19 | Full static-limit field equation with neighbours. | "TOTAL FIELD / TOTAL FIELD" | see section 6 | closure_2026_11_19/NFS1_neighbour_field_solve/RESULT.md:63 |
| VNT1 | 2026-11-20 | Can the VNT24 Oort-cloud / detached-disk test see form B? | "PASS on both footings: the test cannot bite form B's screened Solar-System field. Survival, never evidence for the framework." | S2 3.38e-04 / 2.45e-04, S3 5.00e-04 / 4.50e-04; mutation FAIL | closure_2026_11_20/VNT1_oort_comets_form_b/RESULT.md:3, :12-13 |
| MWB1 C7 | 2026-11-24 | Actual-field external field on the Milky Way curve. | "C7 FAILED AS FROZEN" (amendment A1) | dipole up to -3.44 / +3.33 % at 60 kpc | closure_2026_11_24/MWB1_milky_way_dr4_scorer/README.md:15-19 |
| k04 F5 | 2026-09 | Four-form a0 at 2 kAU. | (part of k04: "Not a derivation") | delta gamma_v -0.019 / -0.015, about 1 sigma for DR4 | kappa_closure/README.md:51 |
| Predictions scorecard "EFE slopes" | (pre-11-12) | Registered EFE slopes. | "FAILED" | +0.0033 +- 0.0304 (4.5 sigma against); +0.0800 +- 0.0467 (3.9 sigma against) | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:77 |
| Predictions scorecard Cassini / Saturn | (pre-11-12) | Cassini quadrupole; Saturn anomaly. | "FAILED" (both) | 3.762 / 4.962 times the ceiling; 6.44 / 7.63 times | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:86, :172 |

**(c) What an answer must satisfy.** DR4 "can exclude v3s's screening from above. It cannot confirm it" (STANDING.md:176).
VNT1 "rests entirely on v3s's screened solve ... form B's Solar-System row stays 'carried, not recomputed'" (VNT1
RESULT.md:29-31).

**(d) Marked open.** The two pre-data items listed open on 2026-11-15 (seed-mean wiring, CQ2 under the Pi^6 blend)
"neither has landed" as of that addendum (STANDING.md:178-179); Revision 13 says it does not re-audit them
(STANDING.md:133-134).

---

## 9. Early black-hole seeds / QSO1 and the "second law" search (non-joint parts)

**(a) The problem.** A2744-QSO1 at z = 7.0451 with log M_BH 7.7 +- 0.3 (dynamical)
(closure_2026_11_19/QSG1_qso1_raw_data_stronghold/RESULT.md:12-14). Form B's cosmology inherits LCDM's seed timing
(closure_2026_11_19/QSG2_form_b_seed_timing/RESULT.md:9-14).

**(b) Lanes.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| QSG1 | 2026-11-19 | Raw-data pin of QSO1 and LCDM stronghold audit. | "NOT A STRONGHOLD" | | closure_2026_11_19/QSG1_qso1_raw_data_stronghold/RESULT.md:86 |
| QSG2 | 2026-11-19 | Seed timing under form B. | "TIMING MET; vs LCDM TIED" (both footings, all three channels) | sigma_8 0.8405 / 0.8429 vs 0.8119 | closure_2026_11_19/QSG2_form_b_seed_timing/RESULT.md:1, :9-12 |
| QSG3 | 2026-11-19 | Can the clock's central fold seed a black hole? | "H-FOLD EXCLUDED / H-FOLD EXCLUDED (canonical / alt). NOT ADOPTED." | polarization charge inside 1 pc at most 671 / 815 Msun | closure_2026_11_19/QSG3_clock_fold_seed/RESULT.md:10-14 |
| QSG3R (blind) | 2026-11-19 | Blind twin of QSG3. | "H-FOLD EXCLUDED / H-FOLD EXCLUDED (canonical / alt). NOT ADOPTED." | best case 1.0e-3 of what is needed | closure_2026_11_19/QSG3R_blind_fold_seed/RESULT.md:9-13 |
| QSG4 | 2026-11-19 | Escape routes past QSG3 (dust core, dissipative folds, fold as trigger). | "H-FOLD+ EXCLUDED / H-FOLD+ EXCLUDED (canonical / alt). NOT ADOPTED."; E1-E3 "ROUTE CLOSED" | E1 needs mu_K = 8.6e14 to 1.7e11 per Mpc | closure_2026_11_19/QSG4_fold_seed_escape_routes/RESULT.md:12-18 |
| HSD1 | 2026-11-20 | The law's floor mass making heavy seeds LCDM's route does not. | "ALLOWED ONLY IF the seed-making fraction ... lies in [1.4e-6, 6.0e-2] ...; NOT ADOPTED" (alt window [1.3e-6, 5.9e-2]) | Newton gives [5.6e-6, 7.2e-2]: "The window is LCDM's own." | closure_2026_11_20/HSD1_law_floor_heavy_seeds/RESULT.md:12-16 |
| HSD2 | 2026-11-20 | Settling heat as a native H2 suppressor. | "ALLOWED ONLY IF the whole halo's deep-well settling energy lands only on the central 1e6 Msun of gas, timed to its collapse (NOT ADOPTED). vs LCDM: SAME heavy seeds" | clusters allow eps_h <= 0.0126; needed >= 0.28-0.31, "22 times too little" | closure_2026_11_20/HSD2_settling_heat_h2_suppression/RESULT.md:9-15 |
| SLS1 | 2026-11-19 | (section 6) property carrying the early-type excess. | CARRIES PART / NO POWER / NO VERDICT | | closure_2026_11_19/SLS1_second_law_lensing_search/RESULT.md:18-21 |
| SLR1 | 2026-11-20 | Frozen requirement sheet for any second law. | three walls W1 constant, W2 amount, W3 compactness | W3: 671 / 815 Msun inside 1 pc | closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:13-19 |

**(c) What an answer must satisfy.** QSG2: "The design constraint on the second law is coldness. The clock must stay cold
on minihalo scales from horizon entry" (RESULT.md:15-16). SLR1 rows a second law must keep, H1-H6 (CMB share; dust-like by
z_on >= 5e4; BBN stiff phase <= 0.067 of radiation; seeds; growth / CMB lensing; late power T^2 >= 0.835)
(REQUIREMENTS.md:21-30).

**(d) Marked open.** No file found that marks a QSO1 item OPEN beyond the NOT ADOPTED candidates; SLS1 H4 NO VERDICT.

---

## 10. Cosmology: CMB, growth, DESI dark energy and a0(z), forest gates, BBN

**(a) The problem.** The CMB peaks, CMB lensing and growth "hold by construction, because the share is fitted to the CMB"
(README.md:85-86). The Lyman-alpha forest fails "for the form as adopted with the law's layout at every radius"
(README.md:87-88). MUSE a0(z) slope 0.4262 +- 0.0806 per unit z against form B's histories 0.003-0.056 (CSA1 RESULT.md:30).

**(b) Lanes.**

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| CSA1 peaks | 2026-11-19 | One pipeline, one rulebook for LCDM and form B on the CMB. | peak heights "SHARED"; lensing amplitude "SHARED (claim HOLDS on both)" | X 5.214 +- 0.058; A_L 1.0033 | closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md:22, :24 |
| CSA1 BAO | 2026-11-19 | BAO prediction, no refit. | "SHARED (H0 free); tied form B: LCDM STRONGER" | tied B5: 3.29 sigma, FAILS | closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md:27 |
| CSA1 H0 | 2026-11-19 | H0 against SH0ES. | "SHARED: both FAIL (> 3 sigma); the tied form is further off" | 3.70 sigma; tied 5.42 sigma | closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md:28 |
| CSA1 DE history | 2026-11-19 | Late-time dark-energy history, BAO + DES5. | "NOT SEPARATED" | thawing Delta AIC -5.65 | closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md:29 |
| CSA1 a0(z) | 2026-11-19 | a0(z) from the history against MUSE. | "form B's own cross-check FAILS (design constraint)" | pull 4.6-6.2 | closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md:30 |
| A0R1 | 2026-11-19 | Re-anchor a0 on the framework's own CMB fit; does SPARC accept it? | canonical "PREFERRED"; alt "NOT SEPARATED"; S2 "NOT SEPARATED" | S1 0.1359 -> 0.1352 canonical; a0* = 1.132e-10 +- 0.072e-10 | closure_2026_11_19/A0R1_a0_reanchor_check/RESULT.md:12-20 |
| MSA1 | 2026-11-19 | a0(z) on MSA-3D JWST discs, 0.57 < z < 1.69. | "NO VERDICT" (all four cases, both footings) | +0.088 +- 0.019 / +0.075 +- 0.018 dex; slope -1.42 +- 0.74 | closure_2026_11_19/MSA1_msa3d_jwst_discs_a0z/RESULT.md:3-15 |
| CBK1 (MBS1 R4.1) | 2026-11-21 | Dark energy converted into new halo mass. | "EXCLUDED BY DESI" | 15.2 / 12.6 / 14.6 sigma (Pantheon+ / Union3 / DESY5); all 36 cases >= 9.64 sigma | closure_2026_11_21/MBS1_what_the_mechanism_must_be/REQUIREMENTS.md:81 |
| DEX1 | 2026-11-21 | A dark-energy exchange term to pay the switch's energy. | (i) "NOT CONSTRUCTIBLE"; (ii-a) "EXISTS BUT BREAKS THE STATIC LAW"; (ii-b) "EXCHANGE TERM EXISTS (healthy, DESI-safe)"; (iii) "NOT CONSTRUCTIBLE" | needs 1 + w >= 6.6e-5 / 6.3e-5 at the switch; "not for an exact cosmological constant"; momentum part "not covered and was not graded" | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:15-18, :27-28 |
| HYF1 | 2026-11-21 | Hybrid junction on the forest at caustics 2 and 3. | "HYBRID HOLDS THE FOREST AT CAUSTIC 2"; "... AT CAUSTIC 3" | H3 D 0.063466 / 0.07499 against a line of 4 | closure_2026_11_21/HYF1_hybrid_junction_forest/RESULT.md:16-17 |
| EFD1 forest | 2026-11-23 | Small-scale boost for dwarfs on the forest. | "FOREST BROKEN" | D ~ 26,000 vs gate 4 | closure_2026_11_21/EFD1_earlier_dwarf_formation/RESULT.md:17, :25 |
| A78 (BBN) | 2026-10-22 | BBN bound on beta (stiffness). | "0 < β < 0.02798" and "1 < Λ_bare/Λ_obs < 1.0613"; rho_crit footing "excluded at ≈8σ" | |Delta N_eff| <= 0.30 | STANDING.md:222-225 |
| SLR1 H3 / W1 | 2026-11-20 | BBN requirement on the stiff phase. | "stiff phase <= 0.067 of radiation" | mu_K >= 8.89e6 per Mpc (BBN) | closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:17, :27 |
| Scorecard rows 21-26 | 2026-11-13 | Forest and cosmology. | 21 "PASSES TRIVIALLY"; 22 "PASSES"; 23 "PASSES TRIVIALLY"; 24 "PASSES TRIVIALLY"; 25 "NO POWER"; 26 "EQUALS THE LAW" | | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:141-147 |
| RSC1 class G | 2026-11-29 | Rows 21, 22, 24 under the adopted rule 6. | 21 "2.87 PASS / 6.37 FAIL"; 22 "HOLDS / HOLDS"; 24 "HOLDS / NO VERDICT (C5 TENSION, d_cold 4.85)" | 22: 0.512 / 0.691 against 4 | closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md:35-37 |

**(c) What an answer must satisfy.** SLR1 H1-H6 (section 9 (c)); H5: "the law's phantom off on the linear web (F_web <=
0.0048 / 0.0044)" (REQUIREMENTS.md:29). DEX1: any exchange must use a rolling dark energy, "An exact Lambda cannot pay"
(RESULT.md:25-26). XI band [-0.0035, +0.0011] (MBS1 REQUIREMENTS.md:81 context; DEX1 RESULT.md:22-23).

**(d) Marked open.** CSA1 curvature "NOT RUN"; low-ell "NO POWER (shared defect)" (CSA1 RESULT.md:25-26). MSA1 NO VERDICT;
a0(z) shape row "has no power" (MSA1 RESULT.md:12). DEX1 momentum part not graded. RSC1 row 24 alt NO VERDICT.

---

## 11. Unification / Standard Model bridge / fine structure / "why 4"

Only what STANDING.md and README.md say. The folders behind these rows are not under `sources/`.

| item or lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt where given | source file:line |
|---|---|---|---|---|---|
| Standard-Model / particle numerology | (section 4 "Closed — do not reopen without new physics") | SM parameters from Z. | "number-field obstruction: Z carries √π (transcendental), all flavour data algebraic → structurally gauge-blind" | | STANDING.md:1148, :1155 |
| project_atomos | 2026-07-29 | Exhaustive SM parameter search. | "**null**" | DOI 10.5281/zenodo.21654272 | README.md:536 |
| Z numerology | | Expressions matching a0. | "Z carries no geometry" | 9,912 expressions match at ±16 %; Z carries one bit beyond kappa | README.md:537 |
| Omega_Lambda = 32pi/147 | 2026-10-22 | | "numerology" | 65 hits at 0.11 sigma in a 260k-form pool; 3.82 sigma from DESI fit | STANDING.md:227-228 |
| "why 4" (k05) | 2026-09 | Is 32 pi special? | "32π has no geometric content beyond the integer 4" | 1/kappa^2 = 4 | kappa_closure/README.md:62, :68 |
| Unification search | 2026-11-01 | | "The unification search stops. Only the owner can reopen T, for a new forced kernel that's a₀-free." | | rebuild_2026_10_22/OWNER_DECISION_2026-11-01_T_ONLY.md:11 |
| March-June 2026 SM papers | 2026-03 | "The Complete Standard Model from Geometry", "A Beautifully Geometric Universe" | labelled "AI Slop" in the DOI index | | README.md:992-993 |

---

## 12. The registered-prediction count

**(a) Source.** predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:9: "**No registered prediction has come true.** Of
the 115 rows and row groups below: 41 not yet tested, 20 post-dictions, 14 retired or withdrawn, 17 undecided, 12 failed,
11 consistent but not distinctive, 0 came true." Not re-counted since (STANDING.md:147-148; README.md:58).

**(b) The 12 FAILED rows.**

| item or lane id | date | what was registered | verdict word, VERBATIM | the number(s) that decide it | source file:line |
|---|---|---|---|---|---|
| row 7 | | orbit anisotropy beta(2 to 5 R500) > 0.5 | FAILED | G206: 0.438 +- 0.014, excluded at 4.4 sigma; data pre-existing | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:36 |
| row 16 | | gas rise holds in every X-COP cluster | FAILED | fired on ZW1215 at 9.8 sigma; 11 of 12 hold | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:45 |
| row 27 | | velocity-domain a0, "6 per cent agreement" | FAILED | D02 ratio 0.44 to 0.52 | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:56 |
| EFE slopes | | -0.1348; -0.1006 | FAILED | +0.0033 +- 0.0304 (4.5 sigma against); +0.0800 +- 0.0467 (3.9 sigma against) | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:77 |
| TC5-03/04, L4-15/16 | | cluster slope +0.938; extra mass rising outward | FAILED | -0.149; X-COP needs falling extra mass, 12 of 12, slope -0.366 +- 0.077 | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:85 |
| TC4-01, ET-B1 | | Cassini quadrupole | FAILED | 3.762 / 4.962 times the ceiling | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:86 |
| H044 | 09-15 | satellite cap sets the dispersion | FAILED | capped satellites observed 3.1 times above | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:112 |
| G035 | | dust relaxes to its target | FAILED | KILL (0.28 to 1.06) | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:160 |
| G057 table | | phantom gives 0.6 to 1.3 of X-COP mass | FAILED | 0 of 12 in band | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:162 |
| Kepler-grade P1 | | temperature-ratio exponent 1/2 or 1 | FAILED | G104: +0.210 +- 0.161 | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:167 |
| Kepler-grade P2 to P5 | | dust never negative; rank > 0.7; gas slope; collapse | FAILED | 34 of 292 bins negative; 0.542; +0.235; 0.313 dex | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:168 |
| L233-V2, gemini38 | | Saturn anomaly | FAILED | L243: 6.44 / 7.63 times the Cassini quadrupole | predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md:172 |

**A later audit (2026-11-29).** The 19 entries classed "consistent, not distinctive" were audited. One meets the
scorecard's written definition by the letter: an ALMA sensitivity forecast for one disc, in which the law plays no part.
One (the Milky Way mass at 73 kpc) cannot be decided. The other 17 fail the definition. The headline stands
(closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md, section 6).

---

## Scorecard as of the newest file

The newest scorecard with words is `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` (45 rows, the same on both
footings; README.md:91-93). The newest file touching it is RSC1 (2026-11-29), which "changes no scorecard word" and
classes each row under the adopted rule 6 (closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md:4-5, :15-27). README's
count: "EQUALS THE LAW 14; NO POWER 8; NOT GRADED FOR THIS FORM 6; DEPENDS ON AN UNTESTED ASSUMPTION 6; PASSES TRIVIALLY 5;
PASSES 3; FAILS 2; FAILS ON COVERAGE ONLY 1" (README.md:92-93). The "completed form" word of each row, copied:

| # | row | completed-form word, VERBATIM | source file:line |
|---|---|---|---|
| 1 | SPARC rotation curves | EQUALS THE LAW | closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md:117 |
| 2 | Solar System | EQUALS THE LAW | ...SCORECARD.md:118 |
| 3 | What is not baryons, by shape | EQUALS THE LAW | ...SCORECARD.md:119 |
| 4 | Massive SPARC spirals | EQUALS THE LAW | ...SCORECARD.md:120 |
| 5 | RC100 coverage at 2.2 R_e | FAILS ON COVERAGE ONLY | ...SCORECARD.md:122 |
| 6 | RC100 discs under the reference layout | NO POWER | ...SCORECARD.md:123 |
| 7 | Resolved z about 2 discs above v* | NO POWER | ...SCORECARD.md:124 |
| 8 | Resolved discs below v* | DEPENDS ON AN UNTESTED ASSUMPTION | ...SCORECARD.md:125 |
| 9 | ALPAKA ring curves | NO POWER | ...SCORECARD.md:126 |
| 10 | ALMA limit on one disc | NO POWER | ...SCORECARD.md:127 |
| 11 | KiDS early-type lenses at 1.6 R_h (G4) | PASSES | ...SCORECARD.md:129 |
| 12 | KiDS by type, neighbours modelled | NOT GRADED FOR THIS FORM | ...SCORECARD.md:130 |
| 13 | KiDS host-free lenses | NOT GRADED FOR THIS FORM | ...SCORECARD.md:131 |
| 14 | X-COP amount, one-sided ceiling | PASSES TRIVIALLY | ...SCORECARD.md:133 |
| 15 | X-COP amount, two-sided | DEPENDS ON AN UNTESTED ASSUMPTION | ...SCORECARD.md:134 |
| 16 | X-COP radial shape | PASSES TRIVIALLY | ...SCORECARD.md:135 |
| 17 | Groups, f_ret at R500 | NO POWER | ...SCORECARD.md:136 |
| 18 | Groups to turnaround | NO POWER | ...SCORECARD.md:137 |
| 19 | The Bullet | DEPENDS ON AN UNTESTED ASSUMPTION | ...SCORECARD.md:138 |
| 20 | Outer cluster shear | FAILS | ...SCORECARD.md:139 |
| 21 | Forest at matter level | PASSES TRIVIALLY | ...SCORECARD.md:141 |
| 22 | Forest at flux level | PASSES | ...SCORECARD.md:142 |
| 23 | CMB peaks, CMB lensing, growth | PASSES TRIVIALLY | ...SCORECARD.md:144 |
| 24 | Matter-power redistribution | PASSES TRIVIALLY | ...SCORECARD.md:145 |
| 25 | Weak-lensing amplitude | NO POWER | ...SCORECARD.md:146 |
| 26 | Flat a0 at z 2.33 | EQUALS THE LAW | ...SCORECARD.md:147 |
| 27 | Halo stars directly, 20 to 80 kpc | DEPENDS ON AN UNTESTED ASSUMPTION | ...SCORECARD.md:149 |
| 28 | Halo stars with the slope from RR Lyrae | DEPENDS ON AN UNTESTED ASSUMPTION | ...SCORECARD.md:150 |
| 29 | DESI shape-measuring curves | EQUALS THE LAW | ...SCORECARD.md:151 |
| 30 | Outer masses, 100 kpc and beyond | EQUALS THE LAW | ...SCORECARD.md:152 |
| 31 | DESI DR2 enclosed-mass profile | EQUALS THE LAW | ...SCORECARD.md:153 |
| 32 | Inner stellar mass the curve needs | EQUALS THE LAW | ...SCORECARD.md:154 |
| 33 | Hot halo gas | EQUALS THE LAW | ...SCORECARD.md:155 |
| 34 | LMC reflex | EQUALS THE LAW | ...SCORECARD.md:156 |
| 35 | MW ultra-faints, M31 bright dwarfs | NO POWER | ...SCORECARD.md:158 |
| 36 | DF2, DF4, NGC 147, IC 1613 | FAILS | ...SCORECARD.md:159 |
| 37 | Coma UDGs, MW classical dwarfs | PASSES | ...SCORECARD.md:160 |
| 38 | Wide binaries (Gaia DR4) | EQUALS THE LAW | ...SCORECARD.md:161 |
| 39 | Euclid lenses at the law's ceiling | EQUALS THE LAW | ...SCORECARD.md:163 |
| 40 | Wide lenses break the ceiling | DEPENDS ON AN UNTESTED ASSUMPTION | ...SCORECARD.md:164 |
| 41 | Wide-lens extra mass as hot gas | EQUALS THE LAW | ...SCORECARD.md:165 |
| 42 | kappa = 1/2 | NOT GRADED FOR THIS FORM | ...SCORECARD.md:167 |
| 43 | The share 5.41 | NOT GRADED FOR THIS FORM | ...SCORECARD.md:168 |
| 44 | f | NOT GRADED FOR THIS FORM | ...SCORECARD.md:169 |
| 45 | R_fold | NOT GRADED FOR THIS FORM | ...SCORECARD.md:170 |

**RSC1 (2026-11-29) readings of the rows graded with the adopted third-caustic layout** (class G; no scorecard word
changed): row 5 "unchanged: FAILS ON COVERAGE ONLY"; row 11 "PASS / PASS (+0.57 / +1.04)"; row 21 "2.87 PASS / 6.37 FAIL";
row 22 "HOLDS / HOLDS, 0.512 (0.049) / 0.691 (0.052) against 4" and the charge-conserving layout "FAILS THE FOREST
(caustic 3)"; row 24 "HOLDS / NO VERDICT (C5 TENSION, d_cold 4.85)"; row 25 "ROW FAILS WITH THE EXACT JUNCTION" on both;
row 30 median pulls +1.40 and +0.75 / +1.47 and +0.86, "a post hoc reading"
(closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md:31-39). Classes canonical / alt: U 12 / 12, G 7 / 7, L 12 / 12,
L* 1 / 5, N 8 / 4, NP 5 / 5 (RESULT.md:17-22). Rows classed N (not graded for the adopted rule): 12, 13, 35, 36, 37, 39,
40, 41 canonical; 12, 13, 35, 36 alt (RESULT.md:24).

---

## Where sources disagree or are unclear

1. **Milky Way "only a tie".** LFL1 (2026-11-28) says inside 27 kpc the test "cannot read FORM B PREFERRED"
   (closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md:41-43). STANDING and README (correction, 2026-11-29) say a
   synthetic curve at another allowed normalization gives "FORM B PREFERRED on both calibrations" (STANDING.md:130-132;
   README.md:46-48). The later correction governs by the README's own rule; LFL1's file is unedited.
2. **Scorecard rows 21, 24 and 25 under rule 6.** CJ1 (candidate crossing-speed joint, NOT ADOPTED) reads 21 and 24
   PASSES TRIVIALLY and 25 NO POWER; RSC1 under the adopted third-caustic rule reports 21 "6.37 FAIL" on alt, 24 "NO
   VERDICT" on alt and 25 "ROW FAILS WITH THE EXACT JUNCTION". RSC1 says it changes no scorecard word, so the official
   words are still CJ1's.
3. **"T LOCATED, NOT DERIVED"** is about the switch threshold T, not kappa (section 1).
4. **"DE conversion EXCLUDED BY DESI" vs DEX1.** These are different constructions: CBK1 (dark energy into new halo mass)
   reads EXCLUDED BY DESI; DEX1 (an exchange term paying the switch's energy) reads "EXCHANGE TERM EXISTS (healthy,
   DESI-safe)" for a rolling dark energy only.
5. **Rule 5 / star clusters.** The 2026-11-28 decision corrected a draft that had read rule 5 as Newtonian for star
   clusters; neither reading was computed (OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md:140-141).
6. **Not found on the record:** a lane that tries to derive rule 5 from the v3s action directly; a result file for the
   last pre-data Gaia items (their content is in the owner decision files). The isolated-lens result ILC1 is filed under
   `closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/RESULT.md`.

kappa = 1/2 and the share 5.41 are FITTED. Rule 5 and rule 6 are rules, not solutions of the action.
