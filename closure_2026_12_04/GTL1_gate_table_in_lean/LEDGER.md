# GTL1 LEDGER: form B's gate table G0-G15, row by row, per footing

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. kappa = 1/2 and the share 5.41 are FITTED.
> Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a
> particle. This ledger computes no new physics, relabels nothing and adopts nothing.

Sources read at origin **21899674e4** (`git show <commit>:<path>`); every number below is a fact in `gtl1_facts.json`
with its `path:line`, verbatim excerpt and the file's sha256. Margins are from `gtl1_margins.out`. Lean theorem names
are in `GateTable.lean` (namespace `GTL1`) unless prefixed `FBL1.` (`closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean`)
or `DR4RES1.` (`closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean`), which are cited, compiled here unchanged, and
whose twins in their own `_MUTATE.lean` files fail (`gtl1_twins.out`). "Twin bites" for a GTL1 theorem refers to its
`TWIN_` declaration in `GateTable_MUTATE.lean`; all 46 fail as planted.

Short source names: ARA3 = `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md`; ARA2 =
`closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md`; TABLE = ARA3's `formB_full_gates/TABLE.md`;
C6 = `covariant_push_2026_10_22/C6_literal_cassini/README.md`; V3X = `rebuild_2026_10_22/V3X_v3s_close_undecided/README.md`;
V3W / V3WC = `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md` / `FROZEN_CRITERIA.md`; CF = `closure_2026_11_06/CLOSURE_FINAL.md`;
C8 = `covariant_push_2026_10_22/C8_instantaneous/README.md`; V3SF = `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md`;
D10 = `doors_push_2026_10_22/D10_native_Lstar/README.md`; FT = `closure_2026_11_07/FINAL_THEORY_2026_11_07.md`;
OD = `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md`; FBR / FBRC = `closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md` /
`FROZEN_CRITERIA.md`; HFG = `closure_2026_12_04/HFG1_host_free_g11a_own_errors/RESULT.md`; OTA / OTAC =
`closure_2026_11_14/OTA1_outer_share_to_turnaround/RESULT.md` / `FROZEN_CRITERIA.md`; MWD = `closure_2026_12_03/MWD1_milky_way_decision_design/RESULT.md`.

## The ledger

| gate | footing | word in the record | frozen line | number | margin to the line (own units; ratio number / line) | lane word | Lean theorem, or why none | twin bites |
|---|---|---|---|---|---|---|---|---|
| G0 | canonical | FAILS | TABLE:25-27 reading rule (a gate FAILS if a sub-row FAILS) | G0a PASSES, G0b FAILS | one FAILS sub-row; G0b would have to read PASSES | CERTIFIED (aggregation) | `G0_canonical_word` | yes |
| G0 | alt | FAILS | as canonical | as canonical | as canonical | CERTIFIED (aggregation) | `G0_alt_word` | yes |
| G0a | canonical | PASSES | ARA3:38 "the action is written and its static weak-field limit is derived, not assumed" | sympy residuals <= 7e-40 (no line on that number) | - | NOT AN ARITHMETIC ROW | a derivation; a certificate needs the covariant field equations and their static reduction formalised. Lean elsewhere: `closure_2026_11_20/FBC1_form_b_whole_theory_certificate/FBC1.lean` covers the law's algebra (mu_K = 0, gamma_L = 0), not the covariant equations | - |
| G0a | alt | PASSES | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G0b | canonical | FAILS | ARA3:38 (rules 5 and 6 are not solutions of the action) | JCL1: NOT CONSTRUCTIBLE; FBR1 `G0B_AT_P9.md`: FAILS AT P9 TOO | - (no number decides it) | NOT AN ARITHMETIC ROW | a not-constructible statement. Lean elsewhere covers its logic: `closure_2026_11_28/JCL1_joint_closure_statement/JCL1.lean` (which hypotheses each no-go route uses), `closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1.lean` (skeleton) | - |
| G0b | alt | FAILS | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G1 | canonical | PASSES | ARA3:39 \|Q2\| <= 5.2e-27 s^-2, with a second calculation | C6:40 max 1.86e-34 (24 pc); V3X:60 Richardson 1.60865e-34, Route F 1.60875e-34; CF:65 moving-Sun Cassini 0.063 of its line | 5.2e-27 s^-2 below; ratio 3.58e-8 (second route 3.09e-8); Cassini 0.937 below, 0.063 | CERTIFIED | `G1_canonical`. Carried preconditions: computed for v3s's own field equations; g_ext not exactly 1.778e-10 and C6's float-rounding check C2 (TABLE:40) | yes |
| G1 | alt | PASSES | as canonical | C6:40 1.58e-34; V3X:61 1.36859e-34 / 1.36898e-34; Cassini 0.063 | 5.2e-27 below; ratio 3.04e-8 (2.63e-8); 0.063 | CERTIFIED | `G1_alt` (same preconditions) | yes |
| G2 | canonical | FAILS | ARA3:40 gamma_v inside 1.1614-1.1814 | C6:47 gamma_v - 1 = 8.1e-6 (24 pc; one number for both footings) | 0.1614 below the band's low edge; (gamma_v - 1) / (lo - 1) = 5.0e-5: gamma_v - 1 must rise x 1.99e4, to >= 0.1614 | CERTIFIED | `G2_canonical` | yes |
| G2 | alt | FAILS | ARA3:40 gamma_v inside 1.1917-1.2267 | 8.1e-6, as canonical | 0.1917 below; ratio 4.2e-5: x 2.37e4, to >= 0.1917 | CERTIFIED | `G2_alt` | yes |
| G3 | canonical | PASSES | ARA2:50 \|gamma-1\| < 2.3e-5, \|beta-1\| < 1e-4; ARA2:51 Mars, Saturn below their bounds | V3W:20 9.8e-14, 1.1e-12; C6:45 Mars 0.173, Saturn 0.035 of bound (24 pc); CF:65 moving-Sun Mars 0.617; Mars at the floor 21.68 pc by L*^-2: 0.212 (TABLE:42 prints 0.21) | gamma 4.3e-9 of line; beta 1.1e-8; Mars 0.173 / 0.212 at the floor; smallest: moving-Sun Mars 0.383 below its bound (ratio 0.617, at 24 pc) | CERTIFIED | `G3_canonical` | yes |
| G3 | alt | PASSES | as canonical | V3W:20 1.3e-13, 1.1e-12; Mars 0.173 / 0.191 at 22.85 pc; Saturn 0.035; moving-Sun Mars 0.617 | gamma 5.7e-9; beta 1.1e-8; smallest 0.617 | CERTIFIED | `G3_alt` | yes |
| G4 | canonical | PASSES | ARA3:42 "c_T = c within the GW170817 window, derived"; window V3W:23 [-3e-15, 7e-16] | V3W:23 \|dv/c\| <= 5.1e-32 | 7e-16 below the upper edge; ratio 7.3e-17 | CERTIFIED | `G4_canonical`. Carried precondition: the record's statement "c_T = c exactly in the principal part" (V3W:23), an input | yes |
| G4 | alt | PASSES | as canonical | V3W:23 <= 6.2e-32 | ratio 8.9e-17 | CERTIFIED | `G4_alt` | yes |
| G5 | canonical | PASSES | ARA3:43 "light and matter see one potential, derived" | Psi_1 = Phi_1 at O(GM); M_lens / M_dyn = 1 to 6.5e-5; slip <= 5.9e-15 (no line quoted for these numbers) | - | NOT AN ARITHMETIC ROW | a derivation; a certificate needs the O(GM) potentials formalised. No Lean in the record found for v3s's Psi = Phi | - |
| G5 | alt | PASSES | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G6 | canonical | PASSES | D10:9 L*_95 = 21.68 pc (the row passes iff L* is at or above it) | FT:24 adopted L* >= 21.7 pc | 0.02 pc above; ratio 1.0009 (a pass by construction: the adopted value is the floor rounded) | CERTIFIED | `G6_canonical` | yes |
| G6 | alt | PASSES | D10:9 22.85 pc | FT:24 22.9 pc | 0.05 pc above; ratio 1.0022 | CERTIFIED | `G6_alt` | yes |
| G7 | canonical | PASSES | ARA3:45 no particle species | cold dark energy is a gravitating field component | - | NOT AN ARITHMETIC ROW | a statement about the content, not a comparison | - |
| G7 | alt | PASSES | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G8 | canonical | FAILS | TABLE:25-27 reading rule | G8a PASSES, G8b NOT DECIDED, G8c FAILS | one FAILS sub-row (G8c) | CERTIFIED (aggregation) | `G8_canonical_word` | yes |
| G8 | alt | FAILS | as canonical | as canonical | as canonical | CERTIFIED (aggregation) | `G8_alt_word` | yes |
| G8a | canonical | PASSES | ARA2:59 H1 no wrong-sign kinetic term | no ghost on every background tested (WKB scope); quadratic action residual 0 | - | NOT AN ARITHMETIC ROW | sign statements of the record's quadratic action; a certificate needs the action formalised | - |
| G8a | alt | PASSES | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G8b | canonical | NOT DECIDED | ARA2:60 H2 gradient energy positive / strict convexity on Minkowski, FRW, static MOND background | FN1 decision:23 ladder 14.6 % against 5 % (V3X); FBR:20 at mu_K = 0 2.3 % < 5 % (step 1 met); `G8B_H2_AT_P9.md`: STEP 1 MET AT P9, the Pi^6 blend's non-radial test not run | - (the word rests on a step not run) | NOT AN ARITHMETIC ROW | the missing step is a calculation, not a comparison. No Lean (FBR1: "No Lean") | - |
| G8b | alt | NOT DECIDED | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G8c | canonical | FAILS | ARA2:61 H3 (read, as ARA2 graded itself, as the light cone) | constraints act instantaneously; about 1e-67 m/s at 3 light-seconds (CF:66) | - (any nonzero signal outside the cone fails; the size does not decide) | NOT AN ARITHMETIC ROW | structural. Lean elsewhere: `fable_independent_2026/lean_2026/SV2_causality.lean` (tau-ordering, no closed loops) and `SV2_repair.lean` (no repair in class), with `_MUTATE` twins | - |
| G8c | alt | FAILS | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G9 | canonical | PASSES | ARA3:47 within published bounds; C8:75 \|alpha2\| < 2.4e-7 | alpha1 = alpha2 = 0 at PPN order; V3SF:60 residuals <= 3.6e-10; C8:75 leaf-tilt 4.1e-14 (1.7e-7 of the bound) | residual 2.4e-7 below, ratio 1.5e-3; tilt ratio 1.7e-7 | CERTIFIED (alpha2 clause) | `G9_canonical`. Not covered: alpha1's published bound is not quoted in the row's sources, so the alpha1 clause is not certified; beta = 0 value rests on A22 and C8 (TABLE:51) | yes |
| G9 | alt | PASSES | as canonical | the same numbers (one source value for both footings) | as canonical | CERTIFIED (alpha2 clause) | `G9_alt` (same) | yes |
| G10 | canonical | FAILS | TABLE:25-27 reading rule | G10a PASSES, G10b FAILS, G10c FAILS, G10d FAILS | three FAILS sub-rows: no single sub-row move changes the word | CERTIFIED (aggregation) | `G10_canonical_word` | yes |
| G10 | alt | FAILS | as canonical | G10a PASSES, G10b PASSES, G10c FAILS, G10d FAILS | two FAILS sub-rows | CERTIFIED (aggregation) | `G10_alt_word` | yes |
| G10a | canonical | PASSES | OD:25 SPARC rms against a line of 0.0660 | OD:25 0.0563 | 0.0097 dex below; ratio 0.853 | CERTIFIED | `G10a_canonical`. NOTE: CF:24 quotes 0.0560 for the same row (also below the line) | yes |
| G10a | alt | PASSES | as canonical | OD:25 0.0558 | 0.0102 below; ratio 0.845 | CERTIFIED | `G10a_alt` | yes |
| G10b | canonical | FAILS | CF:25 FG1 tilt vs 0.15 | CF:25 +0.170 (bootstrap sd 0.127) | **0.020 above (0.16 bootstrap sd); ratio 1.133**: the tilt must fall by more than 0.020 | CERTIFIED | `G10b_canonical` | yes |
| G10b | alt | PASSES | as canonical | CF:25 +0.090 | 0.060 below; ratio 0.60 | CERTIFIED | `G10b_alt` | yes |
| G10c | canonical | FAILS | none quoted in the row's sources (the word is QX4 / SV4's, "FAIL, not rescued", CF:54-55) | CDT1 RESULT:25 AGC 114905 -0.73 dex, RESULT:23 HUDs -0.65 (form B column); Malin 1 "no mechanism" | - | NOT AN ARITHMETIC ROW | the row quotes residuals but not the line they are graded against; a certificate needs QX4 / SV4's frozen chi^2 or dex line. Malin 1 is a "no mechanism" statement | - |
| G10c | alt | FAILS | as canonical | alt residuals in CDT1's output (not quoted in TABLE) | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G10d | canonical | FAILS | CF:40 G7 line 0.15 dex | CF:40 +0.210 (Kroupa) | 0.060 dex above; ratio 1.40: the offset must fall by more than 0.060 dex | CERTIFIED | `G10d_canonical` | yes |
| G10d | alt | FAILS | as canonical | CF:40 +0.189 | **0.039 dex above; ratio 1.26** | CERTIFIED | `G10d_alt` | yes |
| G11 | canonical | FAILS | TABLE:25-27 reading rule | G11a FAILS, G11b NOT DECIDED, G11c PASSES | one FAILS sub-row (G11a) | CERTIFIED (aggregation) | `G11_canonical_word` | yes |
| G11 | alt | FAILS | as canonical | as canonical | as canonical | CERTIFIED (aggregation) | `G11_alt_word` | yes |
| G11a | canonical | FAILS | FBRC:43 every radius group within 2 sigma of 1 AND chi^2 p >= 0.01 | FBR:104 (P9, rule 6, after the audit's fix) 0.5-1.1 Mpc +0.142 (+6.2 sigma); 1.3-2.7 Mpc -0.316 (-8.6 sigma); chi^2 319 / 48 | three failing clauses: 0.5-1.1 Mpc 4.2 sigma beyond (ratio 3.1; logA must fall 0.096 dex, to <= 0.046); 1.3-2.7 Mpc 6.6 sigma beyond (ratio 4.3; 0.243 dex); chi^2 must fall from 319 to <= 73.7 (chi^2 quantile, scipy, margin only) | CERTIFIED | `FBL1.fbr1_every_stage_beyond_line_c` (0.5-1.1 Mpc, cited) and `G11a_canonical_outer_group`. Beside, not substituted: HFG host-free, own errors, chi^2 83.0 p 0.0013 < 0.01, `G11a_canonical_beside_HFG1` | yes (both; FBL1's twin in FBL1_MUTATE.lean) |
| G11a | alt | FAILS | as canonical | FBR:105 +0.139 (+6.0 sigma); -0.317 (-8.6 sigma); chi^2 317 / 48 | 0.5-1.1 Mpc 4.0 sigma beyond (ratio 3.0; 0.093 dex); 1.3-2.7 Mpc 6.6 sigma; chi^2 to <= 73.7 | CERTIFIED | `FBL1.fbr1_every_stage_beyond_line_a`, `G11a_alt_outer_group`. Beside: HFG chi^2 79.7 p 0.0027 (HFG marks alt FRAGILE: its F1 variant reads PASSES), `G11a_alt_beside_HFG1` | yes |
| G11b | canonical | NOT DECIDED | carried scorecard word NO POWER (rows 12, 13; FORM_B_SIX_RULES:205-206) | RGK1 early-type ratio 0.487 +- 0.071 against 0.139 (4.9 s_tot); FBR1 A4: adopted words unchanged | - | NOT AN ARITHMETIC ROW | a carried word resting on failed known answers (KO2 KA-3b, ONE1 KA-N); no comparison decides it | - |
| G11b | alt | NOT DECIDED | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G11c | canonical | PASSES | V3WC:95 \|A - 1\| <= 2 sigma_tot on D1, D2 within 2 sigma_tot | V3W:22 A = 1.129 +- 0.206; GH1 0.974 +- 0.248 | D1 0.283 inside (ratio 0.31); D2 0.470 inside (0.05) | CERTIFIED | `G11c_canonical` | yes |
| G11c | alt | PASSES | as canonical | V3W:22 1.035 +- 0.187; GH1 0.890 +- 0.227 | D1 0.339 inside (0.09); D2 0.344 inside (0.24) | CERTIFIED | `G11c_alt` | yes |
| G12 | canonical | PASSES | ARA3:50 PASSES iff no MWB1 row EXCLUDED and LFL1 does not prefer the rival | TABLE:62 MWB1 every row NOT DIAGNOSTIC; LFL1 LEVEL, chi2 form B 7.72 vs halo 7.24 (Delta -0.48) | Delta 8.52 above LFL1's -9 gap (DR4RES1's rule.lfl1.gap); beside, not substituted: MWD design B Delta -0.43, LEVEL, NO VERDICT (DISTANCE SCALE), FRAGILE | CERTIFIED (by citation + rule) | `DR4RES1.lfl1_vector_canonical`, `lfl1_vector_gap_canonical`, `mwb1_vector_canonical`, `mwb1_P2_*_canonical` (cited); `G12_canonical_rule` | yes |
| G12 | alt | PASSES | as canonical | TABLE:62 7.01 vs 7.24 (Delta +0.23) | 9.23 above -9; MWD beside: +1.62, LEVEL, not FRAGILE | CERTIFIED (by citation + rule) | `DR4RES1.lfl1_vector_alt`, `lfl1_vector_gap_alt`, `mwb1_vector_alt`, `mwb1_P2_*_alt`; `G12_alt_rule` | yes |
| G13 | canonical | FAILS | TABLE:25-27 reading rule | G13a FAILS, G13b-d NOT DECIDED | one FAILS sub-row (G13a) | CERTIFIED (aggregation) | `G13_canonical_word` | yes |
| G13 | alt | FAILS | as canonical | as canonical | as canonical | CERTIFIED (aggregation) | `G13_alt_word` | yes |
| G13a | canonical | FAILS | OTAC:27 a key passes when \|Z\| <= 2 in both h cells (ZN4's line); STILL FAILS iff \|Z\| > 2 in all four cells | OTA:14 Z 3.64 / 3.31 / 3.39 / 3.08 (counted-once share to turnaround); OD:34 base ZN4 +4.41 | smallest cell **1.08 above (ratio 1.54)**: one cell to <= 2 gives CELL-DEPENDENT; all four need the largest (3.64) to fall 1.64 | CERTIFIED | `G13a_canonical` | yes |
| G13a | alt | FAILS | as canonical | OTA:14 3.64 / 3.31 / 3.39 / 3.07; base 4.41 | **1.07 above (ratio 1.54)**; 1.64 for all four | CERTIFIED | `G13a_alt` | yes |
| G13b | canonical | NOT DECIDED | carried scorecard words (rows 14-16: PASSES TRIVIALLY, DEPENDS ON AN UNTESTED ASSUMPTION) | retained fraction 1.095 [0.885, 1.259] | - | NOT AN ARITHMETIC ROW | row 15's word depends on an untested assumption (hydrostatic mass), not on a comparison | - |
| G13b | alt | NOT DECIDED | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G13c | canonical | NOT DECIDED | carried scorecard word (row 19, DEPENDS ON AN UNTESTED ASSUMPTION) | peaks 14-22 kpc from the galaxies; subcluster mass 2.6 sigma low inside 300 kpc | - | NOT AN ARITHMETIC ROW | turns on the stripped gas, which nothing measures | - |
| G13c | alt | NOT DECIDED | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G13d | canonical | NOT DECIDED | carried scorecard word (rows 17, 18, NO POWER) | the census does not reach turnaround | - | NOT AN ARITHMETIC ROW | NO POWER is not a comparison | - |
| G13d | alt | NOT DECIDED | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G14 | canonical | PASSES | the record's CMB rows for the content | by construction: the share 5.41 is fitted to the CMB; likelihood LCDM 3732.7550, form B 3732.7558 (no line quoted) | - | NOT AN ARITHMETIC ROW | a pass by construction (PASSES TRIVIALLY), not a comparison with a line | - |
| G14 | alt | PASSES | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| G15 | canonical | NOT DECIDED | ARA3:53 PASSES only on Arm A's survival words; the registered label is UNDECIDED | TABLE:69 gamma-hat 1.1375, sigma_b 0.0629; screened-excluded edge 1.1887 | 0.0512 below the screened-excluded edge (0.81 sigma_b; ratio 0.957). Not a FAILS row; even decided, PASSES needs form B's own sealed prediction excluded (TABLE:69) | CERTIFIED (by citation) | `DR4RES1.wb_label_canonical`, `wb_R_label` (label UNDECIDED from the printed numbers under the frozen rule) | yes |
| G15 | alt | NOT DECIDED | as canonical | TABLE:69 1.1575, sigma_b 0.0572; edge 1.1716 | 0.0141 below (0.25 sigma_b; ratio 0.988) | CERTIFIED (by citation) | `DR4RES1.wb_label_alt`, `wb_R_label` | yes |
| R25 | canonical | FAILS | carried scorecard word (row 25) | "fails with the exact junction" | - | NOT AN ARITHMETIC ROW | carried word; the row's line is not quoted | - |
| R25 | alt | FAILS | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |
| R21 | canonical | PASSES | Ec3 line, not quoted in the row's sources | 2.87 | - | NOT AN ARITHMETIC ROW | the line is not quoted; a certificate needs FRZ1's Ec3 line | - |
| R21 | alt | FAILS | as canonical | 6.37 | - | NOT AN ARITHMETIC ROW | as canonical | - |
| R36 | canonical | FAILS | "more than twice their uncertainty" (SCORECARD:196 note); the uncertainties are not quoted | DF2 0.743, DF4 0.943 dex below | - | NOT AN ARITHMETIC ROW | the per-object uncertainties are not quoted | - |
| R36 | alt | FAILS | as canonical | DF2 0.781, DF4 0.981 dex below | - | NOT AN ARITHMETIC ROW | as canonical | - |
| RKZ | canonical | FAILS | V3SF:49 "FAIL (generic to the mu-law family)"; the line is not quoted | K_z(1.1 kpc) 92-97 against 66.4 +- 2.2 | - | NOT AN ARITHMETIC ROW | the frozen line (a Z threshold) is not quoted | - |
| RKZ | alt | FAILS | as canonical | as canonical | - | NOT AN ARITHMETIC ROW | as canonical | - |

Counts, on each footing alike: 36 ledger lines = 32 gate rows and sub-rows + 4 rows outside the gate list.
CERTIFIED 19 (16 by GTL1 theorems on quoted numbers or quoted sub-row words, of which G9's covers the alpha2 clause
only; G11a by FBL1 plus GTL1; G12 by DR4RES1 plus GTL1's rule; G15 by DR4RES1), NOT AN ARITHMETIC ROW 17 (13 gate rows + 4 outside),
MISMATCH 0. The counts theorems `count_passes_*`, `count_fails_*`, `count_notDecided_*` (9 / 6 / 1 from TABLE's
sixteen gate words) and `count_certified_passes_*` (6) compile; their twins fail.

## The 9 PASSES gates

- **With a Lean certificate and a biting twin (6):** G1, G3, G4, G6, G9, G12, on both footings.
  - G9's certificate covers the alpha2 clause only: alpha1's published bound is not quoted in the row's sources.
  - G12's numbers are certified by DR4RES1 (cited, compiled here, its twins fail); GTL1 certifies the gate rule on the
    quoted labels.
  - G1 and G4 carry preconditions that are inputs, not arithmetic: Q2 computed for v3s's own field equations at
    g_ext near (not exactly at) 1.778e-10, with C6's float-rounding check C2 open; the record's statement c_T = c in the principal part (V3W:23).
  - G6 passes by construction: the adopted L* is D10's 95 % floor rounded up by 0.02 / 0.05 pc.
- **Without (3):**
  - G5: Psi = Phi is a derivation; the slip and M_lens / M_dyn numbers carry no quoted line. No Lean found in the
    record for v3s's O(GM) potentials.
  - G7: a statement about the content (no particle species).
  - G14: a pass by construction (the share is fitted to the CMB); no line is quoted on the likelihood numbers.

## The NOT DECIDED rows, and what the record names to decide them

- **G8b** (both): the Pi^6 blend's non-radial well-posedness test. The finer W4c(b) ladder is already met at mu_K = 0
  (FBR1 A1, 2.3 % against 5 %), and step 1 is met at P9 (`G8B_H2_AT_P9.md`). The Jeans branch at P9 (wavelengths above
  about 1,300 AU, e-fold about 55 Myr) is not covered by H2's wording; it is the owner's question
  (`G8C_DECISION_MEMO.md`).
- **G11b** (both): KO2's instrument passing its own known answer (and ONE1's kernel its KA-N line), then the frozen
  re-grade of scorecard rows 12 and 13. The early types already sit 4.9 s_tot above rule 6's layout.
- **G13b** (both): a cluster mass that does not assume hydrostatic equilibrium, to better than 10 per cent.
- **G13c** (both): a measured mass of the Bullet subcluster's stripped gas.
- **G13d** (both): a baryon census of groups out to turnaround.
- **G15** (both): new data or a later release; every registered step is done. Even when decided, it reads PASSES for
  form B only if form B's own sealed prediction is excluded (TABLE:69).

## Smallest margins among the FAILS rows (own units; ratio)

1. G10b canonical: FG1 tilt +0.170 against 0.15, **0.020 over** (0.16 bootstrap sd; ratio 1.13).
2. G10d alt: X-ray ellipticals +0.189 against 0.15 dex, **0.039 dex over** (1.26); canonical 0.060 dex (1.40).
3. G13a: smallest OTA1 cell Z 3.07 (alt) / 3.08 (canonical) against 2, **1.07 / 1.08 over** (1.54); the gate word moves
   to CELL-DEPENDENT at one cell, to a pass only if all four fall (the largest by 1.64).
4. G11a: three clauses fail at once (0.5-1.1 Mpc 4.0-4.2 sigma beyond, 1.3-2.7 Mpc 6.6 sigma beyond, chi^2 317-319 /
   48); moving one does not change the word.
5. G2: gamma_v - 1 = 8.1e-6 against a band starting at 0.1614 / 0.1917 (a factor 2.0e4 / 2.4e4).
6. The gates G0, G8 and G10 (canonical: three failing sub-rows) and G11, G13 fail through sub-rows; G0b and G8c are
   not arithmetic.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
