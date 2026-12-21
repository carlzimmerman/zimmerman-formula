# RHOC1 RESULT — the gate card read on the critical-density footing

**Word: REGRADED.** The alt footing is exactly the critical-density footing, a₀ = ½ c √(G ρ_crit) at
H₀ = 67.4 (Q0: agreement 3.9e-10, the printed digits; G cancels). On that footing alone the card
reads **11 PASS / 4 FAILS / 2 NOT DECIDED**, the same words as canonical, row by row. No row
changes word between footings. The alt margins are nearer the line than canonical in G2 (z_N
2.9916 against > 3, short by 0.0084), G11a (needs 1.0093× the supply, canonical 1.0728×) and G15
(σ_b a pass needs 0.0114 against the floor 0.020; canonical 0.0080), and farther in G0b (delivers
0.0234 of the target, canonical 0.0255). Outside the card, one alt-only failure of the current theory is standing and certified: **R21**, the older matter-level Lyman-α forest gate (2.87 PASS canonical / 6.37 FAIL alt; GTL4 certifies it in Lean as "FAILS on alt only"). Two more are alt-only but weaker (RKZ3's exact-field vertical exclusion, 4.1σ, which FRZ1 files under G16; WLG1's fragile row-40 fail, now DEPENDS). The "P3 excluded at ≈ 8σ" sentence and the route-E SPARC Υ fail do not apply to the alt footing as the card uses it: P3 is a dynamical reading (the action's background must deliver ρ_crit, needing β = 0.21, which BBN excludes), and the SPARC Υ fail belongs to route E and the algebraic law; on v3s's exact field the alt footing passes that line (U 0.52 against 0.50).
Information only; adopts nothing; changes no gate word; κ = ½, 5.41 and L* FITTED; footings never
pooled. Criteria: `FROZEN_CRITERIA.md` (a95ec8be27), committed alone before any source number was
pinned. Check: `rhoc1_check.py` 0 FAIL (`rhoc1_check.out`); `RHOC1_MUTATE=1` exit 1, the planted
H₀ and the planted pinned value both caught (`rhoc1_check_MUTATE.out`).

## Q0 — is the alt footing ½ c √(G ρ_crit)?

**Yes, exactly, by the record's own definition.** The flagship's footing table
(`deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex` lines 229-231) sets the
alternative footing to Ω_Λ = 1 at H₀ = 67.4 km/s/Mpc, H_Λ = 2.184285241e-18 s⁻¹ = H₀,
ρ_Λ = 8.532855164e-27 kg/m³ = 3H₀²/(8πG); `STANDING.md` line 574 calls it "alternative ρ_total".
Computed here in SI from H₀ alone: H₀ = 2.1842852411e-18 s⁻¹, ρ_crit = 8.5328551637e-27 kg/m³,
a₀ = ½ c H₀ √(3/(8π)) = 1.1312035414e-10 m/s², against the printed 1.131203541e-10: relative
difference 3.9e-10 (the printed tenth digit). G cancels. The same arithmetic with Ω_Λ = 0.6847
reproduces the canonical 9.360324825e-11 to 3e-12. The ratio of the footings is 1/√0.6847 = 1.20851.

The record states the same identity in J1 (commit 912e2cfa81): "alt a0 = H0 = 67.4000; a0 tracks
sqrt(rho_Lam), not sqrt(rho_crit)". So the alt footing is ρ_crit read **today**, as a calibration
number: a constant a₀. It is not a law in which a₀ follows ρ_crit(z), and it is not a statement
that the action's background delivers ρ_crit (see Q2, classes (c) and (d)).

## Q1 — the seventeen rows, word and margin per footing

Margin: signed distance from the frozen line in the row's own units, positive on the pass side.
`Q/` = `qwen_4_push/AGENTS_2026_12_12/`; `P/` = `closure_2026_12_08/PRX1_open_row_preregistration/`;
`A3/` = `closure_2026_12_03/ARA3_action_search_all_gates/`. Every excerpt is in `rhoc1_pins.json`
and checked at its line by `rhoc1_check.py` (79 card pins and 32 Q2 pins).

| row | word, canonical | margin, canonical | word, alt (critical density) | margin, alt | alt number: file:line | frozen line: file:line |
|---|---|---|---|---|---|---|
| G0b | FAILS, POSTULATED | delivers 0.025495 of the target (−0.9745) | FAILS, POSTULATED | 0.023443 (−0.9766) | `Q/QW5_G0B_PHASE/REPORT.md:7`; postulated A 0.01692958116 / 0.01853029632, `Q/FINAL_CLOSURE_2026_12_12.md:1083` | `Q/QW11_G0B_ACTION_TERM/FROZEN_CRITERIA.md:165`; the letter, `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md:25` |
| G1 | PASS | Q₂ 1.86e-34 against 5.2e-27 s⁻² (3.6e-8 of the line) | PASS | 1.58e-34 (3.0e-8 of the line) | `covariant_push_2026_10_22/C6_literal_cassini/README.md:40` | `A3/FROZEN_CRITERIA.md:39` |
| G2 | FAILS (standing) / WAITS DR5 | z_N +2.6679 against > 3 (−0.332); γ̂ 1.1375 below the band floor 1.1614 (z_L −0.464) | FAILS (standing) / WAITS DR5 | z_N +2.9916 (−0.0084); γ̂ 1.1575 below the floor 1.1917 (z_L −0.650) | `Q/QW11_G2_BAND_DECIDES/REPORT.md:37,39`; `DEPARTURES.md:58` | `Q/QW11_G2_BAND_DECIDES/FROZEN_CRITERIA.md:245`; `P/PREREG_OPEN_ROWS.md:148`; band `A3/FROZEN_CRITERIA.md:40` |
| G3 | PASS | γ−1 ≤ 9.8e-14 against 2.3e-5 | PASS | ≤ 1.3e-13 | `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md:20` | `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md:50-51` |
| G4 | PASS | \|Δv/c\| ≤ 5.1e-32 against 7e-16 | PASS | ≤ 6.2e-32 | `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md:23` | same line (GW170817 window) |
| G5 | PASS | slip ≤ 5.9e-15, structural (Ψ₁ = Φ₁ derived) | PASS (FOOTING-FREE: the slip is a pure-trace zero) | same | `Q/QW5_GATE_PATHS/gate_paths_tables.out:11` | `A3/FROZEN_CRITERIA.md:43` |
| G6 | PASS (by construction) | L* ≥ 21.7 against the floor 21.68 pc (+0.02) | PASS (by construction) | 22.9 against 22.85 (+0.05) | `closure_2026_11_07/FINAL_THEORY_2026_11_07.md:24` | `A3/FROZEN_CRITERIA.md:44`; floor `doors_push_2026_10_22/D10_native_Lstar/README.md:9` |
| G7 | PASS | no particle species (structural) | PASS (FOOTING-FREE) | same | `A3/formB_full_gates/TABLE.md:46` | `A3/FROZEN_CRITERIA.md:45` |
| G8 | PASS (decision row) | criterion B (one global time) chosen by Carl's decision of 2026-12-04 after the row was graded under criterion A, which FAILS | PASS (FOOTING-FREE, same decision) | same | `Q/QW5_GATE_PATHS/gate_paths_tables.out:14`; `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md:37` | `A3/FROZEN_CRITERIA.md:46` |
| G9 | PASS | leaf tilt 4.1e-14 against \|α₂\| < 2.4e-7 | PASS | same (no a₀ dependence printed) | `covariant_push_2026_10_22/C8_instantaneous/README.md:75` | same line |
| G10c | FAILS, NO-DATA | 10 strict resolved HUDs against ≥ 12 (−2; permissive 11, −1) | FAILS, NO-DATA (FOOTING-FREE count) | same | `Q/QW10_HI_ARCHIVE/REPORT.md:21-22` | `Q/QW10_HI_ARCHIVE/FROZEN_CRITERIA.md:164`; `P/PREREG_OPEN_ROWS.md:211` |
| G11a | FAILS, NO-GO | needs m_min 0.836789 of supply against the ceiling A/F 0.780043 (−0.0567; 1.0728×) | FAILS, NO-GO | 0.787286 (−0.0072; 1.0093×) | `Q/QW11_G11A_READING/REPORT.md:28` | `Q/QW5_G11A_WITNESS/FROZEN_CRITERIA.md:86-95` |
| G12 | PASS | Δχ² (halo − form B) −0.48 against the rival line −9 (+8.52) | PASS | +0.23 (+9.23) | `A3/formB_full_gates/TABLE.md:62` | `A3/FROZEN_CRITERIA.md:50` |
| G13a | PASSES, FRAGILE | worst cell Z +1.546 against \|Z\| ≤ 2 (+0.454); ARF ×1.1 +2.001 (−0.001) | PASSES, FRAGILE | +1.545 (+0.455); ARF ×1.1 +2.001 (−0.001) | `deepseek_push/AGENTS_2026_12_14_CLOSURE/G13A_LEGACY_RAWGAS/g13a_legacy_rawgas.out:10,26`; `P/PRX1_ADDENDUM_A4_G13A_RAWGAS_LEGACY.md:26` | `P/PRX1_ADDENDUM_A4_G13A_RAWGAS_LEGACY.md:19` |
| G14 | PASS (by construction) | primary-CMB likelihood 3732.7558 against ΛCDM 3732.7550 (Δ 0.0008); 5.41 fitted | PASS (FOOTING-FREE: the B6P fit frees H₀, not tied to a₀) | same | `Q/QW5_GATE_PATHS/gate_paths_tables.out:28` | `A3/FROZEN_CRITERIA.md:52` |
| G15 | NOT DECIDED | z_A +0.380; a pass needs σ_b ≤ 0.00797 against the floor 0.020 (−0.0120) | NOT DECIDED | z_A +0.598; needs σ_b ≤ 0.0114 (−0.0086); the alt pass edge sits on the reading the data disfavour by LR 79.26 | `Q/QW9_G15_DR4_LANDING/REPORT.md:20,88-89`; `Q/QW12_G15_BOTH_READINGS/REPORT.md:27` | `P/PREREG_OPEN_ROWS.md:81`; floor `dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md:15` |
| G16 | NOT DECIDED | every reading excluded, Newton included; V_c miss 4.66× the 5 km/s line | NOT DECIDED | 4.87× | `Q/QW10_G16_VC/REPORT.md:27`; `Q/QW9_G16P_SHAPE/REPORT.md:21` | `P/PRX1_ADDENDUM_A1_FRD1_AND_G16_RULE.md:29` (the G16 table has no PASS row) |

**Count on the critical-density footing: 11 PASS** (G1, G3, G4, G5, G6, G7, G8, G9, G12, G13a,
G14), **4 FAILS** (G0b, G2, G10c, G11a), **2 NOT DECIDED** (G15, G16). G13a's pass is FRAGILE on
this footing exactly as on canonical (ARF ×1.1 gives +2.001 in the h 0.686 cell). Four of the
eleven passes are not derived from a measurement on either footing: G6 and G14 pass by
construction (L* and 5.41 are fitted to their own rows), G7 is structural, and G8 is a decision
row.

**One reading correction, no word moves.** The "+1.256 / +1.546" printed for G13a in
`FINAL_CLOSURE` §50, PRX1 addendum A4 and the flagship's gate table are the two h cells
(h = 0.672 / 0.686) on the canonical footing, not canonical / alt. The alt cells are +1.256 / +1.545
(`g13a_legacy_rawgas.out:10`); A4's own table (line 25-26) prints it correctly.

## Q2 — failures on the critical-density footing that are not rows of the card

Each item's excerpt is pinned in `rhoc1_pins.json` (rows marked Q2) and checked at its line. Classes as frozen:
(a) the alt footing as a calibration number in the current theory; (b) a retired route; (c) a dynamical reading in
which the action's background must deliver ρ_crit; (d) a₀ tracking ρ_crit(z); (e) other. Only class (a) items are
failures of the critical-density footing inside the current theory; none is a row of the card, and none is added to it.

**Class (a), alt only (the critical-density footing fails, canonical does not):**

| item | number (alt / canonical) | status | source |
|---|---|---|---|
| R21, Lyman-α forest at matter level (the older gate) | 6.37 FAIL / 2.87 PASS | standing; certified in Lean (GTL4, 12-04); not re-graded since 12-05; RTS1 calls the forest "not a gate", and the flux-level forest row HOLDS on both footings. The line is not quoted in the row's own sources (`closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md:94`) | `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md:72`; `closure_2026_12_04/GTL4_every_failing_row_in_lean/FROZEN_CRITERIA.md:35`; `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:212` |
| RKZ3, the Milky Way's vertical field on the exact field | alt EXCLUDED (vertical) at 4.1σ / canonical NO VERDICT, LEVEL | FRZ1 files it under G16 ("MW vertical field"); the README card names pulsars only, so it is carried to RHOC2's G16 lane, not counted here | `closure_2026_12_07/RKZ3_vertical_bracket_settled_census/RESULT.md:60`; `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md:55` |
| WLG1, row 40 (wide-lens groups) | FAILS, FRAGILE / PASSES, FRAGILE | its blind rebuild was NOT EVALUABLE; the scorecard row reads DEPENDS | `closure_2026_11_14/WLG1_wide_lens_group_census/RESULT.md:3` |
| A0V1, a₀ from RR Lyrae DR4 probes (another session's lane of today, post hoc, information) | alt excluded at −2.086σ / canonical inside | post hoc; contradicted by another tracer set (MWA0 below) | `deepseek_push/AGENTS_2026_12_21_DR4_SWING8/A0V1_a0_vote_dr4_probes/RESULT.md:65` |

**Class (a), both footings (not specific to the critical-density footing):** R25 weak-lensing amplitude
(`formB_full_gates/TABLE.md:83`); R36 DF2/DF4, 0.781 / 0.743 and 0.981 / 0.943 dex low (`:86`); RKZ, K_z(1.1 kpc)
92-97 against 66.4 ± 2.2 (`:87`); G10d X-ray ellipticals +0.189 / +0.210 dex against 0.15 (`:57`); QAC1's quasar
glide, form B EXCLUDED on alt (`closure_2026_12_02/QAC1_quasar_solar_acceleration/qac1_dr4.out:30`); DR4LIT6's
vertical column 94.3 / 91.3 against 66.0 (6.3σ / 5.6σ; `closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/RESULT.md:49`);
A0ZB3 (a₀(z) on halo-free baryons: alt needs a₀ × 0.58, EXCLUDED; `closure_2026_12_07/A0ZB3_a0z_on_halo_free_baryons/RESULT.md:52`);
A0ZB1's flat branch on the MUSE-DARK bins (alt 505 / 4, EXCLUDED; the record grades MUSE-DARK NON-DIAGNOSTIC;
`closure_2026_12_06/A0ZB1_a0z_branches_vs_muse_bins/A0ZB1_CRITERIA.md:57`).

**Class (a), canonical only (the critical-density footing does better):** G10b's FG1 tilt +0.170 against 0.15
(alt +0.090 passes; `formB_full_gates/TABLE.md:54`); the Khoperskov dark density in Carl's round-reading decision of
today, canonical 3.6σ EXCLUDED (vertical), alt NO VERDICT on the primary solution
(`prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21_ROUND_READING.md:27`); MWA0, a₀ from the DR4 curve, canonical
excluded at ≥ 2σ, alt inside 1σ (another session's lane of today, post hoc).

**Class (b), retired route or superseded form:** `README.md:290`, route E's smooth core, alt fails the SPARC Υ line
(0.47). X78 traces it to the algebraic a₀ law ("route E's alt SPARC fail is the a0 law's, inherited";
`rebuild_2026_10_22/X78_footing_upsilon_floor/README.md:1`). On v3s's exact field the alt footing passes that line,
U 0.52 against the 0.50 floor, thinly (`closure_2026_11_06/QX11_fg1_tilt_exact/README.md:24`: "law FAILED at U 0.44").
Also route-E or pre-v3s items: X51's dwarf cooling floor (alt FAIL), V3S verdict's M6 displacement (alt EXCLUDED by the
cluster-outskirts line), KT25 (alt fails Cassini 1.06×, a retired ε = κ variant), and the flagship's Milky Way joint fit
(`kappa_half_flagship_2026.tex:1047`), which fails on **canonical** with halo-free baryons and survives on alt.

**Class (c), dynamical reading: `STANDING.md:246`, "P3 … needs β = 0.21 and is excluded at ≈ 8σ".** Source A78
(`deepseek_push/DS_FINAL_2026_10_21/A78_beta_closure/report.md` §3; `THEORY.md:399`). The action's background obeys
3(2+3β)H² = 2Λ_bare c² + 4Kρ. Reading the observed H₀² as entirely vacuum (Ω_Λ,eff = 1, the ρ_crit footing taken as
the theory's own background) with Λ_bare = Λ_obs needs |β| = 0.21, and BBN's ΔN_eff = −11.17β then reads −2.34
against |ΔN_eff| < 0.30. So: **the critical-density value is admissible as a calibration number of a₀ (what the card
uses), but the action cannot produce it as its own vacuum.** The record uses "P3" for the same number (A65: "On the
theory's own P3 footing (`a0 = 1.132e-10`)", `deepseek_push/DS_FINAL_2026_10_21/A65_stiffness_origin/report.md:57`):
the same footing numerically, a different claim physically. It is not a row of the card.

**Class (d), a₀ following ρ_crit(z):** A0ZB1's ρ_crit(z) branch, 71.0 / 4 EXCLUDED at κ = ½ on level, CONSISTENT on
shape at 68 % (5.49 / 3, amplitude × 1.23), EXCLUDED at 95 % (`A0ZB1_CRITERIA.md:60`); A0ZB3's E(z) branch EXCLUDED;
the older finding that a ρ_total footing tracking redshift "DIES" at recombination (boosts 55-85×;
`fable_independent_2026/FINDINGS.md:1339`). J1 states the card's alt footing is a constant: "a0 tracks
sqrt(rho_Lam), not sqrt(rho_crit)" (`deepseek_push/AGENTS_2026_12_10/JOINTS/J1_RELABEL.md:52`). None of these bears
on a constant alt a₀.

**Class (e), other:** inverting a₀ to Ω_Λ on the alt footing gives Ω_Λ = 0.995, far from Planck
(`deepseek_push/WHAT_IS_DARK_ENERGY.md:57`): a restatement of the definition, not a test. Proposed-but-not-adopted
conventions and candidate halo edges that fail on alt only (FCG1 L-PB, EHS1 C1, FINAL15 formation, RPS1 k = 1
junction, the DR4UG1 control twin, QX27's SPARC line, Υ 0.49): none is an adopted rule of the current theory.

**Reading.** On the card's own rows the critical-density footing costs nothing. Off the card it carries one
standing, certified, alt-only fail (R21, the older matter-level forest gate, which the record no longer treats as a
gate), two weak alt-only items (RKZ3 under G16, WLG1 row 40 DEPENDS), and it does better than canonical on three
(G10b, Khoperskov dark density, MWA0). Choosing it also means accepting that the vacuum the action produces is not
ρ_crit (P3, ≈ 8σ): the footing stays a calibration number, as the record has always carried it.

## Discrepancies

None between a record word and the word re-derived from its pinned number and line (23 margin
checks in `rhoc1_check.out`).

Termination line: RHOC1; information only; changes no gate word; κ = ½, 5.41 and L* FITTED;
footings never pooled.
