# GTL3 LEDGER: every PASSES row and sub-row of form B's gate table after the G8 decision, per footing

> kappa = 1/2 and the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. This ledger relabels nothing and adopts nothing. A Lean theorem here
> is proved in Lean under its stated hypotheses; it certifies no input, datum or code, and no physics beyond its
> statement.

Sources at origin/main **21f11e37cc** (`gtl3_facts.json`, 66 facts in 20 files with sha256). Files: GTL3 =
`GTL3.lean` (namespace `GTL3`), twins `GTL3_MUTATE.lean` (`TWIN_<name>`, 23 of 23 fail); PROPOSED =
`GTL3_PROPOSED.lean` (never a certificate), twins `GTL3_PROPOSED_MUTATE.lean` (6 of 6 fail); GTL1 =
`closure_2026_12_04/GTL1_gate_table_in_lean/GateTable.lean` (twins `GateTable_MUTATE.lean`, 46 of 46 fail); GTL2 =
`closure_2026_12_04/GTL2_uncertified_passing_gates/GTL2.lean` (twins `GTL2_MUTATE.lean`, 19 of 19 fail); SV2 =
`fable_independent_2026/lean_2026/SV2_causality.lean` (cited, compiled here unchanged; twins in
`SV2_causality_MUTATE.lean`, 3 of 3 fail). Short names: DEC = the G8 decision; TABLE = ARA3's `formB_full_gates/TABLE.md`.

## The ledger (canonical and alt each on their own line)

| row | footing | word in the table | lane word | line graded against | theorem(s), file | twin | assumed | what remains |
|---|---|---|---|---|---|---|---|---|
| G0a | canonical | PASSES | CERTIFIED UNDER STATED HYPOTHESES | ARA3:38 "static weak-field limit is derived, not assumed" | `G0a_phi_momentum`, `G0a_psi_momentum`, `G0a_P_equation`, `G0a_gauss`, `G0a_law`, `G0a_static_limit` (GTL3); sympy `gtl3_sympy_g0a.py` on w1_ppn.py lines 27-50, 87 | all 6 fail; sympy twin (2 P Phi') bites | see "G0a hypotheses" below | the screened region and mu_K != 0 (P9) are outside the statement; the exact-to-L2 step is sympy, not Lean |
| G0a | alt | PASSES | CERTIFIED UNDER STATED HYPOTHESES | as canonical (no footing enters; a0 symbolic) | as canonical | as canonical | as canonical | as canonical |
| G1 | canonical | PASSES | CERTIFIED (GTL1) | ARA3:39 \|Q2\| <= 5.2e-27 s^-2 | `G1_canonical` (GTL1) | fails | Q2 computed for v3s's equations near, not at, g_ext 1.778e-10; C6's check C2 open | not redone here |
| G1 | alt | PASSES | CERTIFIED (GTL1) | as canonical | `G1_alt` (GTL1) | fails | as canonical | not redone here |
| G3 | canonical | PASSES | CERTIFIED (GTL1) | ARA2:50-51 | `G3_canonical` (GTL1) | fails | numbers at L* 24 pc rescaled by TABLE's L*^-2 rule | not redone here |
| G3 | alt | PASSES | CERTIFIED (GTL1) | as canonical | `G3_alt` (GTL1) | fails | as canonical | not redone here |
| G4 | canonical | PASSES | CERTIFIED (GTL1) | ARA3:42 with V3W:23's window | `G4_canonical` (GTL1) | fails | c_T = c in the principal part is the record's input | not redone here |
| G4 | alt | PASSES | CERTIFIED (GTL1) | as canonical | `G4_alt` (GTL1) | fails | as canonical | not redone here |
| G5 | canonical | PASSES | CERTIFIED (GTL2, record's scope) | ARA3:43 "light and matter see one potential, derived" | `G5_psi_momentum`, `G5_phi_momentum`, `G5_P_momenta`, `G5_slip_zero`, `G5_source_needed`, `G5_hedgehog`, `G5_slip_canonical` (GTL2) | all fail | GTL2's H1 (sympy), H2 (no point source), H3 (normalisation); static, spherical, O(GM), vacuum, Lambda = 0 | **leftover, the mass ratio:** BLOCKED: NEEDS A FROZEN LINE (V3W FROZEN_CRITERIA:78 "the predicted ratio is 1 up to that bound"); PROPOSED P5r: 6.5e-5 < sigma_A 0.206, `G5r_under_P5r_canonical` (PROPOSED), twin fails |
| G5 | alt | PASSES | CERTIFIED (GTL2, record's scope) | as canonical | as canonical, `G5_slip_alt` | all fail | as canonical | ratio leftover as canonical, sigma_A 0.187, `G5r_under_P5r_alt` (PROPOSED) |
| G6 | canonical | PASSES | CERTIFIED (GTL1) | D10:9 L*_95 = 21.68 pc | `G6_canonical` (GTL1) | fails | passes by construction (adopted L* = floor rounded up) | not redone here |
| G6 | alt | PASSES | CERTIFIED (GTL1) | D10:9 22.85 pc | `G6_alt` (GTL1) | fails | as canonical | not redone here |
| G7 | canonical | PASSES | BLOCKED: NEEDS A FROZEN LINE | ARA3:45 "no particle species" | none certified; PROPOSED P7, `G7_under_P7` (PROPOSED) | twin (a species appended) fails | - | the record writes S_matter[g, matter] (FINAL_THEORY:18, 25) without listing its content; P7 proposes the field list metric, khronon, covector P, Standard-Model matter only |
| G7 | alt | PASSES | BLOCKED: NEEDS A FROZEN LINE | as canonical | as canonical | as canonical | - | as canonical |
| **G8** | canonical | **PASSES** (A FAILS beside; B chosen after grading) | CERTIFIED (aggregation only) | TABLE:25-27 reading rule, with DEC's sub-row words | `G8_word`, `revised_words_canonical`, `count_revised_canonical`, `revised_carries_both`, `dropping_A_is_another_table`, `dropping_flag_is_another_table`, `g8c_back_gives_9_6_1`, `frozen_counts` (GTL3) | all fail (G8c back to FAILS gives 9 / 6 / 1 and breaks the count; A recorded PASSES; flag false; G8b back to NOT DECIDED) | the sub-row words as data | only the step from sub-row words to the gate word is certified; G8b is not certified (below), so G8 is not a fully certified gate |
| G8 | alt | PASSES (as canonical) | CERTIFIED (aggregation only) | as canonical | `G8_word`, `revised_words_alt`, `count_revised_alt`, and the shared theorems above | all fail | as canonical | as canonical |
| G8a | canonical | PASSES | CERTIFIED UNDER STATED HYPOTHESES | ARA2:59 "no kinetic term has the wrong sign" (Minkowski and FRW) | `G8a_KQ_second`, `G8a_kin_entries`, `G8a_sigma_eliminated`, `G8a_tensor_minkowski` (GTL3); sympy `gtl3_sympy_g8a.py` on c5_health.py lines 494-614, 655, 657 (string-equal to c5_health.out:31) | all 4 fail; sympy twin (K(Q) sign) bites | see "G8a hypotheses" below | Minkowski scalar sector (C5:11, numerics, not Lean); backgrounds other than FRW and Minkowski (C5's WKB scope) |
| G8a | alt | PASSES | CERTIFIED UNDER STATED HYPOTHESES | as canonical (no footing enters) | as canonical | as canonical | as canonical | as canonical |
| G8b | canonical | PASSES (with limits L1-L5) | OUT OF SCOPE (H2N4) | ARA2:60 | none here; H2N2.lean (assumes the operator inequality hQ); H2N4.lean (local commit 26eca5021f, after the pin: the inequality proved for the discretised operators) | - | DEC:45-49 limits travel with the word | for G8b to count: see RESULT.md "What H2N4 must deliver" |
| G8b | alt | PASSES (with limits L1-L5) | OUT OF SCOPE (H2N4) | as canonical | as canonical | - | as canonical | as canonical |
| G8c | canonical | PASSES by criterion B; criterion A FAILS beside it; chosen after grading | CITED (criterion B) | DEC:37 (B), DEC:38 (A), DEC:40 (after grading); ARA2:61 | SV2: `SV2C.tau_advances`, `SV2C.chain_advances`, `SV2C.no_closed_loop`, `SV2C.luminal_return`, `SV2C.boosted_backward`; GTL3: `G8c_critA_instantaneous_outside_cone` (A's content), `revised_carries_both` (both readings in the certified object) | SV2 twins `tau_advances_spacelike`, `chain_any_sign`, `luminal_return_zero` fail (no_closed_loop is a one-line corollary of chain_advances; boosted_backward has no twin); GTL3 twins fail | that form B's clock gradient is future timelike and every signal leg has d tau >= 0 (the record's physics, CF:66), not Lean | criterion A's FAILS is GTL4's row content; printed here beside B as the decision requires |
| G8c | alt | as canonical | CITED (criterion B) | as canonical | as canonical | as canonical | as canonical | as canonical |
| G9 | canonical | PASSES | CERTIFIED UNDER STATED HYPOTHESES | ARA3:47 within published bounds; C8:75 (alpha2); CFG291 FROZEN_CRITERIA:153-154 (alpha1) | `G9_canonical` (GTL1, alpha2), `G9_alpha1_canonical` (GTL2) | both fail | see "G9 hypotheses" below | a direct beta = 0 derivation with the Pi^6 blend and a moving Sun; a sourced read of the Shao & Wex interval |
| G9 | alt | PASSES | CERTIFIED UNDER STATED HYPOTHESES | as canonical | `G9_alt` (GTL1), `G9_alpha1_alt` (GTL2) | both fail | as canonical | as canonical |
| G10a | canonical | PASSES | CERTIFIED (GTL1) | OD:25 line 0.0660 | `G10a_canonical` (GTL1) | fails | CF:24 quotes 0.0560 for the same row | not redone here |
| G10a | alt | PASSES | CERTIFIED (GTL1) | as canonical | `G10a_alt` (GTL1) | fails | - | not redone here |
| G10b | alt | PASSES (canonical FAILS: GTL4's) | CERTIFIED (GTL1) | CF:25 line 0.15 | `G10b_alt` (GTL1); GTL3 `G10_not_moved_by_G10b` (G10 FAILS either way) | fails | - | not redone here |
| G11c | canonical | PASSES | CERTIFIED (GTL1) | V3WC:95 | `G11c_canonical` (GTL1) | fails | weak power | not redone here |
| G11c | alt | PASSES | CERTIFIED (GTL1) | as canonical | `G11c_alt` (GTL1) | fails | - | not redone here |
| G12 | canonical | PASSES | CERTIFIED (GTL1: citation + rule) | ARA3:50 | `DR4RES1.lfl1_vector_canonical`, `lfl1_vector_gap_canonical`, `mwb1_vector_canonical` (cited by GTL1), `G12_canonical_rule` (GTL1) | fail | numbers are DR4RES1's; a pass by the letter without power | not redone here |
| G12 | alt | PASSES | CERTIFIED (GTL1: citation + rule) | as canonical | `DR4RES1.*_alt`, `G12_alt_rule` | fail | as canonical | not redone here |
| G14 | canonical | PASSES (by construction) | BLOCKED: NEEDS A FROZEN LINE | ARA3:52 (no number) | GTL2's partial theorems (`G14_shared_H0free`, `G14_tied_canonical`, ...) stay; PROPOSED: `G14_under_P14a` (reads PASSES), `G14_under_P14b_canonical` (reads not PASSES) | twins fail | - | the owner's choice of pass line (P14a, P14b, another, or none) |
| G14 | alt | PASSES (by construction) | BLOCKED: NEEDS A FROZEN LINE | as canonical | P14a as canonical (no footing enters); `G14_under_P14b_alt` (reads not PASSES) | twins fail | - | as canonical |
| R21 | canonical | PASSES (outside the gate list) | CERTIFIED | FRZ1 FROZEN_CRITERIA:56 "gate **Delta chi^2 <= 4**" (JNT2:45, XJ1:74 apply it) | `R21_canonical` (GTL3): 2.87 <= 4 | fails (6.37 in place) | the older matter-level gate, no gas physics (SCORECARD:178) | R21 alt FAILS (6.37): GTL4's |

## G0a hypotheses (each: source; tested?)

- **H-sympy.** The step from the record's exact reduced Lagrangian to L2s. Source: w1_ppn.py lines 27-50, 87 executed at
  the pin. TESTED by sympy: epsilon^0 and epsilon^1 parts 0, epsilon^2 part minus L2s = 0, no undifferentiated Phi or
  Psi; the planted twin bites. Not Lean.
- **H-weak.** Phi, Psi, P and a0 of one order epsilon, small against c^2 / r. Source: the regime of the record's own
  expansion (W1). NOT TESTED as a bound here (it is the definition of the limit).
- **H-screen.** The screening term (gamma_L / 2)(D.P)^2 negligible: the region r >> L*. Source: the record's own switch
  `gLuse = 0` (w1_ppn.py:49). NOT TESTED here; inside L* the record's hedgehog (V3W README:34) replaces the law.
- **H-vac.** Lambda = mu_K = 0. Source: w1_ppn.py:96 (the record's expansion does the same). NOT TESTED at P9: with
  mu_K = 1e9 / Mpc the K(Q) term adds the cold component's own response, which form B handles by rules (rule 6, G0b's
  charge), not by the action.
- **H-flux.** The exterior Phi-momentum equals -m / K (the mass seen from outside). Source: the record's hedgehog,
  V3W README:34 (K3, residual 0); GTL2 `G5_hedgehog`. TESTED in the record (residual 0) and in GTL2's Lean.
- **H-slip.** Psi' = Phi'. Source: GTL2 `G5_slip_zero` (under GTL2's H2, H3). CERTIFIED by GTL2 under its hypotheses.
- **Domain.** K P < a0 (the logarithm's domain) and Phi' >= 0. Stated in the theorem; not tested separately.

## G8a hypotheses

- **FRW reduction.** The record's beta = 0 route eliminates the lapse and shift perturbations (c5_health.py
  `frw_reduce(LF1, True)`). TESTED: re-executed at the pin, the kinetic matrix equals c5_health.out:31 string for
  string; the planted K(Q) sign flip breaks the equality.
- **K'' = 2 mu_K^2 >= 0.** From the record's K(Q) = mu_K^2 (Q - 1)^2 (FINAL_THEORY:22). Proved in Lean
  (`G8a_KQ_second`).
- **eta = 0, beta = 0.** C5 README:18 "β = 0 and η = 0 **exactly**." The action as adopted.
- **a, K, N > 0, H != 0.** The FRW background with expansion; Minkowski (H = 0) is covered only by the tensor check.
- **The Pi^6 blend.** The kinetic matrix carries no gamma_L (sympy); the sigma-eliminated coefficient is positive for
  every gamma_L >= 0, including the blend's quadratic part 0 at Pi-bar = 0 (QX19: f(0) = f'(0) = 0, GTL2's citation).
- **Minkowski tensor sector.** The lane's own transverse-traceless ansatz substituted into C5's Lagrangian lines
  (DEPARTURE: an ansatz of this lane, stated in the script). Lean: 1/(16K) > 0, omega^2 = k^2.
- **Minkowski scalar sector.** NOT in Lean: on Minkowski the shift constraint freezes zeta (C5's "2 + omega = 0 pair");
  the record states the omega = 0 mode has positive energy at every k (C5 README:11, numerics).
- **Other backgrounds.** C5's WKB scope (C5 README:7) for static and galaxy backgrounds: NOT in Lean.

## G9 hypotheses (the certificates are GTL1's alpha2 and GTL2's alpha1 theorems)

- alpha-hat1 (strong field, binary pulsars) = alpha1 for form B. NOT TESTED.
- The beta = 0 value rests on A22 and C8's estimate, not on X15's formula, which has beta in a denominator
  (TABLE:51). NOT TESTED by a direct beta = 0 derivation with the Pi^6 blend.
- The Sun at rest in the khronon frame is asserted (FN1 decision:25); the moving-Sun row reads "PASS (moving Sun,
  scoped)" (CLOSURE_FINAL:65), with C8's leaf-tilt estimate 1.7e-7 of the bound (certified by GTL1). TESTED in scope.
- The Shao & Wex and LLR numbers carry DOOR11:22's provenance flag (no committed verification of the numbers). NOT
  TESTED.
- The residual 3.6e-10 bounds the computed alpha1, alpha2 (V3S final verdict:60): the record's sympy, not Lean.

## Counts (per footing, never pooled; 17 ledger lines each)

| lane word | canonical | alt |
|---|---|---|
| CERTIFIED (this lane or GTL1 / GTL2) | 9: G1, G3, G4, G5, G6, G10a, G11c, G12, R21 | 9: G1, G3, G4, G5, G6, G10a, G10b, G11c, G12 |
| CERTIFIED (aggregation only) | 1: G8 | 1: G8 |
| CERTIFIED UNDER STATED HYPOTHESES | 3: G0a, G8a, G9 | 3: G0a, G8a, G9 |
| CITED | 1: G8c (criterion B) | 1: G8c (criterion B) |
| OUT OF SCOPE (H2N4) | 1: G8b | 1: G8b |
| BLOCKED: NEEDS A FROZEN LINE | 2: G7, G14 | 2: G7, G14 |
| BLOCKED: NOT A MATHEMATICAL STATEMENT | 0 | 0 |

**The ten PASSES gates, fully certified (the gate's own statement and every PASSES sub-row carry a certificate):**
7 per footing: G1, G3, G4, G5, G6, G9 (under stated hypotheses), G12. Not: G7 and G14 (blocked), G8 (G8b not
certified here; G8a under hypotheses; G8c cited for criterion B, chosen after grading).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
