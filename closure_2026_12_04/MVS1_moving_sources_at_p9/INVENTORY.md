# MVS1 inventory: where each passing row's solution comes from, at which mu_K, static or moving

Criteria `FROZEN_CRITERIA.md` (2dfb60217b). Written before any script of this lane. Quotes are short; path:line as read
on 2026-12-04. The release-day folder under `dr4_push_2026_11_05/` is not read: G12 is quoted through TABLE.md and
GTL1. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Abbreviations: TABLE = `closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`; GTL1 =
`closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md`.

## Summary

| row | deciding number (TABLE) | where computed | mu_K there | source moves? |
|---|---|---|---|---|
| G1 | max Q2 1.9e-34 s^-2 (3.6e-8 of Park) | C6 (static, O(eps), uniform Galactic field); V3X Route F / Richardson | 0 (C4-literal; v3s mu_K < 0.1 per Mpc) | no. Beside: MS3 moving Sun, Cassini <= 0.063, at mu_K = 0 |
| G2 | gamma_v - 1 = 8.1e-6 (20 kAU, 24 pc) | C6 static hedgehog (CQ2 V3S-REST) | 0 | no. Beside: CQ2 V3S-MOVE (X15 linear, Minkowski): gamma_r = 1 |
| G3 | gamma - 1 <= 9.8e-14 / 1.3e-13, beta - 1 <= 1.1e-12 (V3W); Mars 0.173 (C6) | V3W W1 (PN, O(GM)); C6 static hedgehog GM/L*^2 | V3W: mu_K < 0.1 per Mpc; C6: 0 | no. Beside: MS3 moving Sun, Mars <= 0.617, mu_K = 0 |
| G6 | L* floor 21.68 / 22.85 pc (D10) | D10, Plummer cluster in the Galaxy's field, stiffened static field equation | 0 | no |
| G9 | alpha1 = alpha2 = 0 at PPN order; leaf-tilt 1.7e-7 of the bound | A22 / X15 (linear, Minkowski); C8 estimate | X15: 0.1 and 0.03 per Mpc | yes, linear (X15 S0-5; G9P1 today, mu_K symbolic) |
| G12 | MWB1 NOT DIAGNOSTIC; LFL1 LEVEL | form B's static Milky Way curve (the law inside R_3) | the law (no mu_K) | no (source stationary) |

No row's deciding number was computed at P9. The re-grades at P9 (FBR1) carried G1, G3, G6, G9 and G12 unchanged
(FBR1 RESULT:163-165); JDB1 Case B reads them as rule 6's (law's halo inside R_3).

## Item by item

| path:line | short quote | bearing |
|---|---|---|
| TABLE:40 | "moving Sun, Cassini at most 0.063 of the line" | G1 cites a moving solution beside its static one |
| `covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini.py:8` | "static, O(eps), p = K P, Phi = ln N" | G1, G2, G3 static solver |
| `covariant_push_2026_10_22/C6_literal_cassini/README.md:103` | "It is O(ε) and static, in a uniform Galactic field." | static, source at rest |
| same, `:45-47` | "Mars 0.173, Saturn 0.035 and Earth 0.028"; "γ_v − 1 = 8.1e-6 (24 pc)" | G3, G2 static numbers |
| `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md:20` | "γ − 1 = 0 at O(GM); remainder ≤ 9.8e-14 out to 10 AU" | G3 PPN, static |
| same, `:86` | "S4's μ_K < 0.1 Mpc⁻¹ bound" | V3W's mu_K: v3s, not P9 |
| `action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md:18-20` | "The upstream Mach number V/c_gal is 234-490"; "R_A = 2GM/V^2 = 0.037 AU" | moving Sun, nonlinear, hypersonic at mu_K = 0 |
| same, `:21-28` | "the wind sweeps the static hedgehog away"; "about rho0, not Phi_N/gamma" | the static hedgehog is absent at the planets when the Sun moves |
| same, `:41-43` | "dominated by the conservative Bernoulli cap on the excised core" | the record's moving bound is the core cap (KA6) |
| same, `:91` | "PN order, mu_K = 0, screening term dropped, axisymmetric" | mu_K = 0 |
| `action_search_2026_11_05/AC15_moving_sun_nonlinear/grade.py:82` | "Bernoulli cap inside r_in (exact in M_cell)" | the cap scales with Mach^2, so with 1/c^2 |
| `closure_2026_11_06/MS3_moving_sun_light/README.md:35-49` | "PASS (moving Sun, scoped)"; "G1 Mars \| [0, 0.617]"; "G3 Cassini \| [1.6e-7, 0.063]" | the record's moving-Sun word |
| same, `:87` | "Scope as AC15, AC24, MS1 and MS2: PN order, mu_K = 0" | not at P9 |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:13-15` | "V3S-REST (static hedgehog ...)"; "V3S-MOVE (X15: at β = 0 a moving binary carries no hedgehog): γ_r ≡ 1" | G2: both a static and a moving prediction, v3s point |
| `rebuild_2026_10_22/X15_c1_preferred_frame/README.md:44` | "The static source gives n = ψ = −(KM/k²)(1 + 2/(L★²k²))" | KA2's static known answer |
| same, `:46-53` | "at β = 0 the moving-source linear solution does not carry the hedgehog"; "the limits β → 0⁺ and w → 0 do not commute" | KA3's moving known answer; Minkowski, rho_tau = 0 |
| same, `:28-34` | "intact only while subsonic"; "Subsonic is not guaranteed" | galaxies, beta > 0, mu_K 0.1 |
| same, `:136-137` | "Ostriker-form bound"; drag "4πG·GM·ρ lnΛ/w²" (A1, line 172) | KA4's drag known answer |
| same, `:190-192` | "The β = 0 moving Sun is not solved."; "c₀ = √(γ_Lρ_τ) = √(GM/r), the local circular speed" | open in X15; AC15 / MS3 later solved it at mu_K = 0 |
| `covariant_push_2026_10_22/C8_instantaneous/README.md:73-75` | "A22's α₁ = α₂ = 0 at PPN order stands"; "(r/L★)² = 4.1e-14 at 1 AU" | G9's leaf-tilt estimate; applies to a hedgehog at rest |
| `finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md:25` | "Still asserted, not shown: ... the Sun is at rest in the khronon frame" | frame F-own is an assertion |
| `closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md:101` (committed today, after this lane's criteria) | "P = 0. Every metric component equals GR's at every k and v" | G9: a covariant moving solution at beta = 0, linear, mu_K symbolic |
| same, `:112-115` | "No background P charge"; "Linear theory holds for r >> R_A" | G9P1's setting leaves rho0 > 0 and the core open |
| `doors_push_2026_10_22/D10_native_Lstar/README.md:8-9` | "Each cluster is a Plummer sphere at its own R_GC."; "L★_95 = 21.68 pc (canonical), 22.85 pc (alt)" | G6 static |
| same, `:35-36` | "Pal 4: 2.16 / 1.28 / 1.07 / 1.01 / 0.97 km/s"; "Pal 14: 1.41 / 0.90 / 0.71 / 0.62 / 0.56" | the static boost at L* 24 pc against Newton (criteria cited 30-32; D2) |
| same, `:26` | "No finite L★ beats Newton" | the row passes on near-Newtonian dispersions |
| TABLE:62 | "MWB1: every row NOT DIAGNOSTIC; LFL1 vector LEVEL" | G12, read through TABLE |
| `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md:67` | "the Milky Way's rows to 82 kpc, the" (wide-binary row and the sealed curve) "lie inside it" | G12 and G2 are inside the Milky Way's R_3 |
| `closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md:63` | "extra inward acceleration G M mu^2 / 2 = 6.97e-8 m/s^2" | KA2(c), the static P9 solution without rule 6 |
| same, `:76-78` | "a star has no R_3 of its own in the Galaxy" | frame F-R3 for the Sun, binaries and (by the same extrapolation) the outer globulars |
| same, `:29-31` | free-falling-clock branch "focused ambient density at Mars is 4e-19 kg/m^3 even at 1 km/s" | the record's one moving-ambient number at P9 (Case A) |
| `closure_2026_12_03/FBR1_form_b_rows_at_p9/DEPARTURES.md:19-22` | "V3X, and therefore A1's run, set mu_K = 0"; "1 / mu_K = 206 AU" | the static Solar-System background is mu_K = 0 everywhere in the record |
| `closure_2026_12_04/KSC1_khronon_strong_coupling_scale/RESULT.md:129-136` | "The khronon's response to orbital motion is therefore beyond linear order" | the question of this lane |
| same, `:156` | "A moving-source solution, which is needed to turn D2 into a graded statement." | not covered by KSC1 |
| GTL1:34-57 | G1, G2, G3, G6, G9 certified on the static numbers above | the Lean ledgers certify the arithmetic of static numbers (G3's 0.617 is the mu_K = 0 moving Sun) |

## What is missing in the record

- A moving source at P9 with mu_K in the operator: none. AC15 / MS1-MS3 are at mu_K = 0; X15 and G9P1 are linear,
  without background charge (G9P1 shows its result is mu_K-free).
- The outer globulars moving through the Milky Way's clock: none at any mu_K.
- The wide binary's centre of mass moving through the clock: CQ2's V3S-MOVE (linear, Minkowski) only.
