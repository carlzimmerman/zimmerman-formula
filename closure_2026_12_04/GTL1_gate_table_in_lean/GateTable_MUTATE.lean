/-
GTL1 TWINS (closure_2026_12_04/GTL1_gate_table_in_lean): form B's gate table G0-G15 as a Lean ledger.
Every literal from a source is an exact rational tagged /- fact <id> -/ and read from gtl1_facts.json (sources at origin
21899674e4, `git show <commit>:<path>`); every gate word is TABLE.md's, tagged /- word <row>.<footing> -/.
gtl1_audit.py checks each tag against its fact and each fact against its source line.
A theorem here certifies the step from the quoted numbers (or quoted sub-row words) to the row's word under the quoted
line. It certifies nothing about the inputs, the physics, the data or the code that produced the numbers.
Cited, not restated: FBL1.fbr1_every_stage_beyond_line_c / _a (G11a, 0.5-1.1 Mpc group) and DR4RES1's lfl1_* / mwb1_* /
wb_* theorems (G12, G15).
The registered Gaia DR4 wide-binary label is UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
-- Every theorem below carries one planted error and must FAIL to compile; each is its own
-- declaration, so Lean reports each failure separately (gtl1_twins.py maps errors to twins).
import Mathlib

namespace GTL1

/-- TABLE.md's three row words. -/
inductive Word | passes | fails | notDecided
  deriving DecidableEq, Repr

/-- TABLE.md's reading rule for a gate with sub-rows (TABLE.md lines 25-27). -/
def agg (ws : List Word) : Word :=
  if Word.fails ∈ ws then Word.fails else if Word.notDecided ∈ ws then Word.notDecided else Word.passes

/-- MWB1 row labels and the LFL1 vector label, as far as G12's rule needs them. -/
inductive MwLabel | notDiagnostic | excluded | other
  deriving DecidableEq, Repr
inductive LflLabel | level | formBPreferred | rivalPreferred
  deriving DecidableEq, Repr

/-- ARA3 FROZEN_CRITERIA.md line 50: G12 PASSES iff no MWB1 row reads EXCLUDED and LFL1 does not prefer the rival. -/
def g12 (rows : List MwLabel) (l : LflLabel) : Word :=
  if MwLabel.excluded ∈ rows ∨ l = LflLabel.rivalPreferred then Word.fails else Word.passes

-- Arithmetic rows.

/-- TWIN of G1_canonical: planted g1.c.q2max -> 1.04e-26. Must fail. -/
theorem TWIN_G1_canonical :
    (/- planted g1.c.q2max -/ (104 / 10 ^ 28 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.c.rich -/ (160865 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.c.routeF -/ (160875 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.cassini_ms -/ (63 / 10 ^ 3 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G1_alt: planted g1.a.rich -> 6e-27. Must fail. -/
theorem TWIN_G1_alt :
    (/- fact g1.a.q2max -/ (158 / 10 ^ 36 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- planted g1.a.rich -/ (6 / 10 ^ 27 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.a.routeF -/ (136898 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.cassini_ms -/ (63 / 10 ^ 3 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G2_canonical: planted g2.gv_minus_1 -> 0.17. Must fail. -/
theorem TWIN_G2_canonical :
    ¬ ((/- fact line.g2.c.lo -/ (11614 / 10 ^ 4 : ℚ)) ≤ 1 + (/- planted g2.gv_minus_1 -/ (17 / 10 ^ 2 : ℚ)) ∧ 1 + (/- planted g2.gv_minus_1 -/ (17 / 10 ^ 2 : ℚ)) ≤ (/- fact line.g2.c.hi -/ (11814 / 10 ^ 4 : ℚ))) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G2_alt: planted g2.gv_minus_1 -> 0.2. Must fail. -/
theorem TWIN_G2_alt :
    ¬ ((/- fact line.g2.a.lo -/ (11917 / 10 ^ 4 : ℚ)) ≤ 1 + (/- planted g2.gv_minus_1 -/ (2 / 10 ^ 1 : ℚ)) ∧ 1 + (/- planted g2.gv_minus_1 -/ (2 / 10 ^ 1 : ℚ)) ≤ (/- fact line.g2.a.hi -/ (12267 / 10 ^ 4 : ℚ))) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G3_canonical: planted g3.c.gamma -> 4.6e-5. Must fail. -/
theorem TWIN_G3_canonical :
    (/- planted g3.c.gamma -/ (46 / 10 ^ 6 : ℚ)) < (/- fact line.s1.gamma -/ (23 / 10 ^ 6 : ℚ)) ∧ (/- fact g3.c.beta -/ (11 / 10 ^ 13 : ℚ)) < (/- fact line.s1.beta -/ (1 / 10 ^ 4 : ℚ)) ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.saturn -/ (35 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars_ms -/ (617 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) * ((/- fact g3.lstar_ref -/ (24 : ℚ)) / (/- fact line.g6.c.floor -/ (2168 / 10 ^ 2 : ℚ))) ^ 2 < 1 := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G3_alt: planted g3.a.beta -> 2e-4. Must fail. -/
theorem TWIN_G3_alt :
    (/- fact g3.a.gamma -/ (13 / 10 ^ 14 : ℚ)) < (/- fact line.s1.gamma -/ (23 / 10 ^ 6 : ℚ)) ∧ (/- planted g3.a.beta -/ (2 / 10 ^ 4 : ℚ)) < (/- fact line.s1.beta -/ (1 / 10 ^ 4 : ℚ)) ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.saturn -/ (35 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars_ms -/ (617 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) * ((/- fact g3.lstar_ref -/ (24 : ℚ)) / (/- fact line.g6.a.floor -/ (2285 / 10 ^ 2 : ℚ))) ^ 2 < 1 := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G4_canonical: planted g4.c.dv -> 1e-15. Must fail. -/
theorem TWIN_G4_canonical :
    (/- fact line.g4.lo -/ (-3 / 10 ^ 15 : ℚ)) ≤ -(/- planted g4.c.dv -/ (1 / 10 ^ 15 : ℚ)) ∧ (/- planted g4.c.dv -/ (1 / 10 ^ 15 : ℚ)) ≤ (/- fact line.g4.hi -/ (7 / 10 ^ 16 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G4_alt: planted g4.a.dv -> 4e-15. Must fail. -/
theorem TWIN_G4_alt :
    (/- fact line.g4.lo -/ (-3 / 10 ^ 15 : ℚ)) ≤ -(/- planted g4.a.dv -/ (4 / 10 ^ 15 : ℚ)) ∧ (/- planted g4.a.dv -/ (4 / 10 ^ 15 : ℚ)) ≤ (/- fact line.g4.hi -/ (7 / 10 ^ 16 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G6_canonical: planted g6.c.lstar -> 21.6. Must fail. -/
theorem TWIN_G6_canonical :
    (/- fact line.g6.c.floor -/ (2168 / 10 ^ 2 : ℚ)) ≤ (/- planted g6.c.lstar -/ (216 / 10 ^ 1 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G6_alt: planted g6.a.lstar -> 22.8. Must fail. -/
theorem TWIN_G6_alt :
    (/- fact line.g6.a.floor -/ (2285 / 10 ^ 2 : ℚ)) ≤ (/- planted g6.a.lstar -/ (228 / 10 ^ 1 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G9_canonical: planted g9.resid -> 3.6e-7. Must fail. -/
theorem TWIN_G9_canonical :
    (/- planted g9.resid -/ (36 / 10 ^ 8 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt -/ (41 / 10 ^ 15 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt_ratio -/ (17 / 10 ^ 8 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G9_alt: planted g9.tilt -> 4.1e-7. Must fail. -/
theorem TWIN_G9_alt :
    (/- fact g9.resid -/ (36 / 10 ^ 11 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- planted g9.tilt -/ (41 / 10 ^ 8 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt_ratio -/ (17 / 10 ^ 8 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G10a_canonical: planted g10a.c.rms -> 0.0700. Must fail. -/
theorem TWIN_G10a_canonical :
    (/- planted g10a.c.rms -/ (700 / 10 ^ 4 : ℚ)) ≤ (/- fact line.g10a -/ (660 / 10 ^ 4 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G10a_alt: planted g10a.a.rms -> 0.0670. Must fail. -/
theorem TWIN_G10a_alt :
    (/- planted g10a.a.rms -/ (670 / 10 ^ 4 : ℚ)) ≤ (/- fact line.g10a -/ (660 / 10 ^ 4 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G10b_canonical: planted g10b.c.tilt -> 0.140. Must fail. -/
theorem TWIN_G10b_canonical :
    (/- fact line.g10b -/ (15 / 10 ^ 2 : ℚ)) < (/- planted g10b.c.tilt -/ (140 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G10b_alt: planted g10b.a.tilt -> 0.160. Must fail. -/
theorem TWIN_G10b_alt :
    (/- planted g10b.a.tilt -/ (160 / 10 ^ 3 : ℚ)) ≤ (/- fact line.g10b -/ (15 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G10d_canonical: planted g10d.c -> 0.140. Must fail. -/
theorem TWIN_G10d_canonical :
    (/- fact line.g10d -/ (15 / 10 ^ 2 : ℚ)) < (/- planted g10d.c -/ (140 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G10d_alt: planted g10d.a -> 0.149. Must fail. -/
theorem TWIN_G10d_alt :
    (/- fact line.g10d -/ (15 / 10 ^ 2 : ℚ)) < (/- planted g10d.a -/ (149 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G11a_canonical_outer_group: planted g11a.c.g13_sig -> -1.9. Must fail. -/
theorem TWIN_G11a_canonical_outer_group :
    (/- fact line.g11a.group -/ (2 : ℚ)) < |(/- planted g11a.c.g13_sig -/ (-19 / 10 ^ 1 : ℚ))| := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G11a_alt_outer_group: planted g11a.a.g13_sig -> 1.5. Must fail. -/
theorem TWIN_G11a_alt_outer_group :
    (/- fact line.g11a.group -/ (2 : ℚ)) < |(/- planted g11a.a.g13_sig -/ (15 / 10 ^ 1 : ℚ))| := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G11a_canonical_beside_HFG1: planted hfg1.c.p -> 0.02. Must fail. -/
theorem TWIN_G11a_canonical_beside_HFG1 :
    (/- planted hfg1.c.p -/ (2 / 10 ^ 2 : ℚ)) < (/- fact line.g11a.p -/ (1 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G11a_alt_beside_HFG1: planted hfg1.a.p -> 0.011. Must fail. -/
theorem TWIN_G11a_alt_beside_HFG1 :
    (/- planted hfg1.a.p -/ (11 / 10 ^ 3 : ℚ)) < (/- fact line.g11a.p -/ (1 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G11c_canonical: planted g11c.c.A -> 1.5. Must fail. -/
theorem TWIN_G11c_canonical :
    |(/- planted g11c.c.A -/ (15 / 10 ^ 1 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.c.sA -/ (206 / 10 ^ 3 : ℚ)) ∧ |(/- fact g11c.c.D2 -/ (974 / 10 ^ 3 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.c.sD2 -/ (248 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G11c_alt: planted g11c.a.D2 -> 0.4. Must fail. -/
theorem TWIN_G11c_alt :
    |(/- fact g11c.a.A -/ (1035 / 10 ^ 3 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.a.sA -/ (187 / 10 ^ 3 : ℚ)) ∧ |(/- planted g11c.a.D2 -/ (4 / 10 ^ 1 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.a.sD2 -/ (227 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G13a_canonical: planted g13a.c.f2h2 -> 1.9. Must fail. -/
theorem TWIN_G13a_canonical :
    (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f1h1 -/ (364 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f1h2 -/ (331 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f2h1 -/ (339 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- planted g13a.c.f2h2 -/ (19 / 10 ^ 1 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.base -/ (441 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- TWIN of G13a_alt: planted g13a.a.f2h2 -> 1.95. Must fail. -/
theorem TWIN_G13a_alt :
    (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f1h1 -/ (364 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f1h2 -/ (331 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f2h1 -/ (339 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- planted g13a.a.f2h2 -/ (195 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.base -/ (441 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

-- Gates with sub-rows, and G12's rule.

/-- TWIN of G0_canonical_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G0_canonical_word :
    agg [(/- word G0a.canonical -/ Word.passes), (/- word G0b.canonical -/ Word.fails)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G0_alt_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G0_alt_word :
    agg [(/- word G0a.alt -/ Word.passes), (/- word G0b.alt -/ Word.fails)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G8_canonical_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G8_canonical_word :
    agg [(/- word G8a.canonical -/ Word.passes), (/- word G8b.canonical -/ Word.notDecided), (/- word G8c.canonical -/ Word.fails)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G8_alt_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G8_alt_word :
    agg [(/- word G8a.alt -/ Word.passes), (/- word G8b.alt -/ Word.notDecided), (/- word G8c.alt -/ Word.fails)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G10_canonical_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G10_canonical_word :
    agg [(/- word G10a.canonical -/ Word.passes), (/- word G10b.canonical -/ Word.fails), (/- word G10c.canonical -/ Word.fails), (/- word G10d.canonical -/ Word.fails)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G10_alt_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G10_alt_word :
    agg [(/- word G10a.alt -/ Word.passes), (/- word G10b.alt -/ Word.passes), (/- word G10c.alt -/ Word.fails), (/- word G10d.alt -/ Word.fails)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G11_canonical_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G11_canonical_word :
    agg [(/- word G11a.canonical -/ Word.fails), (/- word G11b.canonical -/ Word.notDecided), (/- word G11c.canonical -/ Word.passes)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G11_alt_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G11_alt_word :
    agg [(/- word G11a.alt -/ Word.fails), (/- word G11b.alt -/ Word.notDecided), (/- word G11c.alt -/ Word.passes)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G13_canonical_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G13_canonical_word :
    agg [(/- word G13a.canonical -/ Word.fails), (/- word G13b.canonical -/ Word.notDecided), (/- word G13c.canonical -/ Word.notDecided), (/- word G13d.canonical -/ Word.notDecided)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G13_alt_word: the gate word reversed to PASSES. Must fail. -/
theorem TWIN_G13_alt_word :
    agg [(/- word G13a.alt -/ Word.fails), (/- word G13b.alt -/ Word.notDecided), (/- word G13c.alt -/ Word.notDecided), (/- word G13d.alt -/ Word.notDecided)] = (/- planted word -/ Word.passes) := by
  decide

/-- TWIN of G12_canonical_rule: one MWB1 row planted EXCLUDED. Must fail. -/
theorem TWIN_G12_canonical_rule :
    g12 [MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, (/- planted word -/ MwLabel.excluded)] LflLabel.level = (/- word G12.canonical -/ Word.passes) := by
  decide

/-- TWIN of G12_alt_rule: one MWB1 row planted EXCLUDED. Must fail. -/
theorem TWIN_G12_alt_rule :
    g12 [MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, (/- planted word -/ MwLabel.excluded)] LflLabel.level = (/- word G12.alt -/ Word.passes) := by
  decide

-- Counts.

/-- The sixteen gate words G0-G15, canonical, in order (TABLE.md). -/
def gateWords_canonical : List Word := [
    (/- word G0.canonical -/ Word.fails),
    (/- word G1.canonical -/ Word.passes),
    (/- word G2.canonical -/ Word.fails),
    (/- word G3.canonical -/ Word.passes),
    (/- word G4.canonical -/ Word.passes),
    (/- word G5.canonical -/ Word.passes),
    (/- word G6.canonical -/ Word.passes),
    (/- word G7.canonical -/ Word.passes),
    (/- word G8.canonical -/ Word.fails),
    (/- word G9.canonical -/ Word.passes),
    (/- word G10.canonical -/ Word.fails),
    (/- word G11.canonical -/ Word.fails),
    (/- word G12.canonical -/ Word.passes),
    (/- word G13.canonical -/ Word.fails),
    (/- word G14.canonical -/ Word.passes),
    (/- word G15.canonical -/ Word.notDecided)]

/-- TWIN of count_passes_canonical: count planted 10. Must fail. -/
theorem TWIN_count_passes_canonical : gateWords_canonical.count Word.passes = (/- planted count -/ 10) := by
  decide

/-- TWIN of count_fails_canonical: count planted 7. Must fail. -/
theorem TWIN_count_fails_canonical : gateWords_canonical.count Word.fails = (/- planted count -/ 7) := by
  decide

/-- TWIN of count_notDecided_canonical: count planted 2. Must fail. -/
theorem TWIN_count_notDecided_canonical : gateWords_canonical.count Word.notDecided = (/- planted count -/ 2) := by
  decide

/-- Each gate word with whether a certificate (here or cited) covers it; only PASSES gates are marked. -/
def gateCert_canonical : List (Word × Bool) := [
    ((/- word G0.canonical -/ Word.fails), false),
    ((/- word G1.canonical -/ Word.passes), true),
    ((/- word G2.canonical -/ Word.fails), false),
    ((/- word G3.canonical -/ Word.passes), true),
    ((/- word G4.canonical -/ Word.passes), true),
    ((/- word G5.canonical -/ Word.passes), false),
    ((/- word G6.canonical -/ Word.passes), true),
    ((/- word G7.canonical -/ Word.passes), false),
    ((/- word G8.canonical -/ Word.fails), false),
    ((/- word G9.canonical -/ Word.passes), true),
    ((/- word G10.canonical -/ Word.fails), false),
    ((/- word G11.canonical -/ Word.fails), false),
    ((/- word G12.canonical -/ Word.passes), true),
    ((/- word G13.canonical -/ Word.fails), false),
    ((/- word G14.canonical -/ Word.passes), false),
    ((/- word G15.canonical -/ Word.notDecided), false)]

/-- TWIN of count_certified_passes_canonical: count planted 9 (every PASSES gate certified). Must fail. -/
theorem TWIN_count_certified_passes_canonical :
    (gateCert_canonical.filter (fun p => p.1 = Word.passes ∧ p.2 = true)).length = (/- planted count -/ 9) := by
  decide

/-- The sixteen gate words G0-G15, alt, in order (TABLE.md). -/
def gateWords_alt : List Word := [
    (/- word G0.alt -/ Word.fails),
    (/- word G1.alt -/ Word.passes),
    (/- word G2.alt -/ Word.fails),
    (/- word G3.alt -/ Word.passes),
    (/- word G4.alt -/ Word.passes),
    (/- word G5.alt -/ Word.passes),
    (/- word G6.alt -/ Word.passes),
    (/- word G7.alt -/ Word.passes),
    (/- word G8.alt -/ Word.fails),
    (/- word G9.alt -/ Word.passes),
    (/- word G10.alt -/ Word.fails),
    (/- word G11.alt -/ Word.fails),
    (/- word G12.alt -/ Word.passes),
    (/- word G13.alt -/ Word.fails),
    (/- word G14.alt -/ Word.passes),
    (/- word G15.alt -/ Word.notDecided)]

/-- TWIN of count_passes_alt: count planted 10. Must fail. -/
theorem TWIN_count_passes_alt : gateWords_alt.count Word.passes = (/- planted count -/ 10) := by
  decide

/-- TWIN of count_fails_alt: count planted 7. Must fail. -/
theorem TWIN_count_fails_alt : gateWords_alt.count Word.fails = (/- planted count -/ 7) := by
  decide

/-- TWIN of count_notDecided_alt: count planted 2. Must fail. -/
theorem TWIN_count_notDecided_alt : gateWords_alt.count Word.notDecided = (/- planted count -/ 2) := by
  decide

/-- Each gate word with whether a certificate (here or cited) covers it; only PASSES gates are marked. -/
def gateCert_alt : List (Word × Bool) := [
    ((/- word G0.alt -/ Word.fails), false),
    ((/- word G1.alt -/ Word.passes), true),
    ((/- word G2.alt -/ Word.fails), false),
    ((/- word G3.alt -/ Word.passes), true),
    ((/- word G4.alt -/ Word.passes), true),
    ((/- word G5.alt -/ Word.passes), false),
    ((/- word G6.alt -/ Word.passes), true),
    ((/- word G7.alt -/ Word.passes), false),
    ((/- word G8.alt -/ Word.fails), false),
    ((/- word G9.alt -/ Word.passes), true),
    ((/- word G10.alt -/ Word.fails), false),
    ((/- word G11.alt -/ Word.fails), false),
    ((/- word G12.alt -/ Word.passes), true),
    ((/- word G13.alt -/ Word.fails), false),
    ((/- word G14.alt -/ Word.passes), false),
    ((/- word G15.alt -/ Word.notDecided), false)]

/-- TWIN of count_certified_passes_alt: count planted 9 (every PASSES gate certified). Must fail. -/
theorem TWIN_count_certified_passes_alt :
    (gateCert_alt.filter (fun p => p.1 = Word.passes ∧ p.2 = true)).length = (/- planted count -/ 9) := by
  decide

end GTL1
