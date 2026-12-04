/-
GTL1 (closure_2026_12_04/GTL1_gate_table_in_lean): form B's gate table G0-G15 as a Lean ledger.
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

/-- G1 canonical (word PASSES): max Q2 at 24 pc and both routes of the second calculation sit at or below Park's line; moving-Sun Cassini below its line. -/
theorem G1_canonical :
    (/- fact g1.c.q2max -/ (186 / 10 ^ 36 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.c.rich -/ (160865 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.c.routeF -/ (160875 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.cassini_ms -/ (63 / 10 ^ 3 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- G1 alt (word PASSES): the same on alt. -/
theorem G1_alt :
    (/- fact g1.a.q2max -/ (158 / 10 ^ 36 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.a.rich -/ (136859 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.a.routeF -/ (136898 / 10 ^ 39 : ℚ)) ≤ (/- fact line.g1.park -/ (52 / 10 ^ 28 : ℚ)) ∧ (/- fact g1.cassini_ms -/ (63 / 10 ^ 3 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- G2 canonical (word FAILS): gamma_v = 1 + 8.1e-6 is outside Arm A's canonical band (FAILS). -/
theorem G2_canonical :
    ¬ ((/- fact line.g2.c.lo -/ (11614 / 10 ^ 4 : ℚ)) ≤ 1 + (/- fact g2.gv_minus_1 -/ (81 / 10 ^ 7 : ℚ)) ∧ 1 + (/- fact g2.gv_minus_1 -/ (81 / 10 ^ 7 : ℚ)) ≤ (/- fact line.g2.c.hi -/ (11814 / 10 ^ 4 : ℚ))) := by
  norm_num [abs_lt, abs_le]

/-- G2 alt (word FAILS): gamma_v = 1 + 8.1e-6 is outside Arm A's alt band (FAILS). -/
theorem G2_alt :
    ¬ ((/- fact line.g2.a.lo -/ (11917 / 10 ^ 4 : ℚ)) ≤ 1 + (/- fact g2.gv_minus_1 -/ (81 / 10 ^ 7 : ℚ)) ∧ 1 + (/- fact g2.gv_minus_1 -/ (81 / 10 ^ 7 : ℚ)) ≤ (/- fact line.g2.a.hi -/ (12267 / 10 ^ 4 : ℚ))) := by
  norm_num [abs_lt, abs_le]

/-- G3 canonical (word PASSES): S1 gamma and beta below their lines; S2 Mars, Saturn and moving-Sun Mars below their bounds; Mars rescaled by L*^-2 to the canonical floor still below. -/
theorem G3_canonical :
    (/- fact g3.c.gamma -/ (98 / 10 ^ 15 : ℚ)) < (/- fact line.s1.gamma -/ (23 / 10 ^ 6 : ℚ)) ∧ (/- fact g3.c.beta -/ (11 / 10 ^ 13 : ℚ)) < (/- fact line.s1.beta -/ (1 / 10 ^ 4 : ℚ)) ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.saturn -/ (35 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars_ms -/ (617 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) * ((/- fact g3.lstar_ref -/ (24 : ℚ)) / (/- fact line.g6.c.floor -/ (2168 / 10 ^ 2 : ℚ))) ^ 2 < 1 := by
  norm_num [abs_lt, abs_le]

/-- G3 alt (word PASSES): the same on alt, rescaled to the alt floor. -/
theorem G3_alt :
    (/- fact g3.a.gamma -/ (13 / 10 ^ 14 : ℚ)) < (/- fact line.s1.gamma -/ (23 / 10 ^ 6 : ℚ)) ∧ (/- fact g3.a.beta -/ (11 / 10 ^ 13 : ℚ)) < (/- fact line.s1.beta -/ (1 / 10 ^ 4 : ℚ)) ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.saturn -/ (35 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars_ms -/ (617 / 10 ^ 3 : ℚ)) < 1 ∧ (/- fact g3.mars -/ (173 / 10 ^ 3 : ℚ)) * ((/- fact g3.lstar_ref -/ (24 : ℚ)) / (/- fact line.g6.a.floor -/ (2285 / 10 ^ 2 : ℚ))) ^ 2 < 1 := by
  norm_num [abs_lt, abs_le]

/-- G4 canonical (word PASSES): |dv/c| <= 5.1e-32 lies inside the GW170817 window. -/
theorem G4_canonical :
    (/- fact line.g4.lo -/ (-3 / 10 ^ 15 : ℚ)) ≤ -(/- fact g4.c.dv -/ (51 / 10 ^ 33 : ℚ)) ∧ (/- fact g4.c.dv -/ (51 / 10 ^ 33 : ℚ)) ≤ (/- fact line.g4.hi -/ (7 / 10 ^ 16 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G4 alt (word PASSES): |dv/c| <= 6.2e-32 lies inside the GW170817 window. -/
theorem G4_alt :
    (/- fact line.g4.lo -/ (-3 / 10 ^ 15 : ℚ)) ≤ -(/- fact g4.a.dv -/ (62 / 10 ^ 33 : ℚ)) ∧ (/- fact g4.a.dv -/ (62 / 10 ^ 33 : ℚ)) ≤ (/- fact line.g4.hi -/ (7 / 10 ^ 16 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G6 canonical (word PASSES): the adopted L* 21.7 pc is at or above D10's canonical floor 21.68 pc. -/
theorem G6_canonical :
    (/- fact line.g6.c.floor -/ (2168 / 10 ^ 2 : ℚ)) ≤ (/- fact g6.c.lstar -/ (217 / 10 ^ 1 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G6 alt (word PASSES): the adopted L* 22.9 pc is at or above D10's alt floor 22.85 pc. -/
theorem G6_alt :
    (/- fact line.g6.a.floor -/ (2285 / 10 ^ 2 : ℚ)) ≤ (/- fact g6.a.lstar -/ (229 / 10 ^ 1 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G9 canonical (word PASSES): alpha2 clause: residual and leaf-tilt alpha2-equivalent below |alpha2| < 2.4e-7. -/
theorem G9_canonical :
    (/- fact g9.resid -/ (36 / 10 ^ 11 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt -/ (41 / 10 ^ 15 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt_ratio -/ (17 / 10 ^ 8 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- G9 alt (word PASSES): the same numbers on alt (the source gives one value for both footings). -/
theorem G9_alt :
    (/- fact g9.resid -/ (36 / 10 ^ 11 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt -/ (41 / 10 ^ 15 : ℚ)) < (/- fact line.g9.alpha2 -/ (24 / 10 ^ 8 : ℚ)) ∧ (/- fact g9.tilt_ratio -/ (17 / 10 ^ 8 : ℚ)) < 1 := by
  norm_num [abs_lt, abs_le]

/-- G10a canonical (word PASSES): SPARC rms 0.0563 at or below the 0.0660 line. -/
theorem G10a_canonical :
    (/- fact g10a.c.rms -/ (563 / 10 ^ 4 : ℚ)) ≤ (/- fact line.g10a -/ (660 / 10 ^ 4 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G10a alt (word PASSES): SPARC rms 0.0558 at or below the 0.0660 line. -/
theorem G10a_alt :
    (/- fact g10a.a.rms -/ (558 / 10 ^ 4 : ℚ)) ≤ (/- fact line.g10a -/ (660 / 10 ^ 4 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G10b canonical (word FAILS): FG1 tilt +0.170 above the 0.15 line (FAILS). -/
theorem G10b_canonical :
    (/- fact line.g10b -/ (15 / 10 ^ 2 : ℚ)) < (/- fact g10b.c.tilt -/ (170 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G10b alt (word PASSES): FG1 tilt +0.090 at or below the 0.15 line (PASSES). -/
theorem G10b_alt :
    (/- fact g10b.a.tilt -/ (90 / 10 ^ 3 : ℚ)) ≤ (/- fact line.g10b -/ (15 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G10d canonical (word FAILS): X-ray ellipticals +0.210 dex above the 0.15 line (FAILS). -/
theorem G10d_canonical :
    (/- fact line.g10d -/ (15 / 10 ^ 2 : ℚ)) < (/- fact g10d.c -/ (210 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G10d alt (word FAILS): X-ray ellipticals +0.189 dex above the 0.15 line (FAILS). -/
theorem G10d_alt :
    (/- fact line.g10d -/ (15 / 10 ^ 2 : ℚ)) < (/- fact g10d.a -/ (189 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G11a canonical (word FAILS): second failing clause: 1.3-2.7 Mpc group at -8.6 sigma, beyond 2 sigma (the 0.5-1.1 Mpc clause is FBL1's). -/
theorem G11a_canonical_outer_group :
    (/- fact line.g11a.group -/ (2 : ℚ)) < |(/- fact g11a.c.g13_sig -/ (-86 / 10 ^ 1 : ℚ))| := by
  norm_num [abs_lt, abs_le]

/-- G11a alt (word FAILS): the same on alt. -/
theorem G11a_alt_outer_group :
    (/- fact line.g11a.group -/ (2 : ℚ)) < |(/- fact g11a.a.g13_sig -/ (-86 / 10 ^ 1 : ℚ))| := by
  norm_num [abs_lt, abs_le]

/-- G11a canonical (word FAILS): beside the row (HFG1 host-free, own errors): chi^2 p 0.0013 below 0.01. -/
theorem G11a_canonical_beside_HFG1 :
    (/- fact hfg1.c.p -/ (13 / 10 ^ 4 : ℚ)) < (/- fact line.g11a.p -/ (1 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G11a alt (word FAILS): beside the row (HFG1 host-free, own errors): chi^2 p 0.0027 below 0.01 (HFG1 marks alt FRAGILE). -/
theorem G11a_alt_beside_HFG1 :
    (/- fact hfg1.a.p -/ (27 / 10 ^ 4 : ℚ)) < (/- fact line.g11a.p -/ (1 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G11c canonical (word PASSES): A within 2 sigma_tot of 1 on D1 and D2. -/
theorem G11c_canonical :
    |(/- fact g11c.c.A -/ (1129 / 10 ^ 3 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.c.sA -/ (206 / 10 ^ 3 : ℚ)) ∧ |(/- fact g11c.c.D2 -/ (974 / 10 ^ 3 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.c.sD2 -/ (248 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G11c alt (word PASSES): the same on alt. -/
theorem G11c_alt :
    |(/- fact g11c.a.A -/ (1035 / 10 ^ 3 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.a.sA -/ (187 / 10 ^ 3 : ℚ)) ∧ |(/- fact g11c.a.D2 -/ (890 / 10 ^ 3 : ℚ)) - 1| ≤ (/- fact line.g11c -/ (2 : ℚ)) * (/- fact g11c.a.sD2 -/ (227 / 10 ^ 3 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G13a canonical (word FAILS): G-OUT-M3 |Z| above 2 in all four OTA1 cells and in ZN4's base (FAILS). -/
theorem G13a_canonical :
    (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f1h1 -/ (364 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f1h2 -/ (331 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f2h1 -/ (339 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.c.f2h2 -/ (308 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.base -/ (441 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

/-- G13a alt (word FAILS): the same on alt. -/
theorem G13a_alt :
    (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f1h1 -/ (364 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f1h2 -/ (331 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f2h1 -/ (339 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.a.f2h2 -/ (307 / 10 ^ 2 : ℚ)) ∧ (/- fact line.g13a -/ (2 : ℚ)) < (/- fact g13a.base -/ (441 / 10 ^ 2 : ℚ)) := by
  norm_num [abs_lt, abs_le]

-- Gates with sub-rows, and G12's rule.

/-- G0 canonical: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G0_canonical_word :
    agg [(/- word G0a.canonical -/ Word.passes), (/- word G0b.canonical -/ Word.fails)] = (/- word G0.canonical -/ Word.fails) := by
  decide

/-- G0 alt: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G0_alt_word :
    agg [(/- word G0a.alt -/ Word.passes), (/- word G0b.alt -/ Word.fails)] = (/- word G0.alt -/ Word.fails) := by
  decide

/-- G8 canonical: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G8_canonical_word :
    agg [(/- word G8a.canonical -/ Word.passes), (/- word G8b.canonical -/ Word.notDecided), (/- word G8c.canonical -/ Word.fails)] = (/- word G8.canonical -/ Word.fails) := by
  decide

/-- G8 alt: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G8_alt_word :
    agg [(/- word G8a.alt -/ Word.passes), (/- word G8b.alt -/ Word.notDecided), (/- word G8c.alt -/ Word.fails)] = (/- word G8.alt -/ Word.fails) := by
  decide

/-- G10 canonical: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G10_canonical_word :
    agg [(/- word G10a.canonical -/ Word.passes), (/- word G10b.canonical -/ Word.fails), (/- word G10c.canonical -/ Word.fails), (/- word G10d.canonical -/ Word.fails)] = (/- word G10.canonical -/ Word.fails) := by
  decide

/-- G10 alt: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G10_alt_word :
    agg [(/- word G10a.alt -/ Word.passes), (/- word G10b.alt -/ Word.passes), (/- word G10c.alt -/ Word.fails), (/- word G10d.alt -/ Word.fails)] = (/- word G10.alt -/ Word.fails) := by
  decide

/-- G11 canonical: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G11_canonical_word :
    agg [(/- word G11a.canonical -/ Word.fails), (/- word G11b.canonical -/ Word.notDecided), (/- word G11c.canonical -/ Word.passes)] = (/- word G11.canonical -/ Word.fails) := by
  decide

/-- G11 alt: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G11_alt_word :
    agg [(/- word G11a.alt -/ Word.fails), (/- word G11b.alt -/ Word.notDecided), (/- word G11c.alt -/ Word.passes)] = (/- word G11.alt -/ Word.fails) := by
  decide

/-- G13 canonical: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G13_canonical_word :
    agg [(/- word G13a.canonical -/ Word.fails), (/- word G13b.canonical -/ Word.notDecided), (/- word G13c.canonical -/ Word.notDecided), (/- word G13d.canonical -/ Word.notDecided)] = (/- word G13.canonical -/ Word.fails) := by
  decide

/-- G13 alt: TABLE.md's word FAILS follows from its sub-row words under the reading rule. -/
theorem G13_alt_word :
    agg [(/- word G13a.alt -/ Word.fails), (/- word G13b.alt -/ Word.notDecided), (/- word G13c.alt -/ Word.notDecided), (/- word G13d.alt -/ Word.notDecided)] = (/- word G13.alt -/ Word.fails) := by
  decide

/-- G12 canonical: TABLE.md line 62, MWB1 'every row NOT DIAGNOSTIC', LFL1 'vector LEVEL'; the rule gives PASSES. -/
theorem G12_canonical_rule :
    g12 [MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic] LflLabel.level = (/- word G12.canonical -/ Word.passes) := by
  decide

/-- G12 alt: TABLE.md line 62, MWB1 'every row NOT DIAGNOSTIC', LFL1 'vector LEVEL'; the rule gives PASSES. -/
theorem G12_alt_rule :
    g12 [MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic, MwLabel.notDiagnostic] LflLabel.level = (/- word G12.alt -/ Word.passes) := by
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

theorem count_passes_canonical : gateWords_canonical.count Word.passes = 9 := by
  decide

theorem count_fails_canonical : gateWords_canonical.count Word.fails = 6 := by
  decide

theorem count_notDecided_canonical : gateWords_canonical.count Word.notDecided = 1 := by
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

theorem count_certified_passes_canonical :
    (gateCert_canonical.filter (fun p => p.1 = Word.passes ∧ p.2 = true)).length = 6 := by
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

theorem count_passes_alt : gateWords_alt.count Word.passes = 9 := by
  decide

theorem count_fails_alt : gateWords_alt.count Word.fails = 6 := by
  decide

theorem count_notDecided_alt : gateWords_alt.count Word.notDecided = 1 := by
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

theorem count_certified_passes_alt :
    (gateCert_alt.filter (fun p => p.1 = Word.passes ∧ p.2 = true)).length = 6 := by
  decide

-- Axioms used by every theorem (expected: propext, Classical.choice, Quot.sound at most; no sorryAx).
#print axioms G1_canonical
#print axioms G1_alt
#print axioms G2_canonical
#print axioms G2_alt
#print axioms G3_canonical
#print axioms G3_alt
#print axioms G4_canonical
#print axioms G4_alt
#print axioms G6_canonical
#print axioms G6_alt
#print axioms G9_canonical
#print axioms G9_alt
#print axioms G10a_canonical
#print axioms G10a_alt
#print axioms G10b_canonical
#print axioms G10b_alt
#print axioms G10d_canonical
#print axioms G10d_alt
#print axioms G11a_canonical_outer_group
#print axioms G11a_alt_outer_group
#print axioms G11a_canonical_beside_HFG1
#print axioms G11a_alt_beside_HFG1
#print axioms G11c_canonical
#print axioms G11c_alt
#print axioms G13a_canonical
#print axioms G13a_alt
#print axioms G0_canonical_word
#print axioms G0_alt_word
#print axioms G8_canonical_word
#print axioms G8_alt_word
#print axioms G10_canonical_word
#print axioms G10_alt_word
#print axioms G11_canonical_word
#print axioms G11_alt_word
#print axioms G13_canonical_word
#print axioms G13_alt_word
#print axioms G12_canonical_rule
#print axioms G12_alt_rule
#print axioms count_passes_canonical
#print axioms count_fails_canonical
#print axioms count_notDecided_canonical
#print axioms count_certified_passes_canonical
#print axioms count_passes_alt
#print axioms count_fails_alt
#print axioms count_notDecided_alt
#print axioms count_certified_passes_alt

end GTL1
