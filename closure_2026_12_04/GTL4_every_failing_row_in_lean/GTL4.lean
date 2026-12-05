/-
GTL4 (closure_2026_12_04/GTL4_every_failing_row_in_lean): the FAILS and NOT DECIDED rows of form B's gate table.
Every literal from a source is an exact rational tagged /- fact <id> -/ and read from gtl4_facts.json (sources at
origin 21f11e37cc, `git show <commit>:<path>`). gtl4_audit.py checks each tag against its fact and each fact against
its source line. Untagged literals are structural only (0, 1, 2 as written in a quoted line, and the constants of the
exponential bound), listed by the audit.
A theorem here certifies the step from the quoted numbers (or quoted words) to the row's word under the quoted line.
It certifies nothing about the inputs, the physics, the data or the code that produced the numbers.
Cited, compiled unchanged, not restated: JCL1.J1-J6, NOGO1.no_go / nogo1 (G0b); SV2C.*, SV2R.no_repair_in_class,
anisotropy_exact, anisotropy_ne_zero, omega0_strict_mono (G8c).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL4

/-- TABLE.md's row words. -/
inductive Word | passes | fails | notDecided
  deriving DecidableEq, Repr

/-- TABLE.md's reading rule for a gate or sub-row covering several rows (TABLE.md lines 25-27). -/
def agg (ws : List Word) : Word :=
  if Word.fails ∈ ws then Word.fails else if Word.notDecided ∈ ws then Word.notDecided else Word.passes

/-- Scorecard words (TABLE.md lines 28-29). -/
inductive SWord | passes | passesTrivially | equalsTheLaw | dependsUntested | noPower | fails
  deriving DecidableEq, Repr

/-- TABLE.md lines 28-29: PASSES, PASSES TRIVIALLY, EQUALS THE LAW -> PASSES; DEPENDS ON AN UNTESTED ASSUMPTION,
NO POWER -> NOT DECIDED; FAILS -> FAILS. -/
def mapS : SWord → Word
  | SWord.passes => Word.passes
  | SWord.passesTrivially => Word.passes
  | SWord.equalsTheLaw => Word.passes
  | SWord.dependsUntested => Word.notDecided
  | SWord.noPower => Word.notDecided
  | SWord.fails => Word.fails

/-! ## G0b (rules 5 and 6 are not solutions of the action) -/

/-- G0b glue (logic only): if rule 6 being derived would make one of NOGO1's routes meet its requirement, and no route
meets its requirement (the conclusion of the cited NOGO1.no_go under its hypotheses H1-H12), then rule 6 is not
derived, which is what ARA3's G0 line ("derived, not assumed") needs to read FAILS. -/
theorem G0b_glue {Route : Type} (Req : Route → Prop) (Derived : Prop)
    (hRoute : Derived → ∃ ρ, Req ρ) (hNo : ∀ ρ, ¬ Req ρ) : ¬ Derived := by
  intro hD
  obtain ⟨ρ, hρ⟩ := hRoute hD
  exact hNo ρ hρ

/-- G0b both footings (drawn, not delivered): the clock's own flow delivers at most 7 % (S-seed) and at most 12 %
(seeded) of the charge the adopted layout needs; both are below the whole (100 %). -/
theorem G0b_delivery :
    (/- fact g0b.deliv.seed.hi -/ (7 : ℚ)) < 100 ∧ (/- fact g0b.deliv.seeded.hi -/ (12 : ℚ)) < 100 := by
  norm_num

/-- FBR1 A3's marks. -/
inductive Mark | indep | holds | notRecomputed
  deriving DecidableEq, Repr

/-- A3 line 18: a door is shut only by NOT RECOMPUTED items. -/
def soleNR (rs : List Mark) : Bool := rs.all (fun m => m == Mark.notRecomputed)

/-- A3 line 16, clause 1 read literally: every result that shuts a door is INDEPENDENT or HOLDS AT P9 BY CHECK. -/
def clause1Literal (doors : List (List Mark)) : Bool := doors.all (fun rs => rs.all (fun m => m != Mark.notRecomputed))

inductive A3Word | failsAtP9Too | reopened | neither
  deriving DecidableEq, Repr

/-- A3 lines 16-18 read literally. -/
def a3Literal (doors : List (List Mark)) : A3Word :=
  if clause1Literal doors && !(doors.any soleNR) then A3Word.failsAtP9Too
  else if doors.any soleNR then A3Word.reopened else A3Word.neither

/-- The two doors of G0B_AT_P9.md lines 16-17: H10 shut by result 3 (NOT RECOMPUTED) and result 2 (HOLDS); AEK1 shut
by the fold (INDEPENDENT) and by negative inertia, a property of the key (INDEPENDENT). -/
def doorsP9 : List (List Mark) := [[Mark.notRecomputed, Mark.holds], [Mark.indep, Mark.indep]]

/-- G0b at P9 (FBR1 A3), literal reading: neither word follows. Clause 1 fails (door H10 lists result 3, NOT
RECOMPUTED) and no door is shut only by NOT RECOMPUTED items, so RE-OPENED does not follow either. Reported as a
reading-dependent MISMATCH of FBR1's step; TABLE.md's G0b word does not rest on it. -/
theorem G0b_A3_literal_neither : a3Literal doorsP9 = A3Word.neither := by decide

/-- ... and no door is shut only by NOT RECOMPUTED items (the half of A3's rule G0B_AT_P9.md states it used). -/
theorem G0b_A3_no_sole_NR : doorsP9.any soleNR = false := by decide

/-! ## G8c under criterion A (the light cone), printed beside the adopted criterion-B word -/

/-- G8c criterion A, canonical clause of AC18's A3 line: at both sampled cells the observer is outside the cone
(ct / r < 1), |dv| > 0 and |dO| > 0 (smallest values of each range), and the signal sits 4e15 above the
double-precision floor, more than the required 1e6. -/
theorem G8cA_canonical :
    ((/- fact ac18.c.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.c.r1.dv -/ (36 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.c.r1.dO -/ (6 / 10 ^ 77 : ℚ))) ∧
    ((/- fact ac18.c.r2.ctr -/ (3 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.c.r2.dv -/ (35 / 10 ^ 73 : ℚ)) ∧
      0 < (/- fact ac18.c.r2.dO -/ (3 / 10 ^ 83 : ℚ))) ∧
    (/- fact line.ac18.floor -/ (10 ^ 6 : ℚ)) < (/- fact ac18.floorratio -/ (4 * 10 ^ 15 : ℚ)) := by
  norm_num

/-- G8c criterion A, alt clause of AC18's A3 line. -/
theorem G8cA_alt :
    ((/- fact ac18.a.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.a.r1.dv -/ (92 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.a.r1.dO -/ (2 / 10 ^ 76 : ℚ))) ∧
    ((/- fact ac18.a.r2.ctr -/ (3 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.a.r2.dv -/ (89 / 10 ^ 73 : ℚ)) ∧
      0 < (/- fact ac18.a.r2.dO -/ (3 / 10 ^ 82 : ℚ))) ∧
    (/- fact line.ac18.floor -/ (10 ^ 6 : ℚ)) < (/- fact ac18.floorratio -/ (4 * 10 ^ 15 : ℚ)) := by
  norm_num

/-- AC18's A3 reads FAIL only if the clause holds on both footings (AC18 FROZEN_CRITERIA.md line 75). -/
theorem G8cA_label :
    ((/- fact ac18.c.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.c.r1.dv -/ (36 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.c.r1.dO -/ (6 / 10 ^ 77 : ℚ))) ∧
    ((/- fact ac18.a.r1.ctr -/ (30 / 10 ^ 2 : ℚ)) < 1 ∧ 0 < (/- fact ac18.a.r1.dv -/ (92 / 10 ^ 68 : ℚ)) ∧
      0 < (/- fact ac18.a.r1.dO -/ (2 / 10 ^ 76 : ℚ))) := by
  norm_num

/-- G8c, SV2's NO REPAIR IN CLASS at the canonical background (x = 1.15): for every alpha >= 0 (the healthy side,
which contains the window alpha <= 2.8e-15 and the larger alpha = 2.5e-5), the k -> 0 anisotropy
2x / (alpha (1+x)^2 + 2) stays positive. SV2R.anisotropy_exact gives the formula; this instance uses the quoted x. -/
theorem G8c_aniso_canonical (α : ℚ) (hα : 0 ≤ α) :
    0 < 2 * (/- fact ac18.x.c -/ (115 / 10 ^ 2 : ℚ)) / (α * (1 + (/- fact ac18.x.c -/ (115 / 10 ^ 2 : ℚ))) ^ 2 + 2) := by
  have h : 0 ≤ α * (1 + (115 / 10 ^ 2 : ℚ)) ^ 2 := mul_nonneg hα (by norm_num)
  apply div_pos (by norm_num)
  linarith

/-- G8c, the same at the alt background (x = 2.6). -/
theorem G8c_aniso_alt (α : ℚ) (hα : 0 ≤ α) :
    0 < 2 * (/- fact ac18.x.a -/ (26 / 10 ^ 1 : ℚ)) / (α * (1 + (/- fact ac18.x.a -/ (26 / 10 ^ 1 : ℚ))) ^ 2 + 2) := by
  have h : 0 ≤ α * (1 + (26 / 10 ^ 1 : ℚ)) ^ 2 := mul_nonneg hα (by norm_num)
  apply div_pos (by norm_num)
  linarith

/-! ## G10c (AGC 114905, Malin 1, the HUDs) -/

/-- G10c canonical, AGC 114905: the action's exact field misses QX4's RESCUED line (p >= 0.05), and so does SV4's
all-in-errors row; the large-scale field bound sits below the window's lower edge (Newtonian reading: NOT RESCUED,
field excluded); under the MOND reading the bound is at or above the edge (NOT EVALUABLE). -/
theorem G10c_AGC_canonical :
    (/- fact qx4.agc.c.p -/ (537 / 10 ^ 151 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.c.p -/ (7 / 10 ^ 22 : ℚ)) < (/- fact line.sv4.notrescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.c.bound -/ (18 / 10 ^ 3 : ℚ)) < (/- fact sv4.agc.c.edge -/ (70 / 10 ^ 3 : ℚ)) ∧
    (/- fact sv4.agc.c.edge -/ (70 / 10 ^ 3 : ℚ)) ≤ (/- fact sv4.agc.c.mond -/ (14 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- G10c alt, AGC 114905. -/
theorem G10c_AGC_alt :
    (/- fact qx4.agc.a.p -/ (315 / 10 ^ 179 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.a.p -/ (3 / 10 ^ 29 : ℚ)) < (/- fact line.sv4.notrescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact sv4.agc.a.bound -/ (15 / 10 ^ 3 : ℚ)) < (/- fact sv4.agc.a.edge -/ (71 / 10 ^ 3 : ℚ)) ∧
    (/- fact sv4.agc.a.edge -/ (71 / 10 ^ 3 : ℚ)) ≤ (/- fact sv4.agc.a.mond -/ (13 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- G10c canonical, Malin 1: QX4's exact-field p for both densities (A1, A2) below the RESCUED line. -/
theorem G10c_Malin_canonical :
    (/- fact qx4.mal.c.p -/ (381 / 10 ^ 13 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact qx4.malA2.c.p -/ (140 / 10 ^ 13 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- G10c alt, Malin 1. -/
theorem G10c_Malin_alt :
    (/- fact qx4.mal.a.p -/ (110 / 10 ^ 10 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) ∧
    (/- fact qx4.malA2.a.p -/ (713 / 10 ^ 21 : ℚ)) < (/- fact line.qx4.rescued -/ (5 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- The chi^2 survival function with 4 degrees of freedom, exp(-x/2) (1 + x/2) (a stated identity, not proved here). -/
noncomputable def p4dof (x : ℝ) : ℝ := Real.exp (-(x / 2)) * (1 + x / 2)

lemma exp_ge_pow4 (y : ℝ) (hy : 0 ≤ y) : (1 + y / 4) ^ 4 ≤ Real.exp y := by
  have h := Real.add_one_le_exp (y / 4)
  have h0 : 0 ≤ 1 + y / 4 := by linarith
  have e : Real.exp y = Real.exp (y / 4) ^ 4 := by
    rw [← Real.exp_nat_mul]
    congr 1
    push_cast
    ring
  rw [e]
  exact pow_le_pow_left₀ h0 (by linarith) 4

lemma p4dof_lt (x : ℝ) (hx : 0 ≤ x) (hbig : 20 * (1 + x / 2) < (1 + x / 8) ^ 4) : p4dof x < 1 / 20 := by
  unfold p4dof
  have he := exp_ge_pow4 (x / 2) (by linarith)
  have e8 : (1 + x / 2 / 4) = 1 + x / 8 := by ring
  rw [e8] at he
  have hpos := Real.exp_pos (x / 2)
  rw [Real.exp_neg, inv_mul_eq_div, div_lt_iff₀ hpos]
  linarith

/-- G10c canonical, Malin 1, SV4's best in-errors corner (chi^2 56.1 with 4 dof): p < 0.05 = 1/20. -/
theorem G10c_Malin_SV4_canonical : p4dof (/- fact sv4.mal.c.chi2 -/ (561 / 10 ^ 1 : ℝ)) < 1 / 20 :=
  p4dof_lt _ (by norm_num) (by norm_num)

/-- G10c alt, Malin 1, SV4's best in-errors corner (chi^2 71.4 with 4 dof). -/
theorem G10c_Malin_SV4_alt : p4dof (/- fact sv4.mal.a.chi2 -/ (714 / 10 ^ 1 : ℝ)) < 1 / 20 :=
  p4dof_lt _ (by norm_num) (by norm_num)

/-- G10c canonical, the HUDs: in HIW1's most favourable corner the HUD class's upper end stays below -0.10 (LOW STANDS
for H), but FRIDA's reaches -0.038, above it, so HIW1's frozen word (H AND F) is NO VERDICT; CDT1's matched-control
difference, from the quoted medians, exceeds its 0.3 dex line. -/
theorem G10c_HUD_canonical :
    (/- fact hiw1.h.c.hi -/ (-303 / 10 ^ 3 : ℚ)) < (/- fact line.hiw1.low -/ (-10 / 10 ^ 2 : ℚ)) ∧
    ¬ ((/- fact hiw1.f.c.hi -/ (-38 / 10 ^ 3 : ℚ)) < (/- fact line.hiw1.low -/ (-10 / 10 ^ 2 : ℚ))) ∧
    (/- fact line.cdt1.diag -/ (3 / 10 ^ 1 : ℚ)) < |(/- fact cdt1.c.hud -/ (-64 / 10 ^ 2 : ℚ)) - (/- fact cdt1.c.ctl -/ (5 / 10 ^ 3 : ℚ))| := by
  norm_num [abs_lt, abs_le, abs_of_neg]

/-- G10c alt, the HUDs: CDT1's matched-control difference on alt (HIW1's interval ends are not quoted for alt). -/
theorem G10c_HUD_alt :
    (/- fact line.cdt1.diag -/ (3 / 10 ^ 1 : ℚ)) < |(/- fact cdt1.a.hud -/ (-68 / 10 ^ 2 : ℚ)) - (/- fact cdt1.a.ctl -/ (-3 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_lt, abs_le, abs_of_neg]

/-! ## G11b (KiDS stacks with rule 6, scorecard rows 12 and 13) -/

/-- G11b both footings, row 12: KO2's KA-3b line (every recovered amplitude within 3 jackknife sigma) is missed by the
largest pull 3.11, so KO2's label is NO VERDICT (all known answers must pass). -/
theorem G11b_row12_KA3b :
    (/- fact line.ko2.ka3b -/ (3 : ℚ)) < (/- fact ko2.pull -/ (311 / 10 ^ 2 : ℚ)) := by
  norm_num

/-- G11b canonical, row 13: RGK1's KA-N (ONE1 chain) has 62 of 300 configurations outside its frozen line, so the
row's label is NO VERDICT. -/
theorem G11b_row13_KAN_canonical : (0 : ℚ) < (/- fact rgk1.kan.out -/ (62 : ℚ)) := by
  norm_num

/-- G11b word: rows 12 and 13 placed NO POWER map to NOT DECIDED, and so does the sub-row. -/
theorem G11b_word :
    agg [mapS (/- word f6.r12 -/ SWord.noPower), mapS (/- word f6.r13 -/ SWord.noPower)] = Word.notDecided := by
  decide

/-- Beside G11b (information, not the word): RGK1's early types sit 4.92 s_tot from rule 6's layout, beyond RGK1's
|d| <= 2 line (LAYOUT MISSES), on both footings. -/
theorem G11b_beside :
    (/- fact line.a4.d -/ (2 : ℚ)) < |(/- fact rgk1.c.early.d -/ (492 / 10 ^ 2 : ℚ))| ∧
    (/- fact line.a4.d -/ (2 : ℚ)) < |(/- fact rgk1.a.early.d -/ (492 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_lt, abs_le]

/-! ## G13b (X-COP amount and radial shape) -/

/-- G13b both footings (gate 1 holds no a0): RB1's ceiling line (FAILS if the lower end is above 1) and floor line
(FAILS if the upper end is below 0.85) both hold, and the interval straddles 1, so these lines cannot say whether
the cold mass is short. -/
theorem G13b_lines :
    ¬ ((/- fact line.rb1.g1 -/ (1 : ℚ)) < (/- fact rb1.xcop.lo -/ (885 / 10 ^ 3 : ℚ))) ∧
    ¬ ((/- fact rb1.xcop.hi -/ (1259 / 10 ^ 3 : ℚ)) < (/- fact line.rb1.t2 -/ (85 / 10 ^ 2 : ℚ))) ∧
    (/- fact rb1.xcop.lo -/ (885 / 10 ^ 3 : ℚ)) < (/- fact line.rb1.g1 -/ (1 : ℚ)) ∧
    (/- fact line.rb1.g1 -/ (1 : ℚ)) < (/- fact rb1.xcop.hi -/ (1259 / 10 ^ 3 : ℚ)) := by
  norm_num

/-- G13b word: rows 14 and 16 PASSES TRIVIALLY, row 15 DEPENDS ON AN UNTESTED ASSUMPTION -> NOT DECIDED. -/
theorem G13b_word :
    agg [mapS (/- word sc.r14 -/ SWord.passesTrivially), mapS (/- word sc.r15 -/ SWord.dependsUntested),
      mapS (/- word sc.r16 -/ SWord.passesTrivially)] = Word.notDecided := by
  decide

/-! ## G13c (the Bullet) -/

/-- G13c both footings (gate 4 holds no a0): under RB1's line |Z_M300| <= ZL = 2 for both clusters, S1 and S1/2 pass
and S0 fails, so the brackets disagree and the tag [STRIPPING-DEPENDENT] follows. -/
theorem G13c_brackets :
    (|(/- fact rb1.s1.main -/ (-45 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ)) ∧
      |(/- fact rb1.s1.sub -/ (37 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ))) ∧
    (|(/- fact rb1.s12.main -/ (2 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ)) ∧
      |(/- fact rb1.s12.sub -/ (-111 / 10 ^ 2 : ℚ))| ≤ (/- fact line.rb1.zl -/ (2 : ℚ))) ∧
    (/- fact line.rb1.zl -/ (2 : ℚ)) < |(/- fact rb1.s0.sub -/ (-258 / 10 ^ 2 : ℚ))| := by
  norm_num [abs_lt, abs_le, abs_of_neg]

/-- G13c word: row 19 DEPENDS ON AN UNTESTED ASSUMPTION -> NOT DECIDED. -/
theorem G13c_word : mapS (/- word sc.r19 -/ SWord.dependsUntested) = Word.notDecided := by
  decide

/-! ## G13d (groups) -/

/-- G13d both footings (f_ret holds no a0), row 18: GO2's stack does not reach turnaround (delta(16) >= 5.55), is
reached in fewer than 27 of 30 jackknife realisations, and where located has sigma(f_ret) above 0.20: NOT EVALUABLE
on each of the three frozen clauses. -/
theorem G13d_row18 :
    (/- fact line.go2.rta -/ (555 / 10 ^ 2 : ℚ)) ≤ (/- fact go2.delta16 -/ (588 / 10 ^ 2 : ℚ)) ∧
    (/- fact go2.jk -/ (12 : ℚ)) < (/- fact line.go2.jk -/ (27 : ℚ)) ∧
    (/- fact line.go2.sig -/ (20 / 10 ^ 2 : ℚ)) < (/- fact go2.sig.lo -/ (9 / 10 ^ 1 : ℚ)) := by
  norm_num

/-- G13d word: rows 17 and 18 NO POWER -> NOT DECIDED. -/
theorem G13d_word :
    agg [mapS (/- word sc.r17 -/ SWord.noPower), mapS (/- word sc.r18 -/ SWord.noPower)] = Word.notDecided := by
  decide

/-! ## R25 (weak-lensing amplitude), outside the gate list -/

/-- R25 canonical: KL1's DES g is above 2 (GAP STAYS) at all five graded radii, so each case fails by WLJ1's rule
(any failing gate fails the row) and the common word of the five is FAILS. -/
theorem R25_canonical_KL1 :
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.Ec3.g -/ (2203 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.Ec2.g -/ (2193 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.E05.g -/ (2200 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.E075.g -/ (2182 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.c.E1.g -/ (2224 / 10 ^ 3 : ℚ)) := by
  norm_num

/-- R25 alt: the same five cases on alt. -/
theorem R25_alt_KL1 :
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.Ec3.g -/ (2210 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.Ec2.g -/ (2202 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.E05.g -/ (2195 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.E075.g -/ (2178 / 10 ^ 3 : ℚ)) ∧
    (/- fact line.wlj1.kl1 -/ (2 : ℚ)) < (/- fact r25.a.E1.g -/ (2197 / 10 ^ 3 : ℚ)) := by
  norm_num

/-- R25 canonical, the second failing gate: P4 is EXCLUDED AT 3 SIGMA (p < 0.0027) at Ec3, Ec2, E0.5 and E0.75, and
not at E1 (0.00304), where KL1 alone fails the row. -/
theorem R25_canonical_P4 :
    (/- fact r25.c.Ec3.p -/ (215 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.c.Ec2.p -/ (243 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.c.E05.p -/ (242 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.c.E075.p -/ (267 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    ¬ ((/- fact r25.c.E1.p -/ (304 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ))) := by
  norm_num

/-- R25 alt, P4: EXCLUDED at Ec3, Ec2, E0.5, E0.75; not at E1 (0.00289). -/
theorem R25_alt_P4 :
    (/- fact r25.a.Ec3.p -/ (129 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.a.Ec2.p -/ (190 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.a.E05.p -/ (167 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    (/- fact r25.a.E075.p -/ (228 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ)) ∧
    ¬ ((/- fact r25.a.E1.p -/ (289 / 10 ^ 5 : ℚ)) < (/- fact line.wlj1.p4 -/ (27 / 10 ^ 4 : ℚ))) := by
  norm_num

/-! ## R21 on alt (the forest at matter level, the older gate) -/

/-- R21 alt: XJ1's third-caustic matter-level number 6.37 is above FRZ1's line Delta chi^2 <= 4 (FOREST ROW FAILS). -/
theorem R21_alt : (/- fact line.frz1 -/ (4 : ℚ)) < (/- fact xj1.ec3.a -/ (637 / 10 ^ 2 : ℚ)) := by
  norm_num

/-! ## R36 (DF2, DF4), outside the gate list -/

/-- R36 canonical: DF2 and DF4 are LOW (E_iso + 2 e < 0) and, at the strong edge (the smallest distance the record
allows, d_proj), B's residual + 2 e < 0: TIDES CANNOT REACH. -/
theorem R36_canonical :
    (/- fact rb2.c.df2.E -/ (-743 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df4.E -/ (-943 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df2.EB -/ (-743 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df4.EB -/ (-943 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 := by
  norm_num

/-- R36 alt: the same on alt. -/
theorem R36_alt :
    (/- fact rb2.a.df2.E -/ (-781 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df4.E -/ (-981 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df2.EB -/ (-781 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df4.EB -/ (-981 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 := by
  norm_num

/-! ## RKZ (Milky Way disc K_z), outside the gate list -/

/-- RKZ canonical: P4's chi^2 over the 43 MAPs, 178.4, is above the frozen line chi^2_0.99(43) = 67.5. -/
theorem RKZ_canonical : (/- fact line.p4.q -/ (675 / 10 ^ 1 : ℚ)) < (/- fact p4.c.chi2 -/ (1784 / 10 ^ 1 : ℚ)) := by
  norm_num

/-- RKZ alt: 250.7 against 67.5. -/
theorem RKZ_alt : (/- fact line.p4.q -/ (675 / 10 ^ 1 : ℚ)) < (/- fact p4.a.chi2 -/ (2507 / 10 ^ 1 : ℚ)) := by
  norm_num

end GTL4

#print axioms GTL4.G0b_glue
#print axioms GTL4.G0b_delivery
#print axioms GTL4.G0b_A3_literal_neither
#print axioms GTL4.G0b_A3_no_sole_NR
#print axioms GTL4.G8cA_canonical
#print axioms GTL4.G8cA_alt
#print axioms GTL4.G8cA_label
#print axioms GTL4.G8c_aniso_canonical
#print axioms GTL4.G8c_aniso_alt
#print axioms GTL4.G10c_AGC_canonical
#print axioms GTL4.G10c_AGC_alt
#print axioms GTL4.G10c_Malin_canonical
#print axioms GTL4.G10c_Malin_alt
#print axioms GTL4.G10c_Malin_SV4_canonical
#print axioms GTL4.G10c_Malin_SV4_alt
#print axioms GTL4.G10c_HUD_canonical
#print axioms GTL4.G10c_HUD_alt
#print axioms GTL4.G11b_row12_KA3b
#print axioms GTL4.G11b_row13_KAN_canonical
#print axioms GTL4.G11b_word
#print axioms GTL4.G11b_beside
#print axioms GTL4.G13b_lines
#print axioms GTL4.G13b_word
#print axioms GTL4.G13c_brackets
#print axioms GTL4.G13c_word
#print axioms GTL4.G13d_row18
#print axioms GTL4.G13d_word
#print axioms GTL4.R25_canonical_KL1
#print axioms GTL4.R25_alt_KL1
#print axioms GTL4.R25_canonical_P4
#print axioms GTL4.R25_alt_P4
#print axioms GTL4.R21_alt
#print axioms GTL4.R36_canonical
#print axioms GTL4.R36_alt
#print axioms GTL4.RKZ_canonical
#print axioms GTL4.RKZ_alt
