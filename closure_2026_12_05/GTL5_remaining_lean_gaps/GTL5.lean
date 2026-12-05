/-
GTL5 (closure_2026_12_05/GTL5_remaining_lean_gaps): GTL4's leftovers.
  Row 36 (NGC 147 and IC 1613, with DF2 and DF4 restated): RB2's LOW and reach lines on rb2.json's printed numbers.
  G10c, the HUD sub-claim: HIW1's frozen three-way word on hiw1.out's printed upper ends, both footings.
  G11b, scorecard row 13: RGK1's frozen run completed on alt by this lane (rgk1_one1.py resumed unchanged).
Every literal from a source is an exact rational tagged /- fact <id> -/ and taken from gtl5_facts.json (record files
at commit 16c4c51361 by `git show`; this lane's run outputs by sha256). gtl5_audit.py checks every tag.
A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.
Untagged literals are structural: 0 and 2 as written in a quoted line, 1 (r_J / r_1/2 = 1), 1 / 10 ^ 12 (the float
tolerance of the s_i identity, a lane tolerance, not a frozen line), the counts 0 in a label rule.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL5

/-! ## R36 (row 36), NGC 147 and IC 1613: RB2 FROZEN_CRITERIA.md:83-84 (LOW), :89-90 (reach) -/

/-- NGC 147 canonical: LOW (Delta_iso + 2 s_i < 0) and, at the strong edge, B's residual + 2 (its uncertainty) < 0: TIDES CANNOT REACH. At the strong edge r_J / r_1/2 > 1 (printed), so tides do not act inside r_1/2 and the strong-edge residual equals the isolated one. -/
theorem R36_NGC147_canonical :
    (/- fact rb2j.c.n147.D.iso -/ (-5595745921781189 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.n147.s -/ (11014747819640985 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.c.n147.D.strong -/ (-5595745921781189 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.n147.s.strong -/ (11014747819640985 / 10 ^ 17 : ℚ)) < 0 ∧
    1 < (/- fact rb2j.c.n147.rJs -/ (5098400495829295 / 10 ^ 15 : ℚ)) := by
  norm_num

/-- NGC 147 canonical: the printed s_i is RB2's frozen formula sqrt(sd^2 + (0.15 k_i)^2) to the float tolerance 1e-12 (on s_i^2). -/
theorem R36_NGC147_canonical_s_formula :
    |(/- fact rb2j.c.n147.s -/ (11014747819640985 / 10 ^ 17 : ℚ)) ^ 2 - ((/- fact rb2j.c.n147.sd.iso -/ (5705191180304361 / 10 ^ 17 : ℚ)) ^ 2 + ((/- fact line.rb2.ups.code -/ (15 / 10 ^ 2 : ℚ)) * (/- fact rb2j.c.n147.k -/ (6281382124145862 / 10 ^ 16 : ℚ))) ^ 2)| ≤ 1 / 10 ^ 12 := by
  rw [abs_le]; constructor <;> norm_num

/-- IC 1613 canonical: LOW (Delta_iso + 2 s_i < 0) and, at the strong edge, B's residual + 2 (its uncertainty) < 0: TIDES CANNOT REACH. No host (r_J null in rb2.json): the strong-edge residual is the isolated one. -/
theorem R36_IC1613_canonical :
    (/- fact rb2j.c.ic1613.D.iso -/ (-5367057646834152 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.ic1613.s -/ (11312808604698073 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.c.ic1613.D.strong -/ (-5367057646834152 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.ic1613.s.strong -/ (11312808604698073 / 10 ^ 17 : ℚ)) < 0 := by
  norm_num

/-- IC 1613 canonical: the printed s_i is RB2's frozen formula sqrt(sd^2 + (0.15 k_i)^2) to the float tolerance 1e-12 (on s_i^2). -/
theorem R36_IC1613_canonical_s_formula :
    |(/- fact rb2j.c.ic1613.s -/ (11312808604698073 / 10 ^ 17 : ℚ)) ^ 2 - ((/- fact rb2j.c.ic1613.sd.iso -/ (7750183048068869 / 10 ^ 17 : ℚ)) ^ 2 + ((/- fact line.rb2.ups.code -/ (15 / 10 ^ 2 : ℚ)) * (/- fact rb2j.c.ic1613.k -/ (549400890861862 / 10 ^ 15 : ℚ))) ^ 2)| ≤ 1 / 10 ^ 12 := by
  rw [abs_le]; constructor <;> norm_num

/-- NGC 147 alt: LOW (Delta_iso + 2 s_i < 0) and, at the strong edge, B's residual + 2 (its uncertainty) < 0: TIDES CANNOT REACH. At the strong edge r_J / r_1/2 > 1 (printed), so tides do not act inside r_1/2 and the strong-edge residual equals the isolated one. -/
theorem R36_NGC147_alt :
    (/- fact rb2j.a.n147.D.iso -/ (-5903887327329866 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.n147.s -/ (10861145815498673 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.a.n147.D.strong -/ (-5903887327329866 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.n147.s.strong -/ (10861145815498673 / 10 ^ 17 : ℚ)) < 0 ∧
    1 < (/- fact rb2j.a.n147.rJs -/ (5334357174519344 / 10 ^ 15 : ℚ)) := by
  norm_num

/-- NGC 147 alt: the printed s_i is RB2's frozen formula sqrt(sd^2 + (0.15 k_i)^2) to the float tolerance 1e-12 (on s_i^2). -/
theorem R36_NGC147_alt_s_formula :
    |(/- fact rb2j.a.n147.s -/ (10861145815498673 / 10 ^ 17 : ℚ)) ^ 2 - ((/- fact rb2j.a.n147.sd.iso -/ (5678587871326627 / 10 ^ 17 : ℚ)) ^ 2 + ((/- fact line.rb2.ups.code -/ (15 / 10 ^ 2 : ℚ)) * (/- fact rb2j.a.n147.k -/ (6172272342704066 / 10 ^ 16 : ℚ))) ^ 2)| ≤ 1 / 10 ^ 12 := by
  rw [abs_le]; constructor <;> norm_num

/-- IC 1613 alt: LOW (Delta_iso + 2 s_i < 0) and, at the strong edge, B's residual + 2 (its uncertainty) < 0: TIDES CANNOT REACH. No host (r_J null in rb2.json): the strong-edge residual is the isolated one. -/
theorem R36_IC1613_alt :
    (/- fact rb2j.a.ic1613.D.iso -/ (-5772944376938572 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.ic1613.s -/ (111297502134766 / 10 ^ 15 : ℚ)) < 0 ∧
    (/- fact rb2j.a.ic1613.D.strong -/ (-5772944376938572 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.ic1613.s.strong -/ (111297502134766 / 10 ^ 15 : ℚ)) < 0 := by
  norm_num

/-- IC 1613 alt: the printed s_i is RB2's frozen formula sqrt(sd^2 + (0.15 k_i)^2) to the float tolerance 1e-12 (on s_i^2). -/
theorem R36_IC1613_alt_s_formula :
    |(/- fact rb2j.a.ic1613.s -/ (111297502134766 / 10 ^ 15 : ℚ)) ^ 2 - ((/- fact rb2j.a.ic1613.sd.iso -/ (755292812407737 / 10 ^ 16 : ℚ)) ^ 2 + ((/- fact line.rb2.ups.code -/ (15 / 10 ^ 2 : ℚ)) * (/- fact rb2j.a.ic1613.k -/ (5449755002318035 / 10 ^ 16 : ℚ))) ^ 2)| ≤ 1 / 10 ^ 12 := by
  rw [abs_le]; constructor <;> norm_num

/-- Row 36 canonical: all four objects (DF2, DF4 by RB2's U1 rule; NGC 147, IC 1613 by the dSph rule) are LOW and TIDES CANNOT REACH. -/
theorem R36_row_canonical :
    (/- fact rb2.c.df2.E -/ (-743 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df2.EB -/ (-743 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df4.E -/ (-943 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.c.df4.EB -/ (-943 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.c.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2j.c.n147.D.iso -/ (-5595745921781189 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.n147.s -/ (11014747819640985 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.c.n147.D.strong -/ (-5595745921781189 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.n147.s.strong -/ (11014747819640985 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.c.ic1613.D.iso -/ (-5367057646834152 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.ic1613.s -/ (11312808604698073 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.c.ic1613.D.strong -/ (-5367057646834152 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.c.ic1613.s.strong -/ (11312808604698073 / 10 ^ 17 : ℚ)) < 0 := by
  norm_num

/-- Row 36 alt: all four objects (DF2, DF4 by RB2's U1 rule; NGC 147, IC 1613 by the dSph rule) are LOW and TIDES CANNOT REACH. -/
theorem R36_row_alt :
    (/- fact rb2.a.df2.E -/ (-781 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df2.EB -/ (-781 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df2.e -/ (235 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df4.E -/ (-981 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2.a.df4.EB -/ (-981 / 10 ^ 3 : ℚ)) + 2 * (/- fact rb2.a.df4.e -/ (345 / 10 ^ 3 : ℚ)) < 0 ∧
    (/- fact rb2j.a.n147.D.iso -/ (-5903887327329866 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.n147.s -/ (10861145815498673 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.a.n147.D.strong -/ (-5903887327329866 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.n147.s.strong -/ (10861145815498673 / 10 ^ 17 : ℚ)) < 0 ∧
    (/- fact rb2j.a.ic1613.D.iso -/ (-5772944376938572 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.ic1613.s -/ (111297502134766 / 10 ^ 15 : ℚ)) < 0 ∧
    (/- fact rb2j.a.ic1613.D.strong -/ (-5772944376938572 / 10 ^ 16 : ℚ)) + 2 * (/- fact rb2j.a.ic1613.s.strong -/ (111297502134766 / 10 ^ 15 : ℚ)) < 0 := by
  norm_num

/-! ## G10c, the HUD sub-claim: HIW1 FROZEN_CRITERIA.md:56-59 -/

/-- HIW1's three words. -/
inductive HW | explained | stands | noVerdict
  deriving DecidableEq, Repr

/-- HIW1 FROZEN_CRITERIA.md:56-59. LOW EXPLAINED BY CONVERSION iff on the central chain the 95 % upper end is
>= line for H AND for F; LOW STANDS iff at the most favourable corner the upper end is < line for H AND for F;
NO VERDICT otherwise. -/
def hiwWord (line hc fc hk fk : ℚ) : HW :=
  if line ≤ hc ∧ line ≤ fc then HW.explained
  else if hk < line ∧ fk < line then HW.stands else HW.noVerdict

/-- G10c canonical, the HUDs: on hiw1.out's printed upper ends HIW1's frozen word is NO VERDICT (the central HUD end is below -0.10, so not EXPLAINED; FRIDA's corner end is at or above -0.10, so not STANDS). -/
theorem G10c_HUD_word_canonical :
    hiwWord (/- fact line.hiw1.explained -/ (-10 / 10 ^ 2 : ℚ)) (/- fact hiw1.c.central.h.hi -/ (-517 / 10 ^ 3 : ℚ)) (/- fact hiw1.c.central.f.hi -/ (-216 / 10 ^ 3 : ℚ))
      (/- fact hiw1.c.corner.h.hi -/ (-303 / 10 ^ 3 : ℚ)) (/- fact hiw1.c.corner.f.hi -/ (-38 / 10 ^ 3 : ℚ)) = HW.noVerdict := by
  unfold hiwWord; norm_num

/-- G10c alt, the HUDs: on hiw1.out's printed upper ends HIW1's frozen word is NO VERDICT (the central HUD end is below -0.10, so not EXPLAINED; FRIDA's corner end is at or above -0.10, so not STANDS). HIW1's criteria make alt reported (FROZEN_CRITERIA.md:13). -/
theorem G10c_HUD_word_alt :
    hiwWord (/- fact line.hiw1.explained -/ (-10 / 10 ^ 2 : ℚ)) (/- fact hiw1.a.central.h.hi -/ (-556 / 10 ^ 3 : ℚ)) (/- fact hiw1.a.central.f.hi -/ (-254 / 10 ^ 3 : ℚ))
      (/- fact hiw1.a.corner.h.hi -/ (-341 / 10 ^ 3 : ℚ)) (/- fact hiw1.a.corner.f.hi -/ (-76 / 10 ^ 3 : ℚ)) = HW.noVerdict := by
  unfold hiwWord; norm_num

/-- TABLE.md's HUD number -0.65 (canonical) is HIW1's central HUD median -0.647 to two decimals (the same number CDT1 prints); the alt counterpart in the record is -0.686 (hiw1.out and cdt1.out agree). No frozen line maps these medians to FAIL. -/
theorem G10c_HUD_table_number :
    |(/- fact hiw1.c.central.h.med -/ (-647 / 10 ^ 3 : ℚ)) - (/- fact tab.hud -/ (-65 / 10 ^ 2 : ℚ))| ≤ 5 / 10 ^ 3 ∧
    (/- fact cdt1.c.hud105 -/ (-647 / 10 ^ 3 : ℚ)) = (/- fact hiw1.c.central.h.med -/ (-647 / 10 ^ 3 : ℚ)) ∧
    (/- fact cdt1.a.hud105 -/ (-686 / 10 ^ 3 : ℚ)) = (/- fact hiw1.a.central.h.med -/ (-686 / 10 ^ 3 : ℚ)) := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [abs_le]

/-! ## G11b, scorecard row 13 (RGK1, ONE1 chain): RGK1 FROZEN_CRITERIA.md section 6 -/

/-- RGK1's row-13 label: every known answer must pass (KA-N among them), else NO VERDICT; then the gate
status. -/
inductive L13 | passes | fails | noVerdict
  deriving DecidableEq, Repr

def row13Label (nOutside : ℚ) (otherKA gatePass : Bool) : L13 :=
  if nOutside = 0 ∧ otherKA = true then (if gatePass then L13.passes else L13.fails) else L13.noVerdict

/-- G11b canonical, row 13 (frozen run): KA-N has the printed number of configurations outside its frozen line, so the frozen label is NO VERDICT, whatever the other known answers and the gate status. -/
theorem G11b_row13_label_canonical (otherKA gatePass : Bool) :
    row13Label (/- fact run.c.kan.out -/ (62 : ℚ)) otherKA gatePass = L13.noVerdict := by
  unfold row13Label; norm_num

/-- G11b alt, row 13 (frozen run, completed on alt by this lane): KA-N has the printed number of configurations outside its frozen line, so the frozen label is NO VERDICT, whatever the other known answers and the gate status. -/
theorem G11b_row13_label_alt (otherKA gatePass : Bool) :
    row13Label (/- fact run.a.kan.out -/ (54 : ℚ)) otherKA gatePass = L13.noVerdict := by
  unfold row13Label; norm_num

#print axioms GTL5.R36_NGC147_canonical
#print axioms GTL5.R36_NGC147_canonical_s_formula
#print axioms GTL5.R36_IC1613_canonical
#print axioms GTL5.R36_IC1613_canonical_s_formula
#print axioms GTL5.R36_NGC147_alt
#print axioms GTL5.R36_NGC147_alt_s_formula
#print axioms GTL5.R36_IC1613_alt
#print axioms GTL5.R36_IC1613_alt_s_formula
#print axioms GTL5.R36_row_canonical
#print axioms GTL5.R36_row_alt
#print axioms GTL5.G10c_HUD_word_canonical
#print axioms GTL5.G10c_HUD_word_alt
#print axioms GTL5.G10c_HUD_table_number
#print axioms GTL5.G11b_row13_label_canonical
#print axioms GTL5.G11b_row13_label_alt

end GTL5
