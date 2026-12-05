/-
GTL3_PROPOSED (closure_2026_12_04/GTL3_every_passing_row_in_lean): PROPOSED definitions for rows whose word the record
graded against no frozen line. NOTHING IN THIS FILE IS A CERTIFICATE, AND NOTHING HERE IS ADOPTED. Each theorem states
what would certify the row IF the owner adopted the proposed definition by his own dated decision. Where two smallest
definitions are natural and give different words, both are written with their outcomes.
Sources at origin/main 21f11e37cc; tagged literals equal their facts in gtl3_facts.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL3P

/-! ## G7, PROPOSED definition P7: a field list read from the action as written

FINAL_THEORY_2026_11_07.md lines 17-25 /- src G7_action -/ /- src G7_actionP -/ /- src G7_tau -/ /- src G7_P -/ write the
fields g (metric), tau (khronon), P (spatial covector) and S_matter[g, matter] /- src G7_matter -/; the record does not
list S_matter's content. P7 PROPOSES: S_matter holds Standard-Model matter only, and G7 PASSES iff no field of the
list is a particle species beyond the Standard Model. (Cold dark energy is a state of the clock field, not a field of
its own /- src G7_falling -/.) -/

inductive Field | metric | khronon | covectorP | standardModelMatter | newParticleSpecies
  deriving DecidableEq, Repr

/-- P7's list (PROPOSED). -/
def formBFields : List Field := [.metric, .khronon, .covectorP, .standardModelMatter]

def isSpeciesBeyondSM : Field → Bool
  | .newParticleSpecies => true
  | _ => false

/-- Under P7, G7's line "no particle species" /- src G7_def -/ holds for every field of the list. -/
theorem G7_under_P7 : ∀ f ∈ formBFields, isSpeciesBeyondSM f = false := by decide

/-! ## G14, PROPOSED definitions P14a and P14b, built from CSA1's frozen comparison rules

ARA3's G14 line names no number /- src G14_def -/; the scorecard's word is PASSES TRIVIALLY /- src G14_sc -/.
CSA1 froze comparison words /- src G14_shared -/ /- src G14_aic -/, not a pass line. Two smallest pass lines:
- P14a: G14 PASSES iff form B's H0-free fit and LCDM read SHARED (same free numbers, |Delta chi2| <= 0.5). Reads PASSES.
- P14b: G14 PASSES on a footing iff form B's footing-tied fit (h tied to a0 by kappa = 1/2) is not LCDM STRONGER
  (Delta AIC <= 4). Reads NOT PASSES on both footings (Delta AIC 5.40 / 5.47). -/

/-- P14a (PROPOSED), no footing enters: SHARED holds, so G14 would read PASSES. -/
theorem G14_under_P14a :
    (/- fact G14_L6P_k -/ (6 : ℚ)) = (/- fact G14_B6P_k -/ (6 : ℚ)) ∧
    |(/- fact G14_B6P_chi2 -/ (37327558 / 10 ^ 4 : ℚ)) - (/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ))|
      ≤ (/- fact G14_shared -/ (5 / 10 : ℚ)) := by
  norm_num [abs_le]

/-- P14b (PROPOSED), canonical: Delta AIC > 4, so G14 would NOT read PASSES on canonical. -/
theorem G14_under_P14b_canonical :
    ¬ (((/- fact G14_B5c_chi2 -/ (37401571 / 10 ^ 4 : ℚ)) + 2 * (/- fact G14_B5c_k -/ (5 : ℚ))) -
        ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ)))
        ≤ (/- fact G14_aic -/ (4 : ℚ))) := by
  norm_num

/-- P14b (PROPOSED), alt: Delta AIC > 4, so G14 would NOT read PASSES on alt. -/
theorem G14_under_P14b_alt :
    ¬ (((/- fact G14_B5a_chi2 -/ (37402221 / 10 ^ 4 : ℚ)) + 2 * (/- fact G14_B5a_k -/ (5 : ℚ))) -
        ((/- fact G14_L6P_chi2 -/ (3732755 / 10 ^ 3 : ℚ)) + 2 * (/- fact G14_L6P_k -/ (6 : ℚ)))
        ≤ (/- fact G14_aic -/ (4 : ℚ))) := by
  norm_num

/-! ## G5's mass ratio, PROPOSED definition P5r

V3W froze no line for the predicted ratio /- src G5r_noline -/. P5r PROPOSES: the predicted |M_lens/M_dyn - 1|
/- src G5r_ratio -/ must lie below one sigma of the record's own lensing-dynamics amplitude A for isolated KiDS lenses
(per footing /- src G5r_A_can -/ /- src G5r_A_alt -/). -/

theorem G5r_under_P5r_canonical :
    (/- fact G5r_ratio -/ (65 / 10 ^ 6 : ℚ)) < (/- fact G5r_A_can -/ (206 / 1000 : ℚ)) := by norm_num

theorem G5r_under_P5r_alt :
    (/- fact G5r_ratio -/ (65 / 10 ^ 6 : ℚ)) < (/- fact G5r_A_alt -/ (187 / 1000 : ℚ)) := by norm_num

end GTL3P

#print axioms GTL3P.G7_under_P7
#print axioms GTL3P.G14_under_P14a
#print axioms GTL3P.G14_under_P14b_canonical
#print axioms GTL3P.G14_under_P14b_alt
#print axioms GTL3P.G5r_under_P5r_canonical
#print axioms GTL3P.G5r_under_P5r_alt
