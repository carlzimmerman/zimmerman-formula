import LCC7_First
import LCC7_Equations
import LCC7_Last
import LCC7_Cells
import LCC7_False
import LCC7_More
namespace LCC7

/-- the seven targets as frozen in LCC7_Statement.lean -/
theorem all_targets : S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6 ∧ S7 := ⟨s1, s2, s3, s4, s5, s6, s7⟩

/-- the true statement from which the altered F1 and F2 differ by one thing each -/
theorem f0 : F0 := fun _ _ _ _ _ _ _ _ _ hl h up => absurd up (not_lt.2 (never_up h.opened hl h.ripple h.obeys h.ring h.after h.within))

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC7

#print axioms LCC7.s1
#print axioms LCC7.s2
#print axioms LCC7.s3
#print axioms LCC7.s4
#print axioms LCC7.s5
#print axioms LCC7.s6
#print axioms LCC7.s7
#print axioms LCC7.f0
#print axioms LCC7.rises
#print axioms LCC7.cells_moved
#print axioms LCC7.straight_across
#print axioms LCC7.not_f1
#print axioms LCC7.not_f2
#print axioms LCC7.not_f3
#print axioms LCC7.not_f4
#print axioms LCC7.not_f5
#print axioms LCC7.all_targets
#print axioms LCC7.altered_false
