import LCC19_All
import LCC19_ShutY0
import LCC19_ShutG1
import LCC19_ShutG2
/-! LCC19, second set, all in one place: every target of LCC19_Statement_2 by name, both altered statements false, and what each proof rests on (Lean's own three axioms: propext, Classical.choice, Quot.sound; nothing left open). -/
namespace LCC19
theorem all2 : Y0 ∧ Y1 ∧ Y2 ∧ Y3 := ⟨y0, y1, y2, y3⟩
theorem none2 : ¬ G1 ∧ ¬ G2 := ⟨g1_false, g2_false⟩
end LCC19
#print axioms LCC19.y0
#print axioms LCC19.y1
#print axioms LCC19.y2
#print axioms LCC19.y3
#print axioms LCC19.g1_false
#print axioms LCC19.g2_false
#print axioms LCC19.all2
#print axioms LCC19.none2
