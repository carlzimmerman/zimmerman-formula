import LCC13_Once
import LCC13_Calm
import LCC13_Four
import LCC13_False
import LCC13_Seen
import LCC13_False2
/-! WHAT IS PROVED, against the frozen statements: the first set (G1 to G4, F1 to F3), and the second (G5 to G7, F4 to F6). -/
namespace LCC13
theorem g4 : G4 := g4_of g2 g3
end LCC13
example : LCC13.G1 := LCC13.g1
example : LCC13.G2 := LCC13.g2
example : LCC13.G3 := LCC13.g3
example : LCC13.G4 := LCC13.g4
example : LCC13.G5 := LCC13.g5
example : LCC13.G6 := LCC13.g6
example : LCC13.G7 := LCC13.g7
example : ¬ LCC13.F1 := LCC13.f1_false
example : ¬ LCC13.F2 := LCC13.f2_false
example : ¬ LCC13.F3 := LCC13.f3_false
example : ¬ LCC13.F4 := LCC13.f4_false
example : ¬ LCC13.F5 := LCC13.f5_false
example : ¬ LCC13.F6 := LCC13.f6_false
#print axioms LCC13.g1
#print axioms LCC13.g2
#print axioms LCC13.g3
#print axioms LCC13.g4
#print axioms LCC13.g5
#print axioms LCC13.g6
#print axioms LCC13.g7
#print axioms LCC13.f1_false
#print axioms LCC13.f2_false
#print axioms LCC13.f3_false
#print axioms LCC13.f4_false
#print axioms LCC13.f5_false
#print axioms LCC13.f6_false
