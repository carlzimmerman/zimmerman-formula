import LCC15_Course
import LCC15_World1
import LCC15_World2
import LCC15_World3
/-! WHAT IS PROVED, against the frozen statements: H1, H2 and H3; and F1 to F5, the altered ones, are false. -/
namespace LCC15
theorem h3 : H3 := h3_of h1 h2
end LCC15
example : LCC15.H1 := LCC15.h1
example : LCC15.H2 := LCC15.h2
example : LCC15.H3 := LCC15.h3
example : ¬ LCC15.F1 := LCC15.f1_false
example : ¬ LCC15.F2 := LCC15.f2_false
example : ¬ LCC15.F3 := LCC15.f3_false
example : ¬ LCC15.F4 := LCC15.f4_false
example : ¬ LCC15.F5 := LCC15.f5_false
#print axioms LCC15.h1
#print axioms LCC15.h2
#print axioms LCC15.h3
#print axioms LCC15.f1_false
#print axioms LCC15.f2_false
#print axioms LCC15.f3_false
#print axioms LCC15.f4_false
#print axioms LCC15.f5_false
