import LCC20_Course
import LCC20_Both
import LCC20_ShutB
import LCC20_ShutC
import LCC20_ShutD
/-! LCC20, all in one place: every target of LCC20_Statement by name, every altered statement false, and what each proof rests on (Lean's own three axioms: propext, Classical.choice, Quot.sound; nothing left open).
R0: LCC20_Zero. R1: LCC20_Accept and LCC20_Pairs. R2: (a) LCC20_R2a, (b) LCC20_Pass and LCC20_Pass2. R3, R4: LCC20_Course. R5: LCC20_Both. F1, F5: LCC20_ShutA. F2: LCC20_ShutD. F3: LCC20_ShutC. F4: LCC20_ShutB. -/
namespace LCC20
theorem all : R0 ∧ R1 ∧ R2 ∧ R3 ∧ R4 ∧ R5 := ⟨r0, r1, r2, r3, r4, r5⟩
theorem none : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨f1_false, f2_false, f3_false, f4_false, f5_false⟩
end LCC20
#print axioms LCC20.r0
#print axioms LCC20.r1
#print axioms LCC20.r2
#print axioms LCC20.r3
#print axioms LCC20.r4
#print axioms LCC20.r5
#print axioms LCC20.f1_false
#print axioms LCC20.f2_false
#print axioms LCC20.f3_false
#print axioms LCC20.f4_false
#print axioms LCC20.f5_false
#print axioms LCC20.all
#print axioms LCC20.none
