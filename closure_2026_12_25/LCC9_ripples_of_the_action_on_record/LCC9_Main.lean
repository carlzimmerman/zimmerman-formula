import LCC9_Flat
import LCC9_Big
import LCC9_Galaxy
import LCC9_Keep
import LCC9_Ring
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC9

/-- seven of the eight targets as frozen in LCC9_Statement.lean -/
theorem targets : Q1 ∧ Q2 ∧ Q3 ∧ Q4 ∧ Q5 ∧ Q6 ∧ Q8 := ⟨q1, q2, q3, q4, q5, q6, q8⟩

/-- Q7 as frozen is false in a corner: it does not ask the potential's height to be smooth in time. With that word it holds, Q7s -/
theorem seventh : ¬ Q7 ∧ Q7s := ⟨not_q7, q7s⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨f1, f2, f3, f4, f5⟩
end LCC9

#print axioms LCC9.q1
#print axioms LCC9.q2
#print axioms LCC9.q3
#print axioms LCC9.q4
#print axioms LCC9.q5
#print axioms LCC9.q6
#print axioms LCC9.q7s
#print axioms LCC9.not_q7
#print axioms LCC9.q8
#print axioms LCC9.f1
#print axioms LCC9.f2
#print axioms LCC9.f3
#print axioms LCC9.f4
#print axioms LCC9.f5
#print axioms LCC9.targets
#print axioms LCC9.seventh
#print axioms LCC9.altered_false
