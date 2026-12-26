import OWH15_Deep
import OWH15_Kinds
import OWH15_Push
/-! Everything in one place, against the two frozen sets of statements, with the axioms each proof rests on. -/
namespace OWH15

/-- the first set, as frozen in OWH15_Statement.lean -/
theorem first_set : U0 ∧ U1 ∧ U2 ∧ U3 ∧ U4 ∧ U5 ∧ U6 ∧ U7 := ⟨u0, u1, u2, u3, u4, u5, u6, u7⟩

/-- the second set, as frozen in OWH15_Statement_2.lean -/
theorem second_set : V1 ∧ V2 ∧ V3 ∧ V4 ∧ V5 ∧ V6 := ⟨v1, v2, v3, v4, v5, v6⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ H1 ∧ ¬ H2 := ⟨f1, f2, f3, h1, h2⟩
end OWH15

#print axioms OWH15.u0
#print axioms OWH15.u1
#print axioms OWH15.u2
#print axioms OWH15.u3
#print axioms OWH15.u4
#print axioms OWH15.u5
#print axioms OWH15.u6
#print axioms OWH15.u7
#print axioms OWH15.v1
#print axioms OWH15.v2
#print axioms OWH15.v3
#print axioms OWH15.v4
#print axioms OWH15.v5
#print axioms OWH15.v6
#print axioms OWH15.first_set
#print axioms OWH15.second_set
#print axioms OWH15.altered_false
