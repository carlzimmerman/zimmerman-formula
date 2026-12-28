import LCC21_World11
/-! The altered statement F1 is false: here is a world at rest in which the push acts. -/
open MeasureTheory Set
namespace LCC21
open LCC1 LCC2 LCC3 LCC13 LCC19
/-- F1 IS FALSE -/
theorem not_f1 : ¬F1 := fun h => by
  obtain ⟨w, K, S, u, H⟩ := w1 ⟨1, 1, 1, 1, one_pos, one_pos, one_pos, one_pos⟩ (1 / 1000) (by norm_num) le_rfl
  refine h 5 w K (2 * Real.pi) S u (by have := Real.pi_pos; linarith) H.stuff H.motion H.rests ((Real.pi / 2) • (Pi.single 1 1 : Event)) ((H.acts _).2 ?_)
  rw [show ((Real.pi / 2) • (Pi.single 1 1 : Event)) 1 = Real.pi / 2 by simp, Real.cos_pi_div_two]; norm_num
end LCC21
#print axioms LCC21.not_f1
