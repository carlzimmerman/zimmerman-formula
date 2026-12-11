import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem formB_lieberman_structure_twin {a0 : ℝ} (ha : 0 < a0) :
    gL a0 0 = 0 ∧ ∀ t, 0 < t → 0 < gL a0 t ∧ HasDerivAt (gL a0) (gL' a0 t) t ∧
      1 ≤ t * gL' a0 t / gL a0 t ∧ t * gL' a0 t / gL a0 t ≤ 3 / 2 := by
  refine ⟨by simp [gL], fun t ht => ?_⟩
  have h1 : 0 < a0 + t := by linarith
  have hg : 0 < gL a0 t := by unfold gL; positivity
  have hr : t * gL' a0 t / gL a0 t = (t + 2 * a0) / (a0 + t) := by
    unfold gL gL'; field_simp
  refine ⟨hg, gL_hasDeriv ha ht.le, ?_, ?_⟩
  · rw [hr, le_div_iff₀ h1]; linarith
  · rw [hr, div_le_iff₀ h1]
    linarith

end SOB1
