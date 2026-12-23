import HEQ3
/-! Two of the altered statements are false. -/
namespace HEQ3
open Real Set
theorem end_falls_false : ¬ StrictAntiOn p (Ici 0) := fun h =>
  absurd (h (mem_Ici.2 le_rfl) (mem_Ici.2 zero_le_one) one_pos) (not_lt.2 (p_strict (mem_Ici.2 le_rfl) (mem_Ici.2 zero_le_one) one_pos).le)
theorem bent_waves_swing_false : ¬ ∀ K2 A c k w2 : ℝ, 0 < c → 0 < k → K2 + A * k ^ 2 < 0 → w2 * (K2 + A * k ^ 2) = c * k ^ 2 → 0 < w2 := by
  intro H
  have h := H (-2) 1 1 1 (-1) one_pos one_pos (by norm_num) (by norm_num)
  norm_num at h
end HEQ3
#print axioms HEQ3.end_falls_false
#print axioms HEQ3.bent_waves_swing_false
