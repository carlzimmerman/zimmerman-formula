import HEQ4
/-! Two of the altered statements are false. -/
namespace HEQ4
theorem limit_is_not_law : ¬ ∀ D0 x D : ℝ, 0 ≤ x → Rest D0 x D → D0 ≤ D → 0 ≤ D → (x + D) ^ 2 = x * (1 + (x + D)) := by
  intro H
  have h := H (1 / 2) 0 (1 / 2) le_rfl (by norm_num [Rest]) le_rfl (by norm_num)
  norm_num at h
theorem sticking_keeps_false : ¬ ∀ m1 m2 v1 v2 V : ℝ, 0 < m1 → 0 < m2 → (m1 + m2) * V = m1 * v1 + m2 * v2 → (m1 + m2) * V ^ 2 / 2 = m1 * v1 ^ 2 / 2 + m2 * v2 ^ 2 / 2 := by
  intro H
  have h := H 1 1 1 (-1) 0 one_pos one_pos (by norm_num)
  norm_num at h
end HEQ4
#print axioms HEQ4.limit_is_not_law
#print axioms HEQ4.sticking_keeps_false
