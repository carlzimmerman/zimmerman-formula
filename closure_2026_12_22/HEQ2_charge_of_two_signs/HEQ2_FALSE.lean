import HEQ2
/-! Two of the altered statements are false. -/
namespace HEQ2
theorem half_share_false : ¬ ∀ a0 f : ℝ, 0 < a0 → 0 < f → ((∀ g gb gc X, 0 < g → Rest a0 f gb gc X g → g ^ 2 = gb * (a0 + g)) ↔ f = 1 / 2) := by
  intro H
  have h := (H 1 1 one_pos one_pos).1 ((law_needs_full_share one_pos one_pos).2 rfl)
  norm_num at h
theorem larger_first_false : ¬ ∀ c W k k' : ℝ, c ≠ 0 → 0 < k → k < k' → c ^ 2 * k' ^ 2 - W ^ 2 < c ^ 2 * k ^ 2 - W ^ 2 := by
  intro H
  have h := H 1 0 1 2 one_ne_zero one_pos one_lt_two
  norm_num at h
end HEQ2
#print axioms HEQ2.half_share_false
#print axioms HEQ2.larger_first_false
