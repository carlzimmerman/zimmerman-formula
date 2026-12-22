import Mathlib
/-! # WND1: four wrong copies of the theorems, each proved false -/
namespace WND1

/-- half the size -/
theorem wind_budget_false : ¬ ∀ G H V f α s Q m : ℝ, 0 < G → 0 < H → 0 < V → 0 < f → 0 ≤ s → 0 ≤ Q →
    m = f * (V ^ 3 / (10 * G * H)) - s * m * (Q / V) → (α * V) ^ 4 / (G * m) = 5 * α ^ 4 * H / f * (V + s * Q) := by
  intro h
  have := h 1 1 1 1 1 0 0 (1 / 10) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num at this

/-- the other way round -/
theorem grows_with_stars_false : ¬ ∀ α H f V Q s t : ℝ, 0 < α → 0 < H → 0 < f → 0 < Q → s < t →
    10 * α ^ 4 * H / f * (V + t * Q) < 10 * α ^ 4 * H / f * (V + s * Q) := by
  intro h
  have := h 1 1 1 1 1 0 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num at this

/-- twice as close to constant -/
theorem near_constant_false : ¬ ∀ α H f V Q s e : ℝ, 0 < H → 0 < f → 0 ≤ V → V ≤ e * (s * Q) →
    10 * α ^ 4 * H / f * (V + s * Q) ≤ (1 + e / 2) * (10 * α ^ 4 * H / f * (s * Q)) := by
  intro h
  have := h 1 1 1 1 1 1 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num at this

/-- `f = 1` allowed: then there is no cold part, `g = b`, and `a = 0` does it -/
theorem toy_not_formB_false : ¬ ∀ f q : ℝ, 0 < f → f ≤ 1 → 0 < q →
    ¬ ∃ a : ℝ, ∀ x : ℝ, 0 < x → f * x * (x / (x + q)) * ((1 - f) * x + f * x * (x / (x + q)) + a) = ((1 - f) * x + f * x * (x / (x + q))) ^ 2 := by
  intro h
  exact h 1 1 one_pos le_rfl one_pos ⟨0, fun x _ => by ring⟩

end WND1

#print axioms WND1.wind_budget_false
#print axioms WND1.grows_with_stars_false
#print axioms WND1.near_constant_false
#print axioms WND1.toy_not_formB_false
