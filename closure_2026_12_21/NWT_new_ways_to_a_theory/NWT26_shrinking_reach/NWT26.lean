import Mathlib

/-!
# NWT26: the range term with a higher power of the expansion rate

Lean certifies that the conclusions follow from the premises, not the premises. `e = ξ (K/K₀)^(n-2)`, `E = H/H₀`.
-/

namespace NWT26
open Real

/-- **The universe exists for every power.** The uniform equation `M η = q exp(-η)` has a positive solution for every `M, q > 0`. -/
theorem background_exists (M q : ℝ) (hM : 0 < M) (hq : 0 < q) : ∃ eta, 0 < eta ∧ M * eta = q * exp (-eta) := by
  have hc : ContinuousOn (fun x : ℝ => M * x - q * exp (-x)) (Set.Icc 0 (q / M)) := by fun_prop
  have h0 : M * 0 - q * exp (-0) ≤ 0 := by simp [hq.le]
  have hp : 0 < q / M := by positivity
  have h1 : 0 ≤ M * (q / M) - q * exp (-(q / M)) := by
    have a : M * (q / M) = q := by field_simp
    have b : exp (-(q / M)) ≤ 1 := exp_le_one_iff.mpr (by linarith)
    rw [a]; nlinarith
  obtain ⟨x, hx, he⟩ := intermediate_value_Icc hp.le hc ⟨h0, h1⟩
  have he' : M * x - q * exp (-x) = 0 := he
  refine ⟨x, ?_, by linarith⟩
  rcases hx.1.lt_or_eq with h | h
  · exact h
  · exfalso; rw [← h] at he'; simp at he'; linarith

/-- **Health.** With the terms that vary `K` itself the form is positive when `λ > n(n+1)/2 · e η²`. -/
theorem form_positive (n l e K eta x y : ℝ) (he : 0 < e) (hK : 0 < K)
    (h : n * (n + 1) / 2 * (e * eta ^ 2) < l) (hne : x ≠ 0 ∨ y ≠ 0) :
    0 < l * x ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * x ^ 2 + 2 * n * e * K * eta * x * y + e * K ^ 2 * y ^ 2 := by
  have id : l * x ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * x ^ 2 + 2 * n * e * K * eta * x * y + e * K ^ 2 * y ^ 2
      = e * (K * y + n * eta * x) ^ 2 + (l - n * (n + 1) / 2 * (e * eta ^ 2)) * x ^ 2 := by ring
  rw [id]
  have d : 0 < l - n * (n + 1) / 2 * (e * eta ^ 2) := by linarith
  by_cases hx : x = 0
  · subst hx
    have hy : y ≠ 0 := by rcases hne with h | h; exact absurd rfl h; exact h
    have : 0 < e * (K * y) ^ 2 := by positivity
    simpa using this
  · have a : 0 < (l - n * (n + 1) / 2 * (e * eta ^ 2)) * x ^ 2 := by positivity
    have b : 0 ≤ e * (K * y + n * eta * x) ^ 2 := by positivity
    linarith

/-- The condition is sharp: at or below it there is a direction that is not positive. -/
theorem form_sharp (n l e K eta : ℝ) (hK : 0 < K) (h : l ≤ n * (n + 1) / 2 * (e * eta ^ 2)) :
    ∃ x y : ℝ, x ≠ 0 ∧ l * x ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * x ^ 2 + 2 * n * e * K * eta * x * y + e * K ^ 2 * y ^ 2 ≤ 0 := by
  refine ⟨1, -(n * eta) / K, one_ne_zero, ?_⟩
  have : l * 1 ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * 1 ^ 2 + 2 * n * e * K * eta * 1 * (-(n * eta) / K) + e * K ^ 2 * (-(n * eta) / K) ^ 2
      = l - n * (n + 1) / 2 * (e * eta ^ 2) := by field_simp; ring
  rw [this]; linarith

/-- **Why no power helps late growth.** If the reach condition `ξ E₁^n ≤ m` holds at the lenses, then at every later time (`1 ≤ E ≤ E₁`) the
range term is no stronger than `m`, whatever `n` is. -/
theorem late_times (n : ℕ) (xi m E E1 : ℝ) (hxi : 0 ≤ xi) (hE : 1 ≤ E) (hE1 : E ≤ E1) (h : xi * E1 ^ n ≤ m) : xi * E ^ n ≤ m :=
  le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith) hE1 n) hxi) h

/-- A larger power lowers the largest `ξ` the lenses allow. -/
theorem xi_edge_falls (n : ℕ) (m E : ℝ) (hm : 0 < m) (hE : 1 < E) : m / E ^ (n + 1) < m / E ^ n :=
  div_lt_div_of_pos_left hm (by positivity) (pow_lt_pow_right₀ hE (Nat.lt_succ_self n))

/-! The altered statements of the twin are false. -/

theorem m1_false : ¬ ∀ n l e K eta x y : ℝ, 0 < l → 0 < e → 0 < K → (x ≠ 0 ∨ y ≠ 0) →
    0 < l * x ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * x ^ 2 + 2 * n * e * K * eta * x * y + e * K ^ 2 * y ^ 2 := by
  intro h; have := h 4 1 1 1 1 1 (-4) one_pos one_pos one_pos (Or.inl one_ne_zero); norm_num at this

theorem m2_false : ¬ ∃ eta : ℝ, eta ≤ 0 ∧ (1 : ℝ) * eta = 1 * exp (-eta) := by
  rintro ⟨eta, h, h2⟩; have := exp_pos (-eta); linarith

theorem m3_false : ¬ ∀ (n : ℕ) (xi m E E1 : ℝ), 0 ≤ xi → 1 ≤ E → E1 ≤ E → xi * E1 ^ n ≤ m → xi * E ^ n ≤ m := by
  intro h; have := h 1 1 1 2 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

end NWT26

#print axioms NWT26.background_exists
#print axioms NWT26.form_positive
#print axioms NWT26.form_sharp
#print axioms NWT26.late_times
#print axioms NWT26.xi_edge_falls
