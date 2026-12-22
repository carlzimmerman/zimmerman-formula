import Mathlib
/-! Twin of PKW5.lean with altered (false) statements: every theorem must fail. -/
noncomputable section
namespace PKW5

theorem J1_silent {A u c S X p : ℝ} {m : ℕ} (hA : 0 ≤ A) (hu : 0 ≤ u) (hc : 0 ≤ c) (hp : p ≤ S * u) (small : c ^ m * S ≤ 3 * X) : max (A * c ^ m * p - 2 * (X * (A * u))) 0 = 0 := by
  apply max_eq_right
  have a : A * c ^ m * p ≤ A * c ^ m * (S * u) := mul_le_mul_of_nonneg_left hp (by positivity)
  have b : (A * u) * (c ^ m * S) ≤ (A * u) * (2 * X) := mul_le_mul_of_nonneg_left small (by positivity)
  nlinarith

theorem J2_silent {A u c S X p : ℝ} {n : ℕ} (hA : 0 ≤ A) (hu : 0 ≤ u) (hc : 0 ≤ c) (hp : p ≤ S * u) (small : c ^ (n + 1) * S ≤ 2 * X) : max (A * c ^ (n + 1) * p - 2 * (X * c * (A * u))) 0 = 0 := by
  apply max_eq_right
  have a : A * c ^ (n + 1) * p ≤ A * c ^ (n + 1) * (S * u) := mul_le_mul_of_nonneg_left hp (by positivity)
  have b : (A * u * c) * (c ^ n * S) ≤ (A * u * c) * (2 * X) := mul_le_mul_of_nonneg_left small (by positivity)
  have e : A * c ^ (n + 1) * (S * u) = (A * u * c) * (c ^ n * S) := by ring
  nlinarith

theorem J1_open_J2_open {x X b c : ℝ} (hX : 0 ≤ X) (hb : 0 ≤ b) (h1 : c ≤ 1) : max (x - 2 * (X * c * b)) 0 ≤ max (x - 2 * (X * b)) 0 := by
  apply max_le_max _ le_rfl
  have : X * b * c ≤ X * b * 1 := mul_le_mul_of_nonneg_left h1 (by positivity)
  nlinarith

theorem counterforce {U : ℝ × ℝ → ℝ} {L : ℝ × ℝ →L[ℝ] ℝ} {a b : ℝ} (rel : ∀ t, U (a + t, b + t) = U (a, b)) (d : HasFDerivAt U L (a, b)) : L (1, 0) - L (0, 1) = 0 := by
  have g : HasDerivAt (fun t : ℝ => (a + t, b + t)) ((1, 1) : ℝ × ℝ) 0 := ((hasDerivAt_id (0:ℝ)).const_add a).prodMk ((hasDerivAt_id (0:ℝ)).const_add b)
  have d' : HasFDerivAt U L ((fun t : ℝ => (a + t, b + t)) 0) := by simpa using d
  have h := d'.comp_hasDerivAt (0:ℝ) g
  have k : (U ∘ fun t : ℝ => (a + t, b + t)) = fun _ => U (a, b) := funext rel
  rw [k] at h
  have z := h.unique (hasDerivAt_const (0:ℝ) (U (a, b)))
  rw [← map_add]; simpa using z

end PKW5
