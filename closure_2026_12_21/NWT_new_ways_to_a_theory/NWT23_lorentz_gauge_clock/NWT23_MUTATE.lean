import Mathlib
/-! Twin: five wrong statements with the proofs of `NWT23.lean`. Every one must fail. -/
namespace NWT23M

theorem clock_rate_two (p0 p1 p2 p3 τ : ℝ) (hτ : 0 < τ) (h : τ ^ 2 = p0 ^ 2 - p1 ^ 2 - p2 ^ 2 - p3 ^ 2) :
    -(p0 / τ) ^ 2 + (-p1 / τ) ^ 2 + (-p2 / τ) ^ 2 + (-p3 / τ) ^ 2 = -2 := by
  have : τ ≠ 0 := hτ.ne'
  field_simp
  nlinarith

theorem falls_without_symmetry (H : Fin 4 → Fin 4 → ℝ) (u : Fin 4 → ℝ)
    (hn : ∀ m, ∑ n, H m n * u n = 0) : ∀ n, ∑ m, u m * H m n = 0 := by
  intro n
  rw [← hn n]
  exact Finset.sum_congr rfl fun m _ => by rw [mul_comm]

theorem extra_pull_constant (a0 g1 g2 : ℝ) (ha : 0 < a0) (h1 : 0 < g1) (h12 : g1 < g2) :
    g1 - g1 ^ 2 / (a0 + g1) = g2 - g2 ^ 2 / (a0 + g2) := by
  have : a0 + g1 ≠ 0 := by positivity
  have : a0 + g2 ≠ 0 := by linarith
  field_simp
  ring

theorem leftover_is_radiation (a v m M : ℝ) (ha : 0 < a) (h : 3 / 2 * a * v ^ 2 = m + M) :
    3 * (v / a) ^ 2 = 2 * (m + M) / a ^ 4 := by
  rw [← h]
  field_simp

theorem left_hand_plus (p n : ℝ) (h1 : p + n ≠ 0) (h2 : p - n ≠ 0) :
    (-(4 * p * n) / (p + n)) / ((p - n) ^ 2 / (p + n)) = 1 + ((p + n) / (p - n)) ^ 2 := by
  field_simp
  ring

end NWT23M
