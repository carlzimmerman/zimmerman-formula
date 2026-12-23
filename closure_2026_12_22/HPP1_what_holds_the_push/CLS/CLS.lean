import Mathlib

/-! HPP1 CLS: what a holder of the vacuum's push can and cannot be. a0 = B x, energy K x^2/2 from balance. Algebra from stated premises only. -/

namespace CLS
open Real

/-- 1. A push that thins as a^(-s), with s at least 1, was at least twice as large at half the size of space. -/
theorem thinning_fails {x : ℝ → ℝ} {X s : ℝ} (hX : 0 < X) (hs : 1 ≤ s) (h : ∀ a, 0 < a → x a = X * a ^ (-s)) :
    2 * x 1 ≤ x (1 / 2) := by
  rw [h 1 one_pos, h (1 / 2) (by norm_num), one_rpow]
  have h2 : (1 / 2 : ℝ) ^ (-s) = 2 ^ s := by
    rw [one_div, inv_rpow (by norm_num : (0 : ℝ) ≤ 2), rpow_neg (by norm_num : (0 : ℝ) ≤ 2), inv_inv]
  have h3 : (2 : ℝ) ≤ 2 ^ s := by
    calc (2 : ℝ) = 2 ^ (1 : ℝ) := (rpow_one 2).symm
      _ ≤ 2 ^ s := rpow_le_rpow_of_exponent_le (by norm_num) hs
  rw [h2]; nlinarith

/-- 2. A steady force that comes from an energy only moves the lowest point: there the spring and the force are equal,
    and no other place is lower. Whatever cancels the energy of the lowest point leaves nothing. -/
theorem force_only_moves_balance {K F C : ℝ} (hK : 0 < K) (x : ℝ) :
    K * (F / K) ^ 2 / 2 - F * (F / K) + C ≤ K * x ^ 2 / 2 - F * x + C ∧
      K * (F / K) ^ 2 / 2 - F * (F / K) = -(F ^ 2 / (2 * K)) := by
  have e : K * (F / K) ^ 2 / 2 - F * (F / K) = -(F ^ 2 / (2 * K)) := by field_simp; ring
  refine ⟨?_, e⟩
  have h : 0 ≤ (K * x - F) ^ 2 / (2 * K) := by positivity
  have h2 : (K * x - F) ^ 2 / (2 * K) = K * x ^ 2 / 2 - F * x + F ^ 2 / (2 * K) := by field_simp; ring
  linarith

/-- 3. The push drops out of kappa: only the coupling squared over the spring stays. -/
theorem push_drops_out {κ B K c G x : ℝ} (hK : 0 < K) (hc : 0 < c) (hG : 0 < G) (hx : x ≠ 0)
    (h : (B * x) ^ 2 = κ ^ 2 * c ^ 2 * G * (K * x ^ 2 / 2)) : κ ^ 2 = 2 * B ^ 2 / (K * c ^ 2 * G) := by
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
  rw [eq_div_iff (by positivity)]
  apply mul_right_cancel₀ hx2
  linarith [h]

/-- 4. The law's pull on x at strong pulls (y in units of a0) beats a twentieth of a spring V as soon as y is large enough. -/
theorem law_lifts {V y : ℝ} (hy : 0 ≤ y) (hV : 0 < V) (h : V / 10 + 4 * log (1 + y) ≤ 2 * y) :
    1 / 20 ≤ (2 * y - 4 * log (1 + y) + 2 * y / (1 + y)) / (2 * V) := by
  have h1 : 0 ≤ 2 * y / (1 + y) := by positivity
  rw [le_div_iff₀ (by positivity)]
  linarith

end CLS
#print axioms CLS.thinning_fails
#print axioms CLS.force_only_moves_balance
#print axioms CLS.push_drops_out
#print axioms CLS.law_lifts
