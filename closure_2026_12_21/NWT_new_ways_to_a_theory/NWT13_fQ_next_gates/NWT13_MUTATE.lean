/- Twin of NWT13.lean with altered statements; every theorem must fail to compile. -/
import Mathlib
namespace NWT13M
/-- altered: no premise F' /= 0 -/
theorem isotropic (r F1 D : ℝ) (hr : 0 < r) (h : 4 * r * D * F1 = 0) : D = 0 := by
  have h2 : (4 * r * F1) * D = 0 := by linarith
  rcases mul_eq_zero.mp h2 with h3 | h3
  · nlinarith
  · exact h3
/-- altered: G^t_tt = G^r_tr (rate drops out) -/
theorem four_conditions (D E v : ℝ) (htr : D - E + 2 * v = 0) : D = E := by linarith
/-- altered: boost at least the ceiling -/
theorem ceiling (u uF : ℝ) (hF : 0 < uF) (hu : 0 ≤ u) (h : uF ^ 2 ≤ u ^ 2) :
    1 / (uF / (1 + uF)) ≤ 1 / (u / (1 + u)) := by
  have h1 : uF ≤ u := by nlinarith
  exact one_div_le_one_div_of_le (by positivity) (by nlinarith)
/-- altered: law kept -/
theorem law_boost (n : ℝ) (hn : 0 < n) (h : n * (n - 1) = 10) : n < 13 / 12 := by nlinarith
end NWT13M
