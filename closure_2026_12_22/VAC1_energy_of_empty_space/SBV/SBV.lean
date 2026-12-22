import Mathlib
/-! # SBV: a self-bound substance as empty space. What is proved (kappa is NOT derived here)
`h` heat pressure, `s` pressure of the attraction, `k` pressure of the repulsion, `a < b` their powers of the density; total pressure `h - s + k`; what a vacuum weighs is minus that.
Premises: the medium, power-law forces, Volovik's weight `e - q e'`, `kappa^2 = 4 pi P/rho` (MGE1). -/
open Real Set MeasureTheory
namespace SBV

/-- a substance with a rest frame: `w = -1` exactly when `mu n + T s = 0` -/
theorem rest_frame {e p x : ℝ} (h : e + p = x) : p = -e ↔ x = 0 := by constructor <;> intro g <;> linarith

/-- what has `p = -rho` everywhere feels no pull: its pressure has no slope -/
theorem no_pull {ρ p g dp : ℝ} (h : dp = -(ρ + p) * g) (w : p = -ρ) : dp = 0 := by rw [h, w]; ring

/-- balance: the vacuum's weight equals the heat pressure, so kappa^2 = 4 pi -/
theorem balance {ρ P κ : ℝ} (hP : 0 < P) (b : -ρ + P = 0) (k : κ ^ 2 = 4 * π * P / ρ) : κ ^ 2 = 4 * π := by
  have : ρ = P := by linarith
  rw [k, this]; field_simp

theorem balance_misses {κ : ℝ} (h0 : 0 < κ) (k : κ ^ 2 = 4 * π) : 3.5 < κ := by nlinarith [pi_gt_d2]

/-- cold edge: positive weight, and the ratio is `a/(b-a)` -/
theorem cold_edge {a b s k : ℝ} (ha : 0 < a) (hab : a < b) (hk : 0 < k) (e : -(a * s) + b * k = 0) :
    0 < s - k ∧ k / (s - k) = a / (b - a) := by
  have hs : s = b * k / a := by field_simp; linarith
  have d : 0 < b - a := by linarith
  have h1 : s - k = (b - a) * k / a := by rw [hs]; field_simp
  refine ⟨by rw [h1]; positivity, ?_⟩
  rw [h1]; field_simp

/-- with heat, every ratio `r > 0` occurs on the edge at the same powers, with weight one -/
theorem every_ratio {a b r : ℝ} (ha : 1 < a) (hab : a < b) (hr : 0 < r) :
    ∃ h s k : ℝ, 0 < h ∧ 0 < s ∧ 0 < k ∧ h - a * s + b * k = 0 ∧ s - h - k = 1 ∧ h / (s - h - k) = r := by
  have d : 0 < b - a := by linarith
  have n : 0 < a + r * (a - 1) := by nlinarith
  have hk : 0 < (a + r * (a - 1)) / (b - a) := div_pos n d
  refine ⟨r, 1 + r + (a + r * (a - 1)) / (b - a), (a + r * (a - 1)) / (b - a), hr, by linarith, hk, ?_, by ring, ?_⟩
  · field_simp; ring
  · have : 1 + r + (a + r * (a - 1)) / (b - a) - r - (a + r * (a - 1)) / (b - a) = 1 := by ring
    rw [this, div_one]

/-- so every kappa occurs -/
theorem every_kappa {a b κ : ℝ} (ha : 1 < a) (hab : a < b) (hκ : 0 < κ) :
    ∃ h s k : ℝ, 0 < h ∧ 0 < s ∧ 0 < k ∧ h - a * s + b * k = 0 ∧ 0 < s - h - k ∧ κ ^ 2 = 4 * π * h / (s - h - k) := by
  obtain ⟨h, s, k, h1, h2, h3, h4, h5, h6⟩ := every_ratio (r := κ ^ 2 / (4 * π)) ha hab (by positivity)
  refine ⟨h, s, k, h1, h2, h3, h4, by linarith, ?_⟩
  rw [mul_div_assoc, h6]; field_simp

/-- any medium that is stable at every density up to `n` has pressure not below zero there, so its weight is not positive -/
theorem stable_from_empty {p : ℝ → ℝ} {n : ℝ} (hn : 0 ≤ n) (h0 : p 0 = 0) (m : MonotoneOn p (Icc 0 n)) : -p n ≤ 0 := by
  have := m (left_mem_Icc.2 hn) (right_mem_Icc.2 hn) hn; linarith

/-- critical point of the power class: pressure strictly positive -/
theorem critical_positive {a b h s k : ℝ} (ha : 1 < a) (hab : a < b) (hk : 0 < k)
    (e1 : h - a * s + b * k = 0) (e2 : h - a ^ 2 * s + b ^ 2 * k = 0) : 0 < h - s + k := by
  have a1 : 0 < a - 1 := by linarith
  have hs : s = b * (b - 1) * k / (a * (a - 1)) := by
    have : a ≠ 0 := by linarith
    field_simp; nlinarith
  have hh : h = a * s - b * k := by linarith
  have : h - s + k = k * (b - a) * (b - 1) / a := by
    have a0 : a ≠ 0 := by linarith
    rw [hh, hs]; field_simp; ring
  rw [this]; have : 0 < b - a := by linarith
  have : 0 < b - 1 := by linarith
  positivity

/-- a constant added to the energy moves the weight one for one and leaves the edge where it was -/
theorem shift_weight (e : ℝ → ℝ) (C q : ℝ) : (e q + C) - q * deriv (fun x => e x + C) q = (e q - q * deriv e q) + C := by
  rw [deriv_add_const]; ring
theorem shift_edge (e : ℝ → ℝ) (C : ℝ) : deriv (deriv fun x => e x + C) = deriv (deriv e) := by
  congr 1; funext x; rw [deriv_add_const]

/-- cold power class: from balance to the edge the density falls by less than `exp (1/a)` -/
theorem stretch_limit {a b : ℝ} (ha : 0 < a) (hab : a < b) : (b / a) ^ (1 / (b - a)) < exp (1 / a) := by
  have hb : 0 < b := by linarith
  have d : 0 < b - a := by linarith
  have r : 0 < b / a := by positivity
  have l : log (b / a) < b / a - 1 := log_lt_sub_one_of_pos r (by rw [ne_eq, div_eq_one_iff_eq ha.ne']; exact hab.ne')
  rw [rpow_def_of_pos r, exp_lt_exp]
  have : b / a - 1 = (b - a) / a := by field_simp
  rw [this] at l
  calc log (b / a) * (1 / (b - a)) < (b - a) / a * (1 / (b - a)) := by gcongr
    _ = 1 / a := by field_simp

/-- sound not faster than light (`mu/n` does not grow with density) and a start at balance, stretched to density `y` (start = 1): `1 + w = mu y / e >= 2 y^2/(1+y^2)` -/
theorem causal_stretch {μ : ℝ → ℝ} {y : ℝ} (hy : 0 < y) (hy1 : y ≤ 1) (_hM : 0 < μ 1) (c : ContinuousOn μ (Icc y 1))
    (s : AntitoneOn (fun x => μ x / x) (Icc y 1)) (he : 0 < μ 1 - ∫ x in y..1, μ x) :
    2 * y ^ 2 / (1 + y ^ 2) ≤ μ y * y / (μ 1 - ∫ x in y..1, μ x) := by
  have low : ∀ x ∈ Icc y 1, μ 1 * x ≤ μ x := by
    intro x hx
    have := s hx (right_mem_Icc.2 hy1) hx.2
    simp only [div_one] at this
    exact (le_div_iff₀ (lt_of_lt_of_le hy hx.1)).1 this
  have i1 : IntervalIntegrable μ volume y 1 := by
    apply ContinuousOn.intervalIntegrable; rwa [uIcc_of_le hy1]
  have i2 : IntervalIntegrable (fun x => μ 1 * x) volume y 1 := (by fun_prop : Continuous fun x : ℝ => μ 1 * x).intervalIntegrable _ _
  have I := intervalIntegral.integral_mono_on hy1 i2 i1 low
  rw [intervalIntegral.integral_const_mul, integral_id] at I
  have t := low y (left_mem_Icc.2 hy1)
  rw [div_le_div_iff₀ (by positivity) he]
  have e1 : μ 1 - ∫ x in y..1, μ x ≤ μ 1 * (1 + y ^ 2) / 2 := by linarith
  calc 2 * y ^ 2 * (μ 1 - ∫ x in y..1, μ x) ≤ 2 * y ^ 2 * (μ 1 * (1 + y ^ 2) / 2) := by gcongr
    _ = μ 1 * y * y * (1 + y ^ 2) := by ring
    _ ≤ μ y * y * (1 + y ^ 2) := by gcongr

/-- MGE1's edge as a spinodal: attraction `A n^2` of gravity's strength and range `t/(m a0)`; then `a0^2 = 4 pi G n t` and the total pressure is `+ n t/2` -/
theorem one_edge {G m t a0 n A : ℝ} (hm : 0 < m) (ht : 0 < t) (ha : 0 < a0) (hA : A = 2 * π * G * m ^ 2 * (t / (m * a0)) ^ 2)
    (e : t = 2 * A * n) : a0 ^ 2 = 4 * π * G * (n * t) ∧ n * t - A * n ^ 2 = n * t / 2 := by
  constructor
  · rw [hA] at e; field_simp at e
    have : t * a0 ^ 2 = t * (4 * π * G * (n * t)) := by nlinarith
    exact mul_left_cancel₀ ht.ne' this
  · have : n * t = 2 * (A * n ^ 2) := by rw [e]; ring
    linarith
end SBV
#print axioms SBV.rest_frame
#print axioms SBV.no_pull
#print axioms SBV.balance
#print axioms SBV.balance_misses
#print axioms SBV.cold_edge
#print axioms SBV.every_ratio
#print axioms SBV.every_kappa
#print axioms SBV.stable_from_empty
#print axioms SBV.critical_positive
#print axioms SBV.shift_weight
#print axioms SBV.shift_edge
#print axioms SBV.stretch_limit
#print axioms SBV.causal_stretch
#print axioms SBV.one_edge
