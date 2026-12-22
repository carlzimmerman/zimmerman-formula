import Mathlib
/-! VAC1 REL: algebra of a vacuum energy that runs down until c H = q a0. Units c = 1.
These certify the algebra only, not that nature has such a stopper. -/
open Real
namespace REL

/-- vacuum energy 3H^2/(8 pi G) in units a0^2/(8 pi G), at H = q a0 -/
theorem V_of_q (q a G : ℝ) (ha : 0 < a) (hG : 0 < G) :
    (3 * (q * a) ^ 2 / (8 * π * G)) / (a ^ 2 / (8 * π * G)) = 3 * q ^ 2 := by
  have := pi_pos
  field_simp

/-- a rational stop never gives exactly one half -/
theorem rational_q_never_half (q : ℚ) : 8 * π / (3 * (q : ℝ) ^ 2) ≠ 1 / 4 := by
  intro h
  by_cases hq : (q : ℝ) = 0
  · simp [hq] at h
  · have h2 : π = ((3 * q ^ 2 / 32 : ℚ) : ℝ) := by
      push_cast
      field_simp at h
      linarith
    exact irrational_pi ⟨_, h2.symm⟩

/-- a stop at c H of 5 a0 or less leaves kappa above 0.562, the upper end at 2 errors -/
theorem early_enough (q : ℝ) (h0 : 0 < q) (h5 : q ≤ 5) : (0.562 : ℝ) ^ 2 < 8 * π / (3 * q ^ 2) := by
  rw [lt_div_iff₀ (by positivity)]
  nlinarith [pi_gt_d2, mul_self_nonneg q, mul_nonneg h0.le (sub_nonneg.2 h5)]

/-- marginal membrane with the tension of a clock wall of D e-folds -/
theorem membrane_step (a G D : ℝ) (ha : 0 < a) (hG : 0 < G) :
    6 * π * G * (a * D / (4 * π * G)) ^ 2 / (a ^ 2 / (8 * π * G)) = 3 * D ^ 2 := by
  have := pi_pos
  field_simp
  ring

/-- brake at its largest hold against a push equal to the vacuum energy -/
theorem brake_stop (H a G : ℝ) (hH : 0 < H) (hG : 0 < G) :
    3 * H * (a / (4 * π * G)) = 3 * H ^ 2 / (8 * π * G) ↔ H = 2 * a := by
  have := pi_pos
  constructor
  · intro h
    field_simp at h
    nlinarith
  · rintro rfl
    field_simp
    ring

/-- with the law's smooth function the run never stops -/
theorem creep_never_stops (h : ℝ) (h0 : 0 < h) (h1 : h < 1) : 1 / 6 < 1 / (6 * (1 - h)) := by
  apply one_div_lt_one_div_of_lt <;> nlinarith

/-- if the law's argument is never below u0, the boost is never above 1 + 1/u0 -/
theorem law_dead (u u0 : ℝ) (h0 : 0 < u0) (h : u0 ≤ u) : 1 + 1 / u ≤ 1 + 1 / u0 := by
  have := one_div_le_one_div_of_le h0 h
  linarith

/-- curvature trigger 12 xi q^2 = 1: one half needs xi = 1/(128 pi) -/
theorem coupling_for_half (xi q : ℝ) (hq : 0 < q) (h : 12 * xi * q ^ 2 = 1)
    (hk : 8 * π / (3 * q ^ 2) = 1 / 4) : xi = 1 / (128 * π) := by
  have hp := pi_pos
  have h2 : q ^ 2 = 32 * π / 3 := by
    field_simp at hk
    linarith
  rw [h2] at h
  field_simp
  linarith
end REL
#print axioms REL.V_of_q
#print axioms REL.rational_q_never_half
#print axioms REL.early_enough
#print axioms REL.membrane_step
#print axioms REL.brake_stop
#print axioms REL.creep_never_stops
#print axioms REL.law_dead
#print axioms REL.coupling_for_half
