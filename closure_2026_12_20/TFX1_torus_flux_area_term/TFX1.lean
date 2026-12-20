import Mathlib

/-! TFX1: a torus flux does not pin the channel area at a = 1.
(i) the tuning-free area a = k/(2π) with k = 1/6 − 6c² is below 1 for every real c;
(ii) on the flux family 2πa² − k a − E = 0, a = 1 exactly when E = 2π − k;
(iii) κ² = π/(2k) equals 1/4 only at k = 2π, and no rational k is 2π. -/

theorem tfx1_k_below_two_pi (c : ℝ) : 1/6 - 6*c^2 < 2*Real.pi := by
  have := Real.pi_gt_three
  nlinarith [sq_nonneg c]

theorem tfx1_free_area_below_one (c : ℝ) : (1/6 - 6*c^2) / (2*Real.pi) < 1 := by
  have hp : 0 < 2*Real.pi := by positivity
  rw [div_lt_one hp]
  exact tfx1_k_below_two_pi c

theorem tfx1_unit_area_iff (k E : ℝ) :
    2*Real.pi*1^2 - k*1 - E = 0 ↔ E = 2*Real.pi - k := by
  constructor <;> intro h <;> linarith

theorem tfx1_kappa_quarter_iff (k : ℝ) (hk : 0 < k) : Real.pi / (2*k) = 1/4 ↔ k = 2*Real.pi := by
  constructor
  · intro h
    field_simp at h
    linarith
  · rintro rfl
    field_simp
    ring

theorem tfx1_no_rational_two_pi (q : ℚ) : (q : ℝ) ≠ 2*Real.pi := by
  intro h
  apply irrational_pi
  refine ⟨q/2, ?_⟩
  push_cast
  linarith

#print axioms tfx1_k_below_two_pi
#print axioms tfx1_free_area_below_one
#print axioms tfx1_unit_area_iff
#print axioms tfx1_kappa_quarter_iff
#print axioms tfx1_no_rational_two_pi
