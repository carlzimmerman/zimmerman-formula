import Mathlib

/-! CWJ1: the joint area and sphere solve cannot reach a = 1 at small curvature.
If the area equation forces C / b^2 ≤ K / h with b = a h (C > 0 the small-b Casimir constant,
K the largest right-hand side allowed by the sphere equation), then a^2 ≥ C / (K h). -/

theorem cwj1_area_lower_bound (C K h a : ℝ) (_hC : 0 < C) (hK : 0 < K) (hh : 0 < h) (ha : 0 < a)
    (hineq : C / (a * h) ^ 2 ≤ K / h) : C / (K * h) ≤ a ^ 2 := by
  have hb : 0 < (a * h) ^ 2 := by positivity
  rw [div_le_div_iff₀ hb hh] at hineq
  rw [div_le_iff₀ (by positivity)]
  nlinarith [hineq, sq_nonneg a, mul_pos hK hh]

theorem cwj1_unit_area_forces (C K h : ℝ) (hC : 0 < C) (hK : 0 < K) (hh : 0 < h)
    (hineq : C / (1 * h) ^ 2 ≤ K / h) : C ≤ K * h := by
  have := cwj1_area_lower_bound C K h 1 hC hK hh one_pos hineq
  rw [one_pow, div_le_one (by positivity)] at this
  exact this

/-- κ_proxy = 1/(2√a) is 1/2 exactly at a = 1. -/
theorem cwj1_kappa_half_iff (a : ℝ) (ha : 0 < a) : 1 / (2 * Real.sqrt a) = 1 / 2 ↔ a = 1 := by
  constructor
  · intro h
    have hs : Real.sqrt a = 1 := by
      have hpos : 0 < Real.sqrt a := Real.sqrt_pos.mpr ha
      field_simp at h; linarith
    have := Real.sq_sqrt ha.le
    rw [hs] at this; linarith
  · rintro rfl; simp

#print axioms cwj1_area_lower_bound
#print axioms cwj1_unit_area_forces
#print axioms cwj1_kappa_half_iff
