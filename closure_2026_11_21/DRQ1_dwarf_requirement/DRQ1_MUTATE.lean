/-
DRQ1 deficit-arithmetic certificate (2026-11-22). Lane closure_2026_11_21/DRQ1_dwarf_requirement (drq1_spec.py).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Certifies algebra only, plus one printed spec value recomputed from rounded inputs; no word of the lane.
  Q1 X(x) = (sqrt(1 + 4 x^2) - 1)/2 satisfies X^2 + X = x^2 (the law's held charge, as RRG1 R1)
  Q2 for X > 0: the deficit dN = X (1 - D) is positive iff D < 1
  Q3 for X > 0: (1 + D X) / (1 + X) < 1 iff D < 1 (the shortfall in g at R_k has the sign of 1 - D)
  Q4 the resolution chain D_ext = D_gen R_res r_E3 is below D_gen when 0 < R_res, r_E3 < 1 and D_gen > 0
  Q5 9.0 canonical z 0 k 2 at D_ext: with X = 25.02 and D = 0.5504 (printed, rounded), MUTATE claims dN >= 12.00 (false: must not compile)
-/
import Mathlib

namespace DRQ1_MUTATE

noncomputable def X (x : ℝ) : ℝ := (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2

theorem Q1_law (x : ℝ) : X x ^ 2 + X x = x ^ 2 := by
  have h : Real.sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := Real.sq_sqrt (by positivity)
  unfold X; nlinarith [h]

theorem Q2_deficit_pos {Xk D : ℝ} (hX : 0 < Xk) : 0 < Xk * (1 - D) ↔ D < 1 := by
  constructor
  · intro h; by_contra hc; push_neg at hc; nlinarith
  · intro h; exact mul_pos hX (by linarith)

theorem Q3_g_short {Xk D : ℝ} (hX : 0 < Xk) : (1 + D * Xk) / (1 + Xk) < 1 ↔ D < 1 := by
  have h1 : 0 < 1 + Xk := by linarith
  rw [div_lt_one h1]
  constructor
  · intro h; by_contra hc; push_neg at hc; nlinarith
  · intro h; nlinarith

theorem Q4_chain {Dg R r : ℝ} (hD : 0 < Dg) (hR0 : 0 < R) (hR1 : R < 1) (hr0 : 0 < r) (hr1 : r < 1) :
    Dg * R * r < Dg := by
  have : R * r < 1 := by nlinarith
  nlinarith [mul_pos hD hR0]

theorem Q5_spec_value : (12.00 : ℝ) ≤ 25.02 * (1 - 0.5504) ∧ 25.02 * (1 - 0.5504) ≤ (11.26 : ℝ) := by
  constructor <;> norm_num

end DRQ1_MUTATE
