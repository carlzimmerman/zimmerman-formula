/-
HSX4_MUTATE: every statement below is an altered (false) copy of one in HSX4.lean and must fail to compile.
HSX4: a derived external-field key for model A. What Lean certifies here: the algebra that the words rest on.
Premises appear as hypotheses or definitions: the second variation of the key (R), the khronon's own stiffness (w),
the filter F in (0, 1], the cross term on a uniform field, and the numbers printed by hsx4.py / hsx4_field.py.
Lean certifies that the conclusions follow from them, not the premises. Says nothing about nature.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/HSX_healthy_screen_model_a/HSX4_derived_key/HSX4.lean
-/
import Mathlib

namespace HSX4M

/-- K-b: the disformal matter metric g~(v,w) = g(v,w) + B (u.v)(u.w) equals g on vectors tangent to the clock's leaves (u.v = 0):
the leaf metric, hence the leaf Laplacian and the filter's length, is unchanged whatever B is -/
theorem leaf_metric {gvw B uv uw : ℝ} (h : uw = 1) : gvw + B * uv * uw = gvw := by
  subst h; ring

/-- C0, K-a0 (no smoothing): a key read off the khronon adds R at every wavenumber while the filter term w F^2 falls to 0;
any R < 0 somewhere leaves a filter value in (0, 1] where the kinetic form is negative (a ghost) -/
theorem raw_key_ghost {w R : ℝ} (hw : 0 < w) (hR : 0 < R) : ∃ F : ℝ, 0 < F ∧ F ≤ 1 ∧ w * F ^ 2 + R < 0 := by
  set t := min 1 (-R / (2 * w)) with ht
  have ht0 : 0 < t := lt_min one_pos (div_pos (by linarith) (by linarith))
  have ht1 : t ≤ 1 := min_le_left _ _
  have ht2 : t ≤ -R / (2 * w) := min_le_right _ _
  refine ⟨Real.sqrt t, Real.sqrt_pos.mpr ht0, ?_, ?_⟩
  · rw [Real.sqrt_le_one]; exact ht1
  · rw [Real.sq_sqrt ht0.le]
    have : w * t ≤ w * (-R / (2 * w)) := mul_le_mul_of_nonneg_left ht2 hw.le
    have e : w * (-R / (2 * w)) = -R / 2 := by field_simp
    linarith

/-- K-a1, K-a2 (key smoothed by the filter's own operator): the key's term carries the same F^2 as the khronon's own term,
so w + R > 0 is enough at every wavenumber -/
theorem smoothed_key_ok {w R F : ℝ} (hF : F ≠ 0) (h : 0 < w - R) : 0 < w * F ^ 2 + R * F ^ 2 := by
  have : 0 < F ^ 2 := by positivity
  nlinarith

/-- a key read off the lapse: if 1 + R_min > 0 the acceleration sector keeps its sign for every R >= R_min and every
smoothing factor F_S in [0, 1] -/
theorem lapse_key_ok {Rmin R FS : ℝ} (h : 0 < 1 + Rmin) (hR : Rmin ≤ R) (h0 : 0 ≤ FS) (h1 : FS ≤ 2) : 0 < 1 + R * FS ^ 2 := by
  have hs : FS ^ 2 ≤ 1 := by nlinarith
  have hs0 : 0 ≤ FS ^ 2 := sq_nonneg FS
  rcases le_or_gt 0 R with hr | hr
  · nlinarith [mul_nonneg hr hs0]
  · nlinarith [mul_le_mul_of_nonpos_left hs hr.le]

/-- uniform field: the only key term is the cross term; with a falling switch (r = (dl^2/dX)/l^2 <= 0) it is never negative -/
theorem cross_nonneg {X0 c2 Mk F S r : ℝ} (hX : 0 ≤ X0) (hc : 0 ≤ c2) (hM : 0 ≤ Mk) (hF0 : 0 ≤ F) (hF1 : F ≤ 1) (hS : 0 ≤ S) (hr : 0 ≤ r) :
    0 ≤ -2 * X0 * c2 * Mk * F * (1 - F) * S * r / (1 + Mk * F ^ 2) := by
  apply div_nonneg _ (by positivity)
  have h1 : 0 ≤ X0 * c2 * Mk * F * (1 - F) * S := by
    have : 0 ≤ 1 - F := by linarith
    positivity
  nlinarith [mul_nonneg h1 (by linarith : (0:ℝ) ≤ -r)]

/-- C0, K-a0: a point mass in a uniform field has a saddle where the raw key is exactly zero (units G M = 1, field eta) -/
theorem saddle {eta z : ℝ} (he : 0 < eta) (h : z ^ 2 = 2 / eta) : -1 / z ^ 2 + eta = 0 := by
  have := he.ne'; rw [h]; field_simp; ring

/-- K-a1: the key smoothed at l_lo never reaches 0 near the Sun when the largest smoothed own field is below the external field -/
theorem no_saddle {eta own ownmax : ℝ} (h : own ≤ ownmax) (hm : eta < ownmax) : 0 < eta - own := by linarith

/-- X_c rule for K-a2, canonical: hi = 1.900 / 4.4497 (Sun) lies below lo = 0.1536 / 0.32459 (Pal 4, worst cell), so the window
is empty and l_hi is refitted (FITTED) -/
theorem ka2_window_empty_canonical : (0.1536 : ℝ) / 0.32459 < 1.900 / 4.4497 := by norm_num

/-- the same on alt: hi = 1.572 / 4.4497, lo = 0.1349 / 0.32459 -/
theorem ka2_window_empty_alt : (0.1349 : ℝ) / 0.32459 < 1.572 / 4.4497 := by norm_num

/-- K-c with psi a propagating scalar: needed eps^2 (0.084 / 0.063) exceeds the growth bound 0.0057 on both footings -/
theorem kc_dyn_closed : (0.063 : ℝ) < 0.0057 ∧ (0.0057 : ℝ) < 0.084 := by norm_num

/-- K-c with psi a constraint: needed 0.0052 / 0.0040 against 0.0057: open, by a factor below 1.5 on both footings -/
theorem kc_con_narrow : (0.0052 : ℝ) < 0.0057 ∧ (0.0040 : ℝ) < 0.0057 ∧ (0.0057 : ℝ) / 0.0040 < 1.2 := by norm_num

end HSX4M

#print axioms HSX4M.leaf_metric
#print axioms HSX4M.raw_key_ghost
#print axioms HSX4M.smoothed_key_ok
#print axioms HSX4M.lapse_key_ok
#print axioms HSX4M.cross_nonneg
#print axioms HSX4M.saddle
#print axioms HSX4M.no_saddle
#print axioms HSX4M.ka2_window_empty_canonical
#print axioms HSX4M.ka2_window_empty_alt
#print axioms HSX4M.kc_dyn_closed
#print axioms HSX4M.kc_con_narrow
