/-
NWT3: the logical core of "a law carried by a constraint field". Lean certifies that conclusions follow from the premises
(reduced equations from sympy, the lines), not the premises.
Build: cd fable_independent_2026/lean_2026 && lake env lean <path>/NWT3.lean
-/
import Mathlib

namespace NWT3

/-- E1: with alpha = 2W/(1+W) the surviving scalar has speed squared 1/(3W): finite for every W > 0. -/
theorem e1_speed (W : ℝ) (h : 0 < W) :
    (2 - 2 * W / (1 + W)) / (3 * (2 * W / (1 + W))) = 1 / (3 * W) := by
  have : (1 + W) ≠ 0 := by positivity
  field_simp
  ring

/-- E4: lapse and curvature equations (r = rho/k^2) give the law's pull, whatever the source does. -/
theorem e4_law (W r f z : ℝ) (h : 0 < W)
    (lapse : 2 * W / (1 + W) * f + 2 * z = r) (curv : f + z = 0) :
    f = (1 + W) * (-r / 2) := by
  have h1 : (1 + W) ≠ 0 := by positivity
  have hz : z = -f := by linarith
  subst hz
  field_simp at lapse
  linarith

/-- A screened body (W at most 1e-7) meets both preferred-frame lines. -/
theorem g9 (W : ℝ) (h0 : 0 ≤ W) (h1 : W ≤ 1e-7) :
    8 * W / (1 + W) < 1e-4 ∧ W / (1 + W) < 4e-7 := by
  constructor <;> rw [div_lt_iff₀ (by linarith)] <;> norm_num at * <;> linarith

/-- The kink key is convex, is 1 at rest and 0 on the web: the opposite sign of the solved energy leaves room for it. -/
theorem kink_key : ConvexOn ℝ Set.univ (fun x : ℝ => max (1 - x) 0) ∧ max (1 - (0:ℝ)) 0 = 1 ∧
    ∀ x : ℝ, 1 ≤ x → max (1 - x) 0 = 0 := by
  refine ⟨⟨convex_univ, ?_⟩, by norm_num, fun x hx => max_eq_right (by linarith)⟩
  intro x _ y _ a b ha hb hab
  simp only [smul_eq_mul]
  apply max_le
  · nlinarith [mul_le_mul_of_nonneg_left (le_max_left (1 - x) 0) ha,
      mul_le_mul_of_nonneg_left (le_max_left (1 - y) 0) hb]
  · have := mul_nonneg ha (le_max_right (1 - x) 0)
    have := mul_nonneg hb (le_max_right (1 - y) 0)
    linarith

/-- Convex key: the inertia of matter is positive at every wavelength. -/
theorem no_ghost (rho s2 e k th : ℝ) (h : 0 < rho) (hs : 0 ≤ s2) (he : 0 ≤ e) :
    0 < rho + s2 * e * k ^ 2 / th ^ 2 := by positivity

/-- A key that is flat near rest and lower on the web is not convex, so it has a ghost. -/
theorem flat_key_not_convex (s : ℝ → ℝ) (d : ℝ) (hd : 0 < d) (hd1 : d < 1) (h0 : s 0 = 1) (hf : s d = 1)
    (h1 : s 1 < 1) : ¬ ConvexOn ℝ Set.univ s := by
  intro hc
  have h := hc.2 (Set.mem_univ 0) (Set.mem_univ 1) (by linarith : (0:ℝ) ≤ 1 - d) hd.le (by ring)
  simp only [smul_eq_mul, mul_zero, mul_one, zero_add, h0, hf] at h
  nlinarith

end NWT3

#print axioms NWT3.e1_speed
#print axioms NWT3.e4_law
#print axioms NWT3.g9
#print axioms NWT3.kink_key
#print axioms NWT3.no_ghost
#print axioms NWT3.flat_key_not_convex
