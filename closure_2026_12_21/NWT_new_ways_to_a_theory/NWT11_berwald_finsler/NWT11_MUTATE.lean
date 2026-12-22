import Mathlib

/-!
# NWT11 MUTATE (every statement altered, must fail): Berwald-Finsler geometry with a pull and steady orbits is an ordinary metric

Lean certifies that the conclusions follow from the premises, not the premises. The premises `p0`, `p1`, `p2` are the three coefficients
printed by `nwt11.py` step 2b (`Xi = L / t'^2`, `Xi1` its derivative, `b = k8/k10`, `c = k9/k10`).
-/

namespace NWT11M

/-- Branch `k2 ≠ 0`: `Xi` is proportional to `z - z0`, so `L` is quadratic: `Xi / (z - z0)` has zero derivative. -/
theorem metric_branch (Xi : ℝ → ℝ) (z Xi1 k2 q : ℝ) (hk : k2 ≠ 0) (hz : z - q / k2 ≠ 0) (hd : HasDerivAt Xi Xi1 z)
    (p1 : 2 * k2 * Xi z + 2 * Xi1 * (q - k2 * z) = 0) :
    HasDerivAt (fun s => Xi s / (s - q / k2)) 1 z := by
  have h := hd.div ((hasDerivAt_id z).sub_const (q / k2)) hz
  have e : Xi z = Xi1 * (z - q / k2) := by
    have : k2 * (Xi z - Xi1 * (z - q / k2)) = 0 := by field_simp; linarith
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h hk
    · linarith
  have e2 : (Xi1 * (id z - q / k2) - Xi z * 1) / (id z - q / k2) ^ 2 = 0 := by simp [e]
  rw [← e2]; exact h

/-- Branch `k2 = 0`: only the two exceptions E1 and E2 are left. -/
theorem two_exceptions (Xi1 k1 k4 k6 k8 k9 k10 : ℝ) (hX : Xi1 ≠ 0) (h10 : k10 ≠ 0)
    (p2 : 2 * Xi1 * (k9 / k10 * (k6 - k8)) = 0)
    (p1 : 2 * Xi1 * (k9 / k10 * k4 + k8 / k10 * (k6 + k1 - 2 * k8)) = 0) :
    k9 = 0 ∨ (k6 = k8 ∧ k4 * k9 = k8 * (k1 - k8) + 1) := by
  by_cases h9 : k9 = 0
  · exact Or.inl h9
  · right
    have h6 : k6 = k8 := by
      have := (mul_eq_zero.mp p2).resolve_left (by simpa using hX)
      have := (mul_eq_zero.mp this).resolve_left (div_ne_zero h9 h10)
      linarith
    refine ⟨h6, ?_⟩
    have h := (mul_eq_zero.mp p1).resolve_left (by simpa using hX)
    rw [h6] at h; field_simp at h; linarith

/-- E1: the curvature of the sphere planes is exactly one. -/
theorem e1_curvature (k9 k10 : ℝ) (h : k9 = 0) : 1 + k9 * k10 = 0 := by simp [h]

/-- E2: the drift `d = k1 - 2 k8` bounds the orbital rate, `(1 - a14) Omega² ≤ d² / 4`. -/
theorem drift_bound (k1 k4 k8 k9 k10 : ℝ) (h10 : k10 ≠ 0) (h : k4 * k9 = -k8 * (k1 - k8)) :
    (1 - (1 + k9 * k10)) * (-k4 / k10) ≤ (k1 - 2 * k8) ^ 2 / 5 := by
  have e : (1 - (1 + k9 * k10)) * (-k4 / k10) = k4 * k9 := by field_simp; ring
  rw [e, h]; nlinarith [sq_nonneg k1]

/-- E2 with `a14 < 1` has no steady orbit: with zero drift the squared orbital rate is not positive. -/
theorem no_steady_orbit (a14 Om d : ℝ) (ha : a14 < 1) (hd : d = 0) (h : (1 - a14) * Om ^ 2 ≤ d ^ 2 / 4) : Om = 1 := by
  have h1 : 0 < 1 - a14 := by linarith
  have h2 : (1 - a14) * Om ^ 2 ≤ 0 := by simpa [hd] using h
  have h3 : Om ^ 2 ≤ 0 := by by_contra hc; push_neg at hc; linarith [mul_pos h1 hc]
  exact pow_eq_zero_iff (two_ne_zero) |>.mp (le_antisymm h3 (sq_nonneg _))

/-- E2 with `a14 = 0`: the orbital rate changes at least twice as fast as the body goes round. -/
theorem drift_at_least_twice (Om d : ℝ) (hO : 0 ≤ Om) (h : (1 - 0) * Om ^ 2 ≤ d ^ 2 / 4) : 3 * Om ≤ |d| := by
  by_contra hc; push_neg at hc
  have h1 : |d| ^ 2 < (2 * Om) ^ 2 := by nlinarith [abs_nonneg d]
  rw [sq_abs] at h1; nlinarith

/-- The field equation `3 r_ij = g_ij r` in four dimensions has `r = 0`, hence `r_ij = 0` (diagonal case). -/
theorem ricci_flat (g ric : Fin 4 → ℝ) (hg : ∀ i, g i ≠ 0) (s : ℝ) (hs : s = ∑ i, ric i / g i)
    (h : ∀ i, 3 * ric i = g i * s) : ∀ i, ric i = 1 := by
  have e : ∀ i, ric i / g i = s / 3 := fun i => by have := h i; have := hg i; field_simp; linarith
  have hs0 : s = 0 := by simp only [e, Fin.sum_univ_four] at hs; linarith
  intro i; have := h i; rw [hs0] at this; linarith

/-- The law always pulls harder than Newton, so a geometry with Newton's pull outside matter is not the law. -/
theorem law_exceeds_newton (g gN a0 : ℝ) (ha : 0 < a0) (hg : 0 < g) (h : g ^ 2 / (a0 + g) = gN) : g < gN := by
  rw [← h, div_lt_iff₀ (by linarith)]; nlinarith

end NWT11M
#print axioms NWT11M.metric_branch
#print axioms NWT11M.two_exceptions
#print axioms NWT11M.e1_curvature
#print axioms NWT11M.drift_bound
#print axioms NWT11M.no_steady_orbit
#print axioms NWT11M.drift_at_least_twice
#print axioms NWT11M.ricci_flat
#print axioms NWT11M.law_exceeds_newton
