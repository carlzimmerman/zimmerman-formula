import Mathlib

/-!
# SKY1 — does form B's action produce its own screen? (closure_2026_12_10/SKY1_screen_from_the_action)

The algebra behind the lane's words, over Mathlib's reals and complexes. The variations and the dispersion relations
are sympy (`sky1_derive.py`); their outputs enter here as the derived closed forms.

Question A (the clock at Q = 1):
* `held_energy_pos`, `W_legendre_nonneg`, `flux_increasing`: every term of the held branch's n.n T is positive
  (cold-dust term for Q > 1, W at the Legendre point, the P divergence of a spherical field whose r^2 g grows and
  whose g falls), so the fallen clock (Q = 1, P = 0, zero) is lower at every radius: no energy boundary (M2).
* `reflection_only_at_one`: Q -> 2 - Q rescales d ln Q by Q/(Q - 2), which is -1 only at Q = 1 (M4: no symmetry).
* `dust_frozen`: a clock perturbation with no restoring term (chi'' = 0, case i of M1) keeps its rate chi' constant.
* `fallen_dispersion_zero`: case i's det M = -omega^2 c (c > 0) vanishes only at omega = 0.
* `roots_conjugate`: a real quadratic's complex roots come in conjugate pairs, so a decaying mode always has a
  growing partner: no attractor (M1).

Question B (the stiffness term gamma_L F(Pi)):
* `kernel_q0`: at q = 0 the screened response m/(1 - m + q^2 m/2) is the law's m/(1 - m).
* `pole_iff`: the pole sits at q^2 = 2 - 2/m.
* `lam_par`, `lam_perp`: with m = 1/(1+x)^2 (along the host field) or 1/(1+x) (across), m/(2(1 - m)) equals
  1/(2 x (x + 2)) or 1/(2 x): SSG1's screening lengths in units of L*.
-/

namespace SKY1

open Real

theorem held_energy_pos (mu2 K Q : ℝ) (hmu : 0 < mu2) (hK : 0 < K) (hQ : 1 < Q) :
    0 < mu2 * (Q ^ 2 - 1) / (2 * K) := by
  apply div_pos _ (by linarith)
  apply mul_pos hmu
  nlinarith

theorem W_legendre_nonneg (u : ℝ) (hu : 0 ≤ u) : 0 ≤ Real.log (1 + u) - u / (1 + u) := by
  have h1 : (0 : ℝ) < 1 + u := by linarith
  have h := Real.one_sub_inv_le_log_of_pos h1
  have e : 1 - (1 + u)⁻¹ = u / (1 + u) := by field_simp; ring
  rw [e] at h
  linarith

/-- the spherical P flux r^2 K P = h / (1 + g / a0), h = r^2 g (= G M_dyn), grows when h grows and g falls -/
theorem flux_increasing (a0 h1 h2 g1 g2 : ℝ) (ha : 0 < a0) (hh1 : 0 < h1) (hh : h1 ≤ h2)
    (hg2 : 0 < g2) (hg : g2 < g1) : h1 / (1 + g1 / a0) < h2 / (1 + g2 / a0) := by
  have d1 : 0 < 1 + g1 / a0 := by have := div_pos (lt_trans hg2 hg) ha; linarith
  have d2 : 0 < 1 + g2 / a0 := by have := div_pos hg2 ha; linarith
  rw [div_lt_div_iff₀ d1 d2]
  have hlt : g2 / a0 < g1 / a0 := div_lt_div_of_pos_right hg ha
  nlinarith

theorem reflection_only_at_one (Q : ℝ) (hQ2 : Q ≠ 2) : Q / (Q - 2) = -1 ↔ Q = 1 := by
  have h : Q - 2 ≠ 0 := sub_ne_zero.mpr hQ2
  constructor
  · intro e; field_simp at e; linarith
  · intro e; subst e; norm_num

theorem dust_frozen (chi : ℝ → ℝ) (hd : Differentiable ℝ (deriv chi))
    (h : ∀ t, deriv (deriv chi) t = 0) (t s : ℝ) : deriv chi t = deriv chi s :=
  is_const_of_deriv_eq_zero hd h t s

theorem fallen_dispersion_zero (c om : ℝ) (hc : 0 < c) : -om ^ 2 * c = 0 ↔ om = 0 := by
  constructor
  · intro e
    have : om ^ 2 = 0 := by
      have := mul_eq_zero.mp (show (-om ^ 2) * c = 0 from e)
      rcases this with h | h
      · linarith
      · linarith
    exact pow_eq_zero_iff (by norm_num) |>.mp this
  · intro e; subst e; ring

theorem roots_conjugate (a b c : ℝ) (z : ℂ) (h : (a : ℂ) * z ^ 2 + b * z + c = 0) :
    (a : ℂ) * (starRingEnd ℂ z) ^ 2 + b * (starRingEnd ℂ z) + c = 0 := by
  have := congrArg (starRingEnd ℂ) h
  simpa [map_add, map_mul, map_pow, Complex.conj_ofReal] using this

theorem kernel_q0 (m : ℝ) : m / (1 - m + 0 ^ 2 * m / 2) = m / (1 - m) := by ring_nf

theorem pole_iff (m q2 : ℝ) (hm : m ≠ 0) : 1 - m + q2 * m / 2 = 0 ↔ q2 = 2 - 2 / m := by
  constructor
  · intro e; field_simp; linarith
  · intro e; subst e; field_simp; ring

theorem lam_par (x : ℝ) (hx : 0 < x) :
    (1 / (1 + x) ^ 2) / (2 * (1 - 1 / (1 + x) ^ 2)) = 1 / (2 * x * (x + 2)) := by
  have h1 : (1 + x) ≠ 0 := by linarith
  have h2 : x + 2 ≠ 0 := by linarith
  have h3 : x ≠ 0 := ne_of_gt hx
  have key : 1 - 1 / (1 + x) ^ 2 = x * (x + 2) / (1 + x) ^ 2 := by field_simp; ring
  rw [key]
  have h4 : x * (x + 2) ≠ 0 := mul_ne_zero h3 h2
  field_simp

theorem lam_perp (x : ℝ) (hx : 0 < x) :
    (1 / (1 + x)) / (2 * (1 - 1 / (1 + x))) = 1 / (2 * x) := by
  have h1 : (1 + x) ≠ 0 := by linarith
  have h3 : x ≠ 0 := ne_of_gt hx
  have key : 1 - 1 / (1 + x) = x / (1 + x) := by field_simp; ring
  rw [key]
  field_simp

end SKY1
