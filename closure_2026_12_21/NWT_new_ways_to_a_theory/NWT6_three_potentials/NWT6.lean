import Mathlib
/-! NWT6: logical core of the three-potential lane. Fx, Fy, Fz are the first derivatives of F at a uniform state a, b (parallel fields);
the entries of the transverse Hessian are exactly Fx, Fz, Fy (nwt6_algebra.py). Lean certifies conclusions from premises, not the premises. -/
namespace NWT6

/-- The response across the field equals nu for every member, once the round-body equations hold. -/
theorem transverse_response (Fx Fy Fz a b nu : ℝ) (ha : a ≠ 0) (hD : Fy ≠ 0)
    (hchi : Fz * a + Fy * b = 0) (hphi : Fx * a + Fz * b = nu * a) : Fx - Fz ^ 2 / Fy = nu := by
  have hb : b = -(Fz * a) / Fy := by field_simp; linarith
  rw [hb] at hphi
  have h2 : (Fx - Fz ^ 2 / Fy) * a = nu * a := by rw [← hphi]; field_simp; ring
  exact mul_right_cancel₀ ha h2

/-- No member responds equally in all directions: the ends nu and nu + lam (lam = y nu' < 0) differ. -/
theorem no_isotropic_member (T : ℝ → ℝ) (nu lam : ℝ) (h0 : T 0 = nu) (h1 : T 1 = nu + lam) (hl : lam < 0) :
    ¬ ∃ c, ∀ s, T s = c := by
  rintro ⟨c, hc⟩; have := hc 0; have := hc 1; linarith

/-- The criteria's law leaves an extra pull g/(1+g) in units of a0. -/
theorem extra_pull (g y : ℝ) (hg : 0 < g) (h : g ^ 2 = (1 + g) * y) : g - y = g / (1 + g) := by
  have h1 : (1 + g) ≠ 0 := by linarith
  field_simp; nlinarith

/-- At a planet (g at least 1e5 a0) that extra pull is more than ten thousand times the Saturn line, canonical a0. -/
theorem saturn_fails (g y : ℝ) (hg : 100000 ≤ g) (h : g ^ 2 = (1 + g) * y) :
    10000 * (6.9e-15 : ℝ) < 9.3603e-11 * (g - y) := by
  rw [extra_pull g y (by linarith) h]
  have h1 : (0 : ℝ) < 1 + g := by linarith
  have h2 : (0.9 : ℝ) ≤ g / (1 + g) := by rw [le_div_iff₀ h1]; linarith
  nlinarith

/-- The gradient form of (phi, psi, chi) takes both signs for every member. -/
theorem gradient_form_indefinite (p u w : ℝ) :
    ∃ x1 x2 x3 z1 z2 z3 : ℝ, 0 < 2 * x1 * x2 + p * x2 ^ 2 + 2 * u * x2 * x3 + w * x3 ^ 2 ∧
      2 * z1 * z2 + p * z2 ^ 2 + 2 * u * z2 * z3 + w * z3 ^ 2 < 0 :=
  ⟨(1 - p) / 2, 1, 0, (-1 - p) / 2, 1, 0, by ring_nf; norm_num, by ring_nf; norm_num⟩

/-- With sigma = +1 the subclass stays attractive at every angle. -/
theorem subclass_attractive (nu lam k s : ℝ) (h0 : 0 ≤ s) (h1 : s ≤ 1) (hn : 0 < nu) (hp : 0 < nu + lam) (hk : 0 ≤ k) :
    0 < nu + lam * s + k * (s * (1 - s)) := by
  have : 0 ≤ k * (s * (1 - s)) := mul_nonneg hk (mul_nonneg h0 (by linarith))
  rcases eq_or_lt_of_le h1 with h | h
  · subst h; linarith
  · nlinarith [mul_pos hn (by linarith : 0 < 1 - s), mul_nonneg h0 hp.le]

end NWT6
#print axioms NWT6.transverse_response
#print axioms NWT6.no_isotropic_member
#print axioms NWT6.extra_pull
#print axioms NWT6.saturn_fails
#print axioms NWT6.gradient_form_indefinite
#print axioms NWT6.subclass_attractive
