import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

/-!
# BHS1.Stealth — form B's static black hole: Schwarzschild-de Sitter with the clock on Painleve time

Lane BHS1 (closure_2026_12_10/BHS1_black_hole_solution). Carl's decision (2026-12-10). Information only.
The reduced Euler-Lagrange equations are derived by sympy (`bhs1_derive.py`); this file certifies their algebra:
* `f_hasDeriv`, `hamiltonian`: f = 1 - 2M/r - Lambda r^2/3 satisfies r f' + f - 1 + Lambda r^2 = 0, the polynomial
  content of both reduced metric equations (EL_A and EL_B with e^{2A} = f = e^{-2B}).
* `pg_norm`, `one_sub_f_nonneg`: the Painleve clock h' = sqrt(1 - f)/f has Q^2 = 1/f - f h'^2 = 1 exactly
  (q = 1), and it exists for every r > 0 when M, Lambda >= 0.
* `ut_ne_zero`: u.chi = -q/Q is never 0 for q != 0, Q > 0 finite: no universal horizon at finite Q.
* `lawJ_deriv_zero`: the law's J(x) = x - log(1 + x) has J'(0) = 0, which kills the only stealth residual (prop. to J'(0)).
* `k1_identity`, `k1_universal_horizon`: K1 closed form (BBM shape) obeys (u.chi)^2 - e = (s.chi)^2, u.chi = 0 iff r = r0/2.
-/

namespace BHS1

noncomputable def f (M L r : ℝ) : ℝ := 1 - 2 * M / r - L * r ^ 2 / 3
noncomputable def fp (M L r : ℝ) : ℝ := 2 * M / r ^ 2 - 2 * L * r / 3

theorem f_hasDeriv (M L r : ℝ) (hr : r ≠ 0) : HasDerivAt (f M L) (fp M L r) r := by
  have h1 : HasDerivAt (fun y : ℝ => y⁻¹) (-(r ^ 2)⁻¹) r := hasDerivAt_inv hr
  have h2 : HasDerivAt (fun y : ℝ => y ^ 2) (↑(2:ℕ) * r ^ (2 - 1)) r := hasDerivAt_pow 2 r
  have h := ((hasDerivAt_const r (1:ℝ)).sub (h1.const_mul (2 * M))).sub ((h2.const_mul L).div_const 3)
  have e : f M L = fun y => 1 - 2 * M * y⁻¹ - L * y ^ 2 / 3 := by
    funext y; simp [f, div_eq_mul_inv]
  rw [e]
  refine h.congr_deriv ?_
  simp only [fp]; push_cast; field_simp; ring

/-- the reduced metric equations' polynomial content (Hamiltonian constraint and rr equation) -/
theorem hamiltonian (M L r : ℝ) (hr : r ≠ 0) : r * fp M L r + f M L r - 1 + L * r ^ 2 = 0 := by
  unfold f fp; field_simp; ring

theorem one_sub_f_nonneg (M L r : ℝ) (hM : 0 ≤ M) (hL : 0 ≤ L) (hr : 0 < r) : 0 ≤ 1 - f M L r := by
  unfold f
  have : 0 ≤ 2 * M / r := by positivity
  have : 0 ≤ L * r ^ 2 / 3 := by positivity
  linarith

/-- Painleve normalisation: Q^2 = q^2/f - f h'^2 with q = 1, h' = sqrt(1 - f)/f -/
theorem pg_norm (F : ℝ) (hF : F ≠ 0) (h1 : 0 ≤ 1 - F) : 1 / F - F * (Real.sqrt (1 - F) / F) ^ 2 = 1 := by
  rw [div_pow, Real.sq_sqrt h1]; field_simp; ring

theorem ut_ne_zero (q Q : ℝ) (hq : q ≠ 0) (hQ : 0 < Q) : -q / Q ≠ 0 := by
  have : Q ≠ 0 := ne_of_gt hQ
  intro h; apply hq; field_simp at h; linarith

/-- the law's J'(x) = x/(1 + x): the Legendre conjugate P vanishes iff the clock does not accelerate -/
theorem lawJ_deriv (x : ℝ) (hx : 0 < 1 + x) :
    HasDerivAt (fun y : ℝ => y - Real.log (1 + y)) (x / (1 + x)) x := by
  have h1 : HasDerivAt (fun y : ℝ => 1 + y) 1 x := (hasDerivAt_id x).const_add 1
  have h2 := h1.log (ne_of_gt hx)
  have h := (hasDerivAt_id' x).sub h2
  have hx0 : (1:ℝ) + x ≠ 0 := ne_of_gt hx
  refine h.congr_deriv ?_
  field_simp; ring

theorem lawJ_deriv_zero : HasDerivAt (fun x : ℝ => x - Real.log (1 + x)) 0 0 := by
  have h := lawJ_deriv 0 (by norm_num)
  simpa using h

theorem k1_identity (r r0 ru : ℝ) (hr : r ≠ 0) :
    (-(1 - r0 / (2 * r))) ^ 2 - (1 - r0 / r - ru * (ru + r0) / r ^ 2) - ((r0 / 2 + ru) / r) ^ 2 = 0 := by
  field_simp; ring

theorem k1_universal_horizon (r r0 : ℝ) (hr : r ≠ 0) : -(1 - r0 / (2 * r)) = 0 ↔ r = r0 / 2 := by
  constructor
  · intro h; field_simp at h; linarith
  · intro h; subst h
    by_cases h0 : r0 = 0
    · simp [h0] at hr
    · field_simp; ring

end BHS1
