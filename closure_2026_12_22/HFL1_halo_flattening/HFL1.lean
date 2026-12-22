/-
HFL1: how flat can the extra density made by a body be, seen from outside the body? Quasi-linear form of the law.

DEFINITIONS (choices, not results)
  Phi   = -(K/r) (1 + (Q/r^2) P2(cos t)),  K = G M        Newton's potential outside the body, quadrupole only
  gr, gt                                                  its radial and polar pull (proved below to be its derivatives)
  lny   = ln( sqrt(gr^2 + gt^2) / a0 )
  N, n, n1 : functions of ln y; N = nu, n = d ln nu / d ln y, n1 = d n / d ln y
  rhoX  = (1/(4 pi G)) div[ (nu - 1) grad Phi ]           axisymmetric divergence, with real derivatives in r and t
  coef  = (3 Q/r^2) (2 + n + n1/n)                        coefficient of P2 in the density relative to the round part
Q > 0 means elongated along the axis t = 0; a body flattened along that axis has Q < 0.
NOT CERTIFIED: that nature follows the law; anything beyond first order in Q; anything inside the light;
the non-linear field equation; the step from the density to the lensing signal in projection.
-/
import Mathlib

open Real

namespace HFL1

/-! ## T1: the expansion -/

noncomputable def P2 (c : ℝ) : ℝ := (3 * c ^ 2 - 1) / 2
noncomputable def Phi (K Q r t : ℝ) : ℝ := -(K / r) * (1 + Q / r ^ 2 * P2 (cos t))
noncomputable def gr (K Q r t : ℝ) : ℝ := K / r ^ 2 + 3 * K * Q * P2 (cos t) / r ^ 4
noncomputable def gt (K Q r t : ℝ) : ℝ := 3 * K * Q * (cos t * sin t) / r ^ 4
noncomputable def lny (a0 K Q r t : ℝ) : ℝ := log (√(gr K Q r t ^ 2 + gt K Q r t ^ 2) / a0)

/-- The extra density, `(1/(4 pi G)) div[(nu - 1) grad Phi]`, in spherical coordinates. -/
noncomputable def rhoX (N : ℝ → ℝ) (G a0 K Q r t : ℝ) : ℝ :=
  1 / (4 * π * G) *
    (1 / r ^ 2 * deriv (fun s => s ^ 2 * ((N (lny a0 K Q s t) - 1) * gr K Q s t)) r
      + 1 / (r * sin t) * deriv (fun u => sin u * ((N (lny a0 K Q r u) - 1) * gt K Q r u)) t)

noncomputable def coef (Q r n n1 : ℝ) : ℝ := 3 * Q / r ^ 2 * (2 + n + n1 / n)

theorem hasDerivAt_P2cos (t : ℝ) : HasDerivAt (fun u => P2 (cos u)) (-3 * (cos t * sin t)) t := by
  unfold P2
  have h := ((((hasDerivAt_cos t).pow 2).const_mul 3).sub_const 1).div_const 2
  refine h.congr_deriv ?_
  simp; ring

/-- `gr` is the radial derivative of `Phi`. -/
theorem gr_is_deriv (K Q r t : ℝ) (hr : r ≠ 0) : HasDerivAt (fun s => Phi K Q s t) (gr K Q r t) r := by
  unfold Phi gr
  have h1 := ((hasDerivAt_const r K).div (hasDerivAt_id r) hr).neg
  have h2 := (((hasDerivAt_const r Q).div (hasDerivAt_pow 2 r) (pow_ne_zero 2 hr)).mul_const
    (P2 (cos t))).const_add 1
  refine (h1.mul h2).congr_deriv ?_
  simp; field_simp; ring

/-- `gt` is the polar derivative of `Phi` divided by `r`. -/
theorem gt_is_deriv (K Q r t : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun u => Phi K Q r u) (r * gt K Q r t) t := by
  unfold Phi gt
  have h := (((hasDerivAt_P2cos t).const_mul (Q / r ^ 2)).const_add 1).const_mul (-(K / r))
  refine h.congr_deriv ?_
  field_simp

theorem gr_r (K Q r t : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun s => gr K Q s t) (-2 * K / r ^ 3 - 12 * K * Q * P2 (cos t) / r ^ 5) r := by
  unfold gr
  have h := ((hasDerivAt_const r K).div (hasDerivAt_pow 2 r) (pow_ne_zero 2 hr)).add
    ((hasDerivAt_const r (3 * K * Q * P2 (cos t))).div (hasDerivAt_pow 4 r) (pow_ne_zero 4 hr))
  refine h.congr_deriv ?_
  simp; field_simp; ring

theorem gt_r (K Q r t : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun s => gt K Q s t) (-12 * K * Q * (cos t * sin t) / r ^ 5) r := by
  unfold gt
  have h := (hasDerivAt_const r (3 * K * Q * (cos t * sin t))).div (hasDerivAt_pow 4 r) (pow_ne_zero 4 hr)
  refine h.congr_deriv ?_
  simp; field_simp; ring

theorem gr_t (K Q r t : ℝ) :
    HasDerivAt (fun u => gr K Q r u) (3 * K * Q * (-3 * (cos t * sin t)) / r ^ 4) t := by
  unfold gr
  exact (((hasDerivAt_P2cos t).const_mul (3 * K * Q)).div_const (r ^ 4)).const_add (K / r ^ 2)

theorem gt_t (K Q r t : ℝ) :
    HasDerivAt (fun u => gt K Q r u) (3 * K * Q * (cos t ^ 2 - sin t ^ 2) / r ^ 4) t := by
  unfold gt
  have h := (((hasDerivAt_cos t).mul (hasDerivAt_sin t)).const_mul (3 * K * Q)).div_const (r ^ 4)
  refine h.congr_deriv ?_
  ring

/-- Chain rule for `ln y` along any curve on which both pulls are differentiable. -/
theorem lny_chain (a0 : ℝ) (ha : 0 < a0) (f g : ℝ → ℝ) (f' g' x : ℝ) (hf : HasDerivAt f f' x)
    (hg : HasDerivAt g g' x) (hX : 0 < f x ^ 2 + g x ^ 2) :
    HasDerivAt (fun s => log (√(f s ^ 2 + g s ^ 2) / a0)) ((f x * f' + g x * g') / (f x ^ 2 + g x ^ 2)) x := by
  have h0 : HasDerivAt (fun s => f s ^ 2 + g s ^ 2) (2 * (f x * f' + g x * g')) x := by
    refine ((hf.pow 2).add (hg.pow 2)).congr_deriv ?_
    simp; ring
  have hs := sqrt_pos.mpr hX
  have h := ((h0.sqrt hX.ne').div_const a0).log (div_pos hs ha).ne'
  refine h.congr_deriv ?_
  have e := sq_sqrt hX.le
  field_simp
  rw [e]

/-- Exact, any `Q`: outside the body the extra density is `grad nu . grad Phi / (4 pi G)`; the part with `nu - 1` drops out
because Newton's own field has no divergence there. -/
theorem rhoX_closed (N n : ℝ → ℝ) (hN : ∀ x, HasDerivAt N (N x * n x) x) (G a0 K Q r t : ℝ) (ha : 0 < a0)
    (hr : 0 < r) (ht : sin t ≠ 0) (hX : 0 < gr K Q r t ^ 2 + gt K Q r t ^ 2) :
    rhoX N G a0 K Q r t = 1 / (4 * π * G) * (N (lny a0 K Q r t) * n (lny a0 K Q r t) *
      ((gr K Q r t * (gr K Q r t * (-2 * K / r ^ 3 - 12 * K * Q * P2 (cos t) / r ^ 5)
          + gt K Q r t * (-12 * K * Q * (cos t * sin t) / r ^ 5))
        + gt K Q r t * (gr K Q r t * (3 * K * Q * (-3 * (cos t * sin t)) / r ^ 4)
          + gt K Q r t * (3 * K * Q * (cos t ^ 2 - sin t ^ 2) / r ^ 4)) / r)
        / (gr K Q r t ^ 2 + gt K Q r t ^ 2))) := by
  have hr0 := hr.ne'
  have a1 : HasDerivAt (fun s => lny a0 K Q s t) _ r := lny_chain a0 ha _ _ _ _ r (gr_r K Q r t hr0) (gt_r K Q r t hr0) hX
  have a2 : HasDerivAt (fun u => lny a0 K Q r u) _ t := lny_chain a0 ha _ _ _ _ t (gr_t K Q r t) (gt_t K Q r t) hX
  have b1 := ((hN (lny a0 K Q r t)).comp r a1).sub_const 1
  have b2 := ((hN (lny a0 K Q r t)).comp t a2).sub_const 1
  have c1 := (hasDerivAt_pow 2 r).mul (b1.mul (gr_r K Q r t hr0))
  have c2 := (hasDerivAt_sin t).mul (b2.mul (gt_t K Q r t))
  have d1 : deriv (fun s => s ^ 2 * ((N (lny a0 K Q s t) - 1) * gr K Q s t)) r =
      2 * r * ((N (lny a0 K Q r t) - 1) * gr K Q r t) + r ^ 2 * (N (lny a0 K Q r t) * n (lny a0 K Q r t) *
        ((gr K Q r t * (-2 * K / r ^ 3 - 12 * K * Q * P2 (cos t) / r ^ 5)
          + gt K Q r t * (-12 * K * Q * (cos t * sin t) / r ^ 5)) / (gr K Q r t ^ 2 + gt K Q r t ^ 2)) * gr K Q r t
        + (N (lny a0 K Q r t) - 1) * (-2 * K / r ^ 3 - 12 * K * Q * P2 (cos t) / r ^ 5)) := by
    refine c1.deriv.trans ?_
    simp only [Pi.mul_apply, Function.comp]
    norm_num
  have d2 : deriv (fun u => sin u * ((N (lny a0 K Q r u) - 1) * gt K Q r u)) t =
      cos t * ((N (lny a0 K Q r t) - 1) * gt K Q r t) + sin t * (N (lny a0 K Q r t) * n (lny a0 K Q r t) *
        ((gr K Q r t * (3 * K * Q * (-3 * (cos t * sin t)) / r ^ 4)
          + gt K Q r t * (3 * K * Q * (cos t ^ 2 - sin t ^ 2) / r ^ 4)) / (gr K Q r t ^ 2 + gt K Q r t ^ 2)) * gt K Q r t
        + (N (lny a0 K Q r t) - 1) * (3 * K * Q * (cos t ^ 2 - sin t ^ 2) / r ^ 4)) := by
    refine c2.deriv.trans ?_
    simp only [Pi.mul_apply, Function.comp]
  unfold rhoX
  rw [d1, d2]
  clear d1 d2 c1 c2 b1 b2 a1 a2
  have key : (1 / r ^ 2) * (2 * r * gr K Q r t + r ^ 2 * (-2 * K / r ^ 3 - 12 * K * Q * P2 (cos t) / r ^ 5))
      + 1 / (r * sin t) * (cos t * gt K Q r t + sin t * (3 * K * Q * (cos t ^ 2 - sin t ^ 2) / r ^ 4)) = 0 := by
    unfold gr gt P2
    field_simp
    have := sin_sq_add_cos_sq t
    have e : sin t ^ 2 = 1 - cos t ^ 2 := by linarith
    ring_nf
    try rw [e]
    try ring
  generalize gr K Q r t = A at *
  generalize gt K Q r t = B at *
  generalize N (lny a0 K Q r t) = V at *
  generalize n (lny a0 K Q r t) = W at *
  generalize (-2 * K / r ^ 3 - 12 * K * Q * P2 (cos t) / r ^ 5) = A1 at *
  generalize (-12 * K * Q * (cos t * sin t) / r ^ 5) = B1 at *
  generalize (3 * K * Q * (-3 * (cos t * sin t)) / r ^ 4) = A2 at *
  generalize (3 * K * Q * (cos t ^ 2 - sin t ^ 2) / r ^ 4) = B2 at *
  have hX' := hX.ne'
  have r1 : (1 / r ^ 2) * r ^ 2 = 1 := by field_simp
  have r2 : (1 / (r * sin t)) * sin t = 1 / r := by field_simp
  linear_combination (1 / (4 * π * G)) * (V - 1) * key
    + (1 / (4 * π * G)) * (V * W * ((A * A1 + B * B1) / (A ^ 2 + B ^ 2)) * A) * r1
    + (1 / (4 * π * G)) * (V * W * ((A * A2 + B * B2) / (A ^ 2 + B ^ 2)) * B) * r2

/-- Round part: `rho0 = - nu n M / (2 pi r^3)` (`K = G M`), positive because `n < 0`. -/
theorem T1_round (N n : ℝ → ℝ) (hN : ∀ x, HasDerivAt N (N x * n x) x) (G a0 M r t : ℝ) (ha : 0 < a0)
    (hG : 0 < G) (hM : 0 < M) (hr : 0 < r) (ht : sin t ≠ 0) :
    rhoX N G a0 (G * M) 0 r t
      = -(N (log (G * M / (a0 * r ^ 2))) * n (log (G * M / (a0 * r ^ 2)))) * M / (2 * π * r ^ 3) := by
  have hK : 0 < G * M := mul_pos hG hM
  have e1 : gr (G * M) 0 r t = G * M / r ^ 2 := by unfold gr; simp
  have e2 : gt (G * M) 0 r t = 0 := by unfold gt; simp
  have hX : 0 < gr (G * M) 0 r t ^ 2 + gt (G * M) 0 r t ^ 2 := by rw [e1, e2]; positivity
  have ey : lny a0 (G * M) 0 r t = log (G * M / (a0 * r ^ 2)) := by
    unfold lny
    rw [e1, e2]
    congr 1
    rw [show (G * M / r ^ 2) ^ 2 + (0 : ℝ) ^ 2 = (G * M / r ^ 2) ^ 2 by ring, sqrt_sq (by positivity)]
    field_simp
  rw [rhoX_closed N n hN G a0 (G * M) 0 r t ha hr ht hX, ey, e1, e2]
  have := pi_pos
  field_simp
  ring

/-- **T1.** For every twice differentiable kernel, at every point outside the body and off the axis, the derivative of the
extra density with respect to the body's quadrupole `Q`, at `Q = 0`, is the round density times
`(3/r^2)(2 + n + n1/n) P2(cos t)`, everything taken at the round body's `y0 = K/(a0 r^2)`. -/
theorem T1_expansion (N n n1 : ℝ → ℝ) (hN : ∀ x, HasDerivAt N (N x * n x) x) (hn : ∀ x, HasDerivAt n (n1 x) x)
    (G a0 K r t : ℝ) (ha : 0 < a0) (hK : 0 < K) (hr : 0 < r) (ht : sin t ≠ 0)
    (h0 : n (lny a0 K 0 r t) ≠ 0) :
    HasDerivAt (fun Q => rhoX N G a0 K Q r t)
      (rhoX N G a0 K 0 r t * (coef 1 r (n (lny a0 K 0 r t)) (n1 (lny a0 K 0 r t)) * P2 (cos t))) 0 := by
  have hr0 := hr.ne'
  have dgr : HasDerivAt (fun Q => gr K Q r t) (3 * K * P2 (cos t) / r ^ 4) 0 := by
    unfold gr
    have h := ((((hasDerivAt_id (0:ℝ)).const_mul (3 * K)).mul_const (P2 (cos t))).div_const (r ^ 4)).const_add (K / r ^ 2)
    refine h.congr_deriv ?_
    ring
  have dgt : HasDerivAt (fun Q => gt K Q r t) (3 * K * (cos t * sin t) / r ^ 4) 0 := by
    unfold gt
    have h := (((hasDerivAt_id (0:ℝ)).const_mul (3 * K)).mul_const (cos t * sin t)).div_const (r ^ 4)
    refine h.congr_deriv ?_
    ring
  have e1 : gr K 0 r t = K / r ^ 2 := by unfold gr; simp
  have e2 : gt K 0 r t = 0 := by unfold gt; simp
  have hX : 0 < gr K 0 r t ^ 2 + gt K 0 r t ^ 2 := by rw [e1, e2]; positivity
  have dX := (dgr.pow 2).add (dgt.pow 2)
  have ev : ∀ᶠ Q in nhds (0:ℝ), 0 < gr K Q r t ^ 2 + gt K Q r t ^ 2 :=
    dX.continuousAt.eventually (lt_mem_nhds hX)
  have dy : HasDerivAt (fun Q => lny a0 K Q r t) _ 0 := lny_chain a0 ha _ _ _ _ 0 dgr dgt hX
  have dN := (hN (lny a0 K 0 r t)).comp 0 dy
  have dn := (hn (lny a0 K 0 r t)).comp 0 dy
  have lin : ∀ c d : ℝ, HasDerivAt (fun Q : ℝ => c + Q * d) d 0 := by
    intro c d
    simpa using ((hasDerivAt_id (0:ℝ)).mul_const d).const_add c
  have l1 := lin (-2 * K / r ^ 3) (-12 * K * P2 (cos t) / r ^ 5)
  have l2 := lin 0 (-12 * K * (cos t * sin t) / r ^ 5)
  have l3 := lin 0 (3 * K * (-3 * (cos t * sin t)) / r ^ 4)
  have l4 := lin 0 (3 * K * (cos t ^ 2 - sin t ^ 2) / r ^ 4)
  have dH := (dgr.mul ((dgr.mul l1).add (dgt.mul l2))).add ((dgt.mul ((dgr.mul l3).add (dgt.mul l4))).div_const r)
  have dF := ((dN.mul dn).mul (dH.div dX hX.ne')).const_mul (1 / (4 * π * G))
  have cl0 := rhoX_closed N n hN G a0 K 0 r t ha hr ht hX
  have main := dF.congr_of_eventuallyEq (f₁ := fun Q => rhoX N G a0 K Q r t) (by
    filter_upwards [ev] with Q hQ
    rw [rhoX_closed N n hN G a0 K Q r t ha hr ht hQ]
    simp only [Pi.mul_apply, Pi.add_apply, Pi.div_apply, Pi.pow_apply, Function.comp]
    congr 3
    ring)
  refine main.congr_deriv ?_
  rw [cl0]
  simp only [Pi.mul_apply, Pi.add_apply, Pi.div_apply, Pi.pow_apply, Function.comp, e1, e2]
  unfold coef
  generalize n1 (lny a0 K 0 r t) = W1 at *
  generalize n (lny a0 K 0 r t) = W at *
  generalize N (lny a0 K 0 r t) = V at *
  generalize P2 (cos t) = P at *
  have hK0 := hK.ne'
  generalize 1 / (4 * π * G) = C
  simp
  field_simp
  ring

/-! ## T2, T3, T6: the bound -/

/-- **T2.** Slope negative and its size not growing with `y`: never more than `6 Q/r^2`.
(`-1/2 <= n` is not needed.) -/
theorem T2_bound (Q r n n1 : ℝ) (hQ : 0 ≤ Q) (hr : 0 < r) (hn : n < 0) (h1 : n1 / n ≤ 0) :
    coef Q r n n1 ≤ 6 * Q / r ^ 2 := by
  unfold coef
  have hp : 0 ≤ Q / r ^ 2 := by positivity
  have e1 : 3 * Q / r ^ 2 * (2 + n + n1 / n) = Q / r ^ 2 * (3 * (2 + n + n1 / n)) := by ring
  have e2 : 6 * Q / r ^ 2 = Q / r ^ 2 * 6 := by ring
  rw [e1, e2]
  exact mul_le_mul_of_nonneg_left (by linarith) hp

/-- **T2, strict**, as soon as the body has a quadrupole at all. -/
theorem T2_strict (Q r n n1 : ℝ) (hQ : 0 < Q) (hr : 0 < r) (hn : n < 0) (h1 : n1 / n ≤ 0) :
    coef Q r n n1 < 6 * Q / r ^ 2 := by
  unfold coef
  have hp : 0 < Q / r ^ 2 := by positivity
  have e1 : 3 * Q / r ^ 2 * (2 + n + n1 / n) = Q / r ^ 2 * (3 * (2 + n + n1 / n)) := by ring
  have e2 : 6 * Q / r ^ 2 = Q / r ^ 2 * 6 := by ring
  rw [e1, e2]
  exact mul_lt_mul_of_pos_left (by linarith) hp

/-- The same for a body flattened along the axis (`Q <= 0`): at least `6 Q/r^2`, so never more than `6 |Q|/r^2` in the
sense of the light. -/
theorem T2_oblate (Q r n n1 : ℝ) (hQ : Q ≤ 0) (hr : 0 < r) (hn : n < 0) (h1 : n1 / n ≤ 0) :
    6 * Q / r ^ 2 ≤ coef Q r n n1 := by
  have h := T2_bound (-Q) r n n1 (by linarith) hr hn h1
  have e1 : coef (-Q) r n n1 = -coef Q r n n1 := by unfold coef; ring
  have e2 : 6 * -Q / r ^ 2 = -(6 * Q / r ^ 2) := by ring
  rw [e1, e2] at h
  linarith

/-- The number 6 cannot be lowered without knowing more about the kernel. -/
theorem T2_six_is_sharp (b : ℝ) (hb : b < 6) :
    ∃ n : ℝ, -1 / 2 ≤ n ∧ n < 0 ∧ b * 1 / 1 ^ 2 < coef 1 1 n 0 := by
  refine ⟨max (-1 / 2) ((b - 6) / 6), le_max_left _ _, max_lt (by norm_num) (by linarith), ?_⟩
  have h := le_max_right (-1 / 2 : ℝ) ((b - 6) / 6)
  unfold coef
  generalize max (-1 / 2 : ℝ) ((b - 6) / 6) = m at *
  rw [zero_div]
  linarith

/-- The hypotheses of T2 do NOT bound the size from below: a slope that dies fast with `y` can turn the sign over
(the extra density then points across the body, not along it). -/
theorem T2_one_sided : coef 1 1 (-1 / 2) 5 < -(6 * 1 / 1 ^ 2) := by unfold coef; norm_num

/-- **T3.** Weak field: `n = -1/2`, `n1 = 0` gives exactly `4.5 Q/r^2`. -/
theorem T3_weak (Q r : ℝ) : coef Q r (-1 / 2) 0 = 9 / 2 * Q / r ^ 2 := by unfold coef; ring

/-- **T6.** `Q = m2 (1 - q^2)/3`: the coefficient is below `2 m2/r^2` for every kernel slope allowed in T2; `a0` and the
mass do not appear. -/
theorem T6_plain (m2 q r n n1 : ℝ) (hm : 0 < m2) (hq0 : 0 < q) (hq1 : q < 1) (hr : 0 < r) (hn : n < 0)
    (h1 : n1 / n ≤ 0) : coef (m2 * (1 - q ^ 2) / 3) r n n1 < 2 * m2 / r ^ 2 := by
  have hq2 : 0 < 1 - q ^ 2 := by nlinarith
  refine (T2_strict _ r n n1 (by positivity) hr hn h1).trans ?_
  apply div_lt_div_of_pos_right _ (by positivity)
  nlinarith [mul_pos hm (pow_pos hq0 2)]

/-! ## T4: the kernel used in this lane -/

noncomputable def sK (y : ℝ) : ℝ := √(1 / 4 + 1 / y)
noncomputable def nuK (y : ℝ) : ℝ := 1 / 2 + sK y
noncomputable def nK (y : ℝ) : ℝ := -1 / 2 + 1 / (4 * sK y)
noncomputable def n1K (y : ℝ) : ℝ := (sK y ^ 2 - 1 / 4) / (8 * sK y ^ 3)

theorem sK_gt (y : ℝ) (hy : 0 < y) : 1 / 2 < sK y := by
  unfold sK
  have : 0 < 1 / y := by positivity
  exact lt_sqrt_of_sq_lt (by linarith)

theorem sK_sq (y : ℝ) (hy : 0 < y) : sK y ^ 2 = 1 / 4 + 1 / y := by
  unfold sK; exact sq_sqrt (by positivity)

theorem sK_deriv (x : ℝ) :
    HasDerivAt (fun u => sK (exp u)) (-(sK (exp x) ^ 2 - 1 / 4) / (2 * sK (exp x))) x := by
  have hy := exp_pos x
  have hs := sK_sq _ hy
  have h := (((hasDerivAt_const x (1:ℝ)).div (hasDerivAt_exp x) hy.ne').const_add (1 / 4)).sqrt
    (show (1:ℝ) / 4 + 1 / exp x ≠ 0 by positivity)
  have h' : HasDerivAt (fun u => sK (exp u)) _ x := h
  refine h'.congr_deriv ?_
  rw [hs]
  change _ / (2 * sK (exp x)) = _
  congr 1
  field_simp
  ring

/-- `nK` really is `d ln nu / d ln y`. -/
theorem T4_slope (x : ℝ) : HasDerivAt (fun u => nuK (exp u)) (nuK (exp x) * nK (exp x)) x := by
  have h := (sK_deriv x).const_add (1 / 2)
  have h' : HasDerivAt (fun u => nuK (exp u)) _ x := h
  refine h'.congr_deriv ?_
  have hs := sK_gt _ (exp_pos x)
  unfold nuK nK
  generalize sK (exp x) = s at *
  have : s ≠ 0 := by linarith
  field_simp
  ring

/-- `n1K` really is `d n / d ln y`. -/
theorem T4_slope2 (x : ℝ) : HasDerivAt (fun u => nK (exp u)) (n1K (exp x)) x := by
  have hs := sK_gt _ (exp_pos x)
  have hne : 4 * sK (exp x) ≠ 0 := by linarith
  have h := ((hasDerivAt_const x (1:ℝ)).div ((sK_deriv x).const_mul 4) hne).const_add (-1 / 2)
  have h' : HasDerivAt (fun u => nK (exp u)) _ x := h
  refine h'.congr_deriv ?_
  unfold n1K
  generalize sK (exp x) = s at *
  have : s ≠ 0 := by linarith
  field_simp
  ring

/-- **T4.** For every `y > 0`: `-1/2 < n < 0`, `n1 > 0`, `n1/n < 0`. -/
theorem T4_kernel (y : ℝ) (hy : 0 < y) : -1 / 2 < nK y ∧ nK y < 0 ∧ 0 < n1K y ∧ n1K y / nK y < 0 := by
  have hs := sK_gt y hy
  have a : 0 < 1 / (4 * sK y) := by apply one_div_pos.mpr; linarith
  have b : 1 / (4 * sK y) < 1 / 2 := one_div_lt_one_div_of_lt (by norm_num) (by linarith)
  have hn : nK y < 0 := by unfold nK; linarith
  have h1 : 0 < n1K y := by
    unfold n1K
    have : 0 < sK y := by linarith
    apply div_pos (by nlinarith) (by positivity)
  exact ⟨by unfold nK; linarith, hn, h1, div_neg_of_pos_of_neg h1 hn⟩

/-- Closed form for this kernel. -/
theorem T4_closed (Q r y : ℝ) (hy : 0 < y) :
    coef Q r (nK y) (n1K y) = Q / r ^ 2 * (9 / 2 - 3 * y / (2 * (y + 4))) := by
  have hs := sK_gt y hy
  have hq := sK_sq y hy
  have hs0 : sK y ≠ 0 := by linarith
  have e : 2 + nK y + n1K y / nK y = 3 / 2 - 1 / (8 * sK y ^ 2) := by
    unfold nK n1K
    generalize sK y = s at *
    have h3 : -1 / 2 + 1 / (4 * s) = -(s - 1 / 2) / (2 * s) := by field_simp; ring
    have h4 : s - 1 / 2 ≠ 0 := by linarith
    have h5 : (s ^ 2 - 1 / 4) / (8 * s ^ 3) / (-(s - 1 / 2) / (2 * s)) = -(s + 1 / 2) / (4 * s ^ 2) := by
      rw [div_div_eq_mul_div, div_eq_iff (by
        exact neg_ne_zero.mpr h4)]
      field_simp
      ring
    rw [h3, h5]
    field_simp
    ring
  unfold coef
  rw [e, hq]
  field_simp
  ring

/-- Sharper than T2 for this kernel: always between 3 and 4.5 times `Q/r^2`. -/
theorem T4_between (Q r y : ℝ) (hQ : 0 < Q) (hr : 0 < r) (hy : 0 < y) :
    3 * Q / r ^ 2 < coef Q r (nK y) (n1K y) ∧ coef Q r (nK y) (n1K y) < 9 / 2 * Q / r ^ 2 := by
  rw [T4_closed Q r y hy]
  have hp : 0 < Q / r ^ 2 := by positivity
  have a : 0 < 3 * y / (2 * (y + 4)) := by positivity
  have b : 3 * y / (2 * (y + 4)) < 3 / 2 := by
    rw [div_lt_div_iff₀ (by positivity) (by norm_num)]; linarith
  constructor
  · rw [show 3 * Q / r ^ 2 = Q / r ^ 2 * 3 by ring]
    exact mul_lt_mul_of_pos_left (by linarith) hp
  · rw [show 9 / 2 * Q / r ^ 2 = Q / r ^ 2 * (9 / 2) by ring]
    exact mul_lt_mul_of_pos_left (by linarith) hp

/-- T1 with this kernel put in: the first-order density for the lane's own law. -/
theorem T4_expansion (G a0 K r t : ℝ) (ha : 0 < a0) (hK : 0 < K) (hr : 0 < r) (ht : sin t ≠ 0) :
    HasDerivAt (fun Q => rhoX (fun x => nuK (exp x)) G a0 K Q r t)
      (rhoX (fun x => nuK (exp x)) G a0 K 0 r t *
        (coef 1 r (nK (exp (lny a0 K 0 r t))) (n1K (exp (lny a0 K 0 r t))) * P2 (cos t))) 0 :=
  T1_expansion (fun x => nuK (exp x)) (fun x => nK (exp x)) (fun x => n1K (exp x)) T4_slope T4_slope2
    G a0 K r t ha hK hr ht (T4_kernel _ (exp_pos _)).2.1.ne

/-! ## T5: the estimator -/

noncomputable def A (S2 : ℝ → ℝ) (r : ℝ) : ℝ := -S2 r + 6 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S2 x

/-- **T5.** A surface density whose `cos 2 phi` part is `k x^2` gives exactly zero. -/
theorem T5_square (k r : ℝ) (hr : 0 < r) : A (fun x => k * x ^ 2) r = 0 := by
  unfold A
  have e : (fun x : ℝ => x ^ 3 * (k * x ^ 2)) = fun x => k * x ^ 5 := by funext x; ring
  rw [e, intervalIntegral.integral_const_mul, integral_pow]
  norm_num
  field_simp
  ring

/-- Not so for the next term: `k x^4` leaves `-k r^4/4`. -/
theorem T5_fourth (k r : ℝ) (hr : 0 < r) : A (fun x => k * x ^ 4) r = -(k * r ^ 4) / 4 := by
  unfold A
  have e : (fun x : ℝ => x ^ 3 * (k * x ^ 4)) = fun x => k * x ^ 7 := by funext x; ring
  rw [e, intervalIntegral.integral_const_mul, integral_pow]
  norm_num
  field_simp
  ring

/-- Lensing potential of the `cos 2 phi` part: `I` = inner moment, `J` = everything outside `r` (constant shear included). -/
noncomputable def psi (I J : ℝ → ℝ) (r : ℝ) : ℝ := -(I r / r ^ 2 + r ^ 2 * J r) / 2
noncomputable def psi1 (I J : ℝ → ℝ) (r : ℝ) : ℝ := I r / r ^ 3 - r * J r
noncomputable def psi2 (S2 I J : ℝ → ℝ) (r : ℝ) : ℝ := -3 * I r / r ^ 4 + 2 * S2 r - J r
/-- `cos 2 phi` part of the tangential shear, `-(psi'' - psi'/r - psi_phiphi/r^2)/2`. -/
noncomputable def shT (p p1 p2 r : ℝ) : ℝ := -(p2 - p1 / r + 4 * p / r ^ 2) / 2
/-- `sin 2 phi` part of the cross shear (sign so that an inner mass counts positive). -/
noncomputable def shX (p p1 r : ℝ) : ℝ := 2 * (p1 / r - p / r ^ 2)

/-- **T5, outside mass.** For any surface density: `psi1`, `psi2` are the derivatives of `psi`, `psi` solves the lensing
equation `psi'' + psi'/r - 4 psi/r^2 = 2 S2`, and tangential plus cross part is `-S2 + 6 I/r^4`: whatever `J` is, it is gone. -/
theorem T5_outside_cancels (S2 I J : ℝ → ℝ) (r : ℝ) (hr : 0 < r) (hI : HasDerivAt I (r ^ 3 * S2 r) r)
    (hJ : HasDerivAt J (-(S2 r / r)) r) :
    HasDerivAt (psi I J) (psi1 I J r) r ∧ HasDerivAt (psi1 I J) (psi2 S2 I J r) r ∧
    psi2 S2 I J r + psi1 I J r / r - 4 * psi I J r / r ^ 2 = 2 * S2 r ∧
    shT (psi I J r) (psi1 I J r) (psi2 S2 I J r) r + shX (psi I J r) (psi1 I J r) r
      = -S2 r + 6 / r ^ 4 * I r := by
  have hr0 := hr.ne'
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h := (((hI.div (hasDerivAt_pow 2 r) (pow_ne_zero 2 hr0)).add ((hasDerivAt_pow 2 r).mul hJ)).neg).div_const 2
    have h' : HasDerivAt (psi I J) _ r := h
    refine h'.congr_deriv ?_
    unfold psi1
    simp; field_simp; ring
  · have h := (hI.div (hasDerivAt_pow 3 r) (pow_ne_zero 3 hr0)).sub ((hasDerivAt_id r).mul hJ)
    have h' : HasDerivAt (psi1 I J) _ r := h
    refine h'.congr_deriv ?_
    unfold psi2
    simp; field_simp; ring
  · unfold psi psi1 psi2; field_simp; ring
  · unfold shT shX psi psi1 psi2; field_simp; ring

/-- Same, with the inner moment as the integral itself: the measured combination is `A`, for every continuous `S2`. -/
theorem T5_is_A (S2 J : ℝ → ℝ) (r : ℝ) (hr : 0 < r) (hS : Continuous S2) (hJ : HasDerivAt J (-(S2 r / r)) r) :
    let I := fun s => ∫ x in (0:ℝ)..s, x ^ 3 * S2 x
    shT (psi I J r) (psi1 I J r) (psi2 S2 I J r) r + shX (psi I J r) (psi1 I J r) r = A S2 r := by
  intro I
  have hc : Continuous fun x : ℝ => x ^ 3 * S2 x := by fun_prop
  exact (T5_outside_cancels S2 I J r hr (intervalIntegral.integral_hasDerivAt_right (hc.intervalIntegrable _ _)
    (hc.stronglyMeasurableAtFilter _ _) hc.continuousAt) hJ).2.2.2

/-- Constant shear, or mass wholly outside the circle: no surface density inside, so `A = 0`. -/
theorem T5_no_mass_inside (S2 : ℝ → ℝ) (r : ℝ) (hr : 0 < r) (h : ∀ x, 0 ≤ x → x ≤ r → S2 x = 0) : A S2 r = 0 := by
  unfold A
  have e : ∫ x in (0:ℝ)..r, x ^ 3 * S2 x = ∫ x in (0:ℝ)..r, (0:ℝ) := by
    apply intervalIntegral.integral_congr
    intro x hx
    rw [Set.uIcc_of_le hr.le] at hx
    simp [h x hx.1 hx.2]
  rw [e, h r hr.le le_rfl]
  simp

end HFL1

#print axioms HFL1.hasDerivAt_P2cos
#print axioms HFL1.gr_is_deriv
#print axioms HFL1.gt_is_deriv
#print axioms HFL1.gr_r
#print axioms HFL1.gt_r
#print axioms HFL1.gr_t
#print axioms HFL1.gt_t
#print axioms HFL1.lny_chain
#print axioms HFL1.rhoX_closed
#print axioms HFL1.T1_round
#print axioms HFL1.T1_expansion
#print axioms HFL1.T2_bound
#print axioms HFL1.T2_strict
#print axioms HFL1.T2_oblate
#print axioms HFL1.T2_six_is_sharp
#print axioms HFL1.T2_one_sided
#print axioms HFL1.T3_weak
#print axioms HFL1.T6_plain
#print axioms HFL1.sK_gt
#print axioms HFL1.sK_sq
#print axioms HFL1.sK_deriv
#print axioms HFL1.T4_slope
#print axioms HFL1.T4_slope2
#print axioms HFL1.T4_kernel
#print axioms HFL1.T4_closed
#print axioms HFL1.T4_between
#print axioms HFL1.T4_expansion
#print axioms HFL1.T5_square
#print axioms HFL1.T5_fourth
#print axioms HFL1.T5_outside_cancels
#print axioms HFL1.T5_is_A
#print axioms HFL1.T5_no_mass_inside
