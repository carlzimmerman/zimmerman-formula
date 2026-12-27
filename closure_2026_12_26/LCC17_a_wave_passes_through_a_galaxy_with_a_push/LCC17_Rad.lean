import LCC17_There
/-! What the wave's law of slopes comes to one slope further: the three relations by which the action's equations hold. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
/-! ### the galaxy's own -/
/-- the slopes of n f in u -/
noncomputable def e1 (u : ℝ) : ℝ := -(psi u * phi u) / 2
noncomputable def e2' (u : ℝ) : ℝ := -(ps1 u * phi u + psi u ^ 2) / 2
lemma eu_d (u : ℝ) : HasDerivAt eu (e1 u) u := by
  refine ((nn_d u).fun_mul (ff_d u)).congr_deriv ?_; unfold e1 nn ff; ring
lemma e1_d {u : ℝ} (h : u ≠ rr) : HasDerivAt e1 (e2' u) u := by
  refine (((ps1_d h).fun_mul (phi_d u)).fun_neg.div_const 2).congr_deriv ?_; unfold e2'; ring
lemma qu_d {u : ℝ} (h : 0 ≤ u) : HasDerivAt qu (qu u * ku u / 2) u := by
  have n := (nn_pos h).ne'; have f := (ff_pos u).ne'
  refine (((ff_d u).fun_pow 7).fun_div (nn_d u) n).congr_deriv ?_
  unfold qu ku; push_cast; field_simp; ring
/-- outside matter the clock's depth is that of a point -/
lemma ph_out {u : ℝ} (h : rr ≤ u) : phi u = -(2 * u * psi u) := by
  have p := rr0.trans_le h; have s := Real.sqrt_pos.2 p; have q : √u ^ 2 = u := Real.sq_sqrt p.le
  rw [phi_out h, psi_out h]; generalize √u = s at *; subst q; field_simp
lemma de_eq {u : ℝ} (h0 : 0 < u) (h : u ≠ rr) : de u = -12 * psi u ^ 2 + 4 * ps1 u * phi u + 4 * ff u ^ 5 * nn u * sl u * ll u / u := by
  unfold de ps1; rcases lt_or_gt_of_ne h with q | q
  · rw [ite_eq_left q, ite_eq_left q]; ring
  · rw [ite_eq_right (not_lt.2 q.le), ite_eq_right (not_lt.2 q.le), sl_far q.le, ph_out q.le]; field_simp; ring
/-! ### one slope further -/
noncomputable def G1 (u : ℝ) : Al := deriv (fun u => Gv u (Vv u)) u
/-- how fast v 1 changes, and v 4 -/
noncomputable def K1 (u : ℝ) : Al := Ph (u, Vv u) 1
noncomputable def L4 (u : ℝ) : Al := Ph (u, Vv u) 4
noncomputable def L3 (u : ℝ) : Al := Ph (u, Vv u) 3
noncomputable def A2 (u : ℝ) : Al := (1 / 2 : ℝ) • (K1 u + G1 u)
noncomputable def B2 (u : ℝ) : Al := (u⁻¹ ^ 2 / 2) • ((7 : ℝ) • Vv u 1 + Gv u (Vv u)) - (u⁻¹ / 2) • ((7 : ℝ) • K1 u + G1 u)
/-- the push of the names: what the shape's equation is up to a change of names -/
noncomputable def Nv (u : ℝ) : Al := e1 u • (Vv u 0 + u • Vv u 1) - (1 / 4 : ℝ) • Vv u 4
noncomputable def Nd (u : ℝ) : Al := e2' u • (Vv u 0 + u • Vv u 1) - (2 * e1 u) • Vv u 1 - (1 / 4 : ℝ) • L4 u
section
variable {u : ℝ} (q : u ∈ Uo)
include q
lemma G1_d : HasDerivAt (fun u => Gv u (Vv u)) (G1 u) u := by
  have a := cG q.2 q.1 (Vv u)
  have b : ContDiffAt ℝ ∞ (fun u => (u, Vv u)) u := contDiffAt_id.prodMk (Vv_cd q)
  exact ((ContDiffAt.comp (g := fun p : ℝ × (Fin 6 → Al) => Gv p.1 p.2) (f := fun u => (u, Vv u)) u a b).differentiableAt (by simp)).hasDerivAt
lemma v0_d : HasDerivAt (fun u => Vv u 0) (At u) u := Vv_di q 0
lemma v1_d : HasDerivAt (fun u => Vv u 1) (K1 u) u := Vv_di q 1
lemma v2_d : HasDerivAt (fun u => Vv u 2) (Vv u 3) u := Vv_di q 2
lemma v3_d : HasDerivAt (fun u => Vv u 3) (L3 u) u := Vv_di q 3
lemma v4_d : HasDerivAt (fun u => Vv u 4) (L4 u) u := Vv_di q 4
lemma At_d : HasDerivAt At (A2 u) u := ((v1_d q).add (G1_d q)).const_smul (1 / 2 : ℝ)
lemma K1_d : HasDerivAt K1 (B2 u) u := by
  have a : HasDerivAt (fun u : ℝ => -(2 * u)⁻¹) (u⁻¹ ^ 2 / 2) u := by
    refine (((hasDerivAt_id' u).const_mul 2).fun_inv (mul_ne_zero two_ne_zero (ne_of_gt q.1))).fun_neg.congr_deriv ?_; field_simp
  refine (a.smul (((v1_d q).const_smul (7 : ℝ)).add (G1_d q))).congr_deriv ?_
  unfold B2; rw [show -(2 * u)⁻¹ = -(u⁻¹ / 2) by rw [mul_inv]; ring, neg_smul]; abel
/-- the shape along the way from the middle falls twice as fast as v 1 says -/
lemma ta_d' : HasDerivAt (fun u => Vv u 0 + u • Vv u 1) ((-2 : ℝ) • Vv u 1) u := by
  refine ((v0_d q).add ((hasDerivAt_id' u).smul (v1_d q))).congr_deriv ?_
  have h : u ≠ 0 := ne_of_gt q.1
  ext w; change 1 / 2 * (Vv u 1 w + Gv u (Vv u) w) + (u * (-(2 * u)⁻¹ * (7 * Vv u 1 w + Gv u (Vv u) w)) + 1 * Vv u 1 w) = -2 * Vv u 1 w
  field_simp; ring
lemma Nv_d : HasDerivAt Nv (Nd u) u := by
  refine (((e1_d (offr q.2 q.1.le)).smul (ta_d' q)).sub ((v4_d q).const_smul (1 / 4 : ℝ))).congr_deriv ?_
  unfold Nd; module
lemma Yv_d : HasDerivAt (fun u => Yv u (Vv u)) ((-2 : ℝ) • Vv u 1 - (3 : ℝ) • Vv u 3 - (2 * u) • L3 u) u := by
  refine (((ta_d' q).sub (v2_d q)).sub (((hasDerivAt_id' u).const_mul 2).smul (v3_d q))).congr_deriv ?_; module
/-- THE DRIFT'S EQUATION: what the shear hands on is what matter takes -/
lemma qY_d : HasDerivAt (fun u => qu u • Yv u (Vv u)) (-(2 * qu u) • Vv u 1 + (4 * qu u) • Vv u 3 - (2 : ℝ) • (Th u * Vv u 2)) u := by
  refine ((qu_d q.1.le).smul (Yv_d q)).congr_deriv ?_
  have h : u ≠ 0 := ne_of_gt q.1; have k := (qu_p q.1.le).ne'
  ext w; change qu u * (-2 * Vv u 1 w - 3 * Vv u 3 w - 2 * u * (u⁻¹ * (ku u / 4 * Yv u (Vv u) w + (qu u)⁻¹ * (Th u w * Vv u 2 w) - 7 / 2 * Vv u 3 w))) + qu u * ku u / 2 * Yv u (Vv u) w = -(2 * qu u) * Vv u 1 w + 4 * qu u * Vv u 3 w - 2 * (Th u w * Vv u 2 w)
  field_simp; ring
lemma Gv_m : (2 * eu u) • Gv u (Vv u) = -((1 / 2 : ℝ) • (Wa * Wa * (qu u • Yv u (Vv u)))) + (2 * m0 u) • (Vv u 0 + u • Vv u 1) - (1 / 4 : ℝ) • Vv u 5 + Vv u 4 := by
  unfold Gv; rw [smul_smul, mul_inv_cancel₀ (mul_ne_zero two_ne_zero (eu_p q.1.le).ne'), one_smul, mul_smul_comm, smul_smul, show 1 / 2 * qu u = qu u / 2 by ring]
lemma G1_e : (2 * eu u) • G1 u = de u • Vv u 0 + (4 * m1 u - 4 * m0 u) • Vv u 1 + L4 u + qu u • (Wa * Wa * (Vv u 1 - (2 : ℝ) • Vv u 3)) - (2 * e1 u) • Gv u (Vv u) := by
  have a := (((eu_d u).const_mul 2).smul (G1_d q))
  have b := (((((qY_d q).const_mul (Wa * Wa)).const_smul (1 / 2 : ℝ)).neg.add (((m0_d (offr q.2 q.1.le)).const_mul 2).smul (ta_d' q))).sub ((Vv_di q 5).const_smul (1 / 4 : ℝ))).add (v4_d q)
  have c := a.unique (b.congr_of_eventuallyEq (by filter_upwards [Uo_op.mem_nhds q] with y hy; exact Gv_m hy))
  have P : Ph (u, Vv u) 5 = (-4 * de u) • Vv u 0 + (8 * m0d u) • (Vv u 0 + u • Vv u 1) - (16 * m1 u) • Vv u 1 + (4 : ℝ) • (Wa * Wa * (Th u * Vv u 2)) := rfl
  rw [P] at c
  ext w; have c := congrArg (fun g : Al => g w) c
  change 2 * eu u * G1 u w + 2 * e1 u * Gv u (Vv u) w = -(1 / 2 * ((w : ℝ) * w * (-(2 * qu u) * Vv u 1 w + 4 * qu u * Vv u 3 w - 2 * (Th u w * Vv u 2 w)))) + (2 * m0 u * (-2 * Vv u 1 w) + 2 * m0d u * (Vv u 0 w + u * Vv u 1 w)) - 1 / 4 * (-4 * de u * Vv u 0 w + 8 * m0d u * (Vv u 0 w + u * Vv u 1 w) - 16 * m1 u * Vv u 1 w + 4 * ((w : ℝ) * w * (Th u w * Vv u 2 w))) + L4 u w at c
  change 2 * eu u * G1 u w = de u * Vv u 0 w + (4 * m1 u - 4 * m0 u) * Vv u 1 w + L4 u w + qu u * ((w : ℝ) * w * (Vv u 1 w - 2 * Vv u 3 w)) - 2 * e1 u * Gv u (Vv u) w
  linear_combination c
/-- what multiplies the shape itself in its equation -/
noncomputable def Kc (u : ℝ) : ℝ := 4 * e1 u + 4 * u * e2' u + 4 * u * psi u ^ 2 - 2 * ff u ^ 5 * nn u * (sl u * ll u - cc.W (ll u))
omit q in
/-- u times how fast v 4 changes -/
lemma L4_e (h : 0 < u) (w : Iw) : u * L4 u w = 1 / 2 * Vv u 5 w - 4 * m1 u * (Vv u 0 w + u * Vv u 1 w) - 5 / 2 * Vv u 4 w := by
  change u * (u⁻¹ * (1 / 2 * Vv u 5 w - 4 * m1 u * (Vv u 0 w + u * Vv u 1 w) - 5 / 2 * Vv u 4 w)) = _; rw [← mul_assoc, mul_inv_cancel₀ h.ne', one_mul]
/-- THE SHAPE'S EQUATION, the part that grows with the distance -/
theorem shape1 : (qu u / 2) • (Wa * Wa * (Vv u 0 - Vv u 2)) + (eu u / 2) • ((10 : ℝ) • At u + (4 * u) • A2 u + (2 : ℝ) • Vv u 1) + e1 u • ((2 * u) • At u + Vv u 0) + Kc u • Vv u 0 = Nv u := by
  have h : 0 < u := q.1; have h' := h.ne'
  ext w
  have g := congrArg (fun g : Al => g w) (Gv_m q); have g1 := congrArg (fun g : Al => g w) (G1_e q)
  change 2 * eu u * Gv u (Vv u) w = -(1 / 2 * ((w : ℝ) * w * (qu u * (Vv u 0 w + u * Vv u 1 w - Vv u 2 w - 2 * u * Vv u 3 w)))) + 2 * m0 u * (Vv u 0 w + u * Vv u 1 w) - 1 / 4 * Vv u 5 w + Vv u 4 w at g
  change 2 * eu u * G1 u w = de u * Vv u 0 w + (4 * m1 u - 4 * m0 u) * Vv u 1 w + L4 u w + qu u * ((w : ℝ) * w * (Vv u 1 w - 2 * Vv u 3 w)) - 2 * e1 u * Gv u (Vv u) w at g1
  have l := L4_e (u := u) h w
  have d := de_eq h (offr q.2 h.le)
  have k : K1 u w = -(2 * u)⁻¹ * (7 * Vv u 1 w + Gv u (Vv u) w) := rfl
  have k' : 2 * u * K1 u w = -(7 * Vv u 1 w + Gv u (Vv u) w) := by rw [k]; field_simp
  change qu u / 2 * ((w : ℝ) * w * (Vv u 0 w - Vv u 2 w)) + eu u / 2 * (10 * (1 / 2 * (Vv u 1 w + Gv u (Vv u) w)) + 4 * u * (1 / 2 * (K1 u w + G1 u w)) + 2 * Vv u 1 w) + e1 u * (2 * u * (1 / 2 * (Vv u 1 w + Gv u (Vv u) w)) + Vv u 0 w) + Kc u * Vv u 0 w = e1 u * (Vv u 0 w + u * Vv u 1 w) - 1 / 4 * Vv u 4 w
  have de' : u * de u = -12 * u * psi u ^ 2 + 4 * u * ps1 u * phi u + 4 * ff u ^ 5 * nn u * sl u * ll u := by rw [d]; field_simp
  have K : 2 * m0 u - 2 * m1 u + u * de u / 2 + Kc u = 0 := by rw [de']; unfold Kc m0 m1 e1 e2'; ring
  linear_combination g + (u / 2) * g1 + (1 / 2) * l + (eu u / 2) * k' + Vv u 0 w * K
/-- the part that grows with its third power -/
theorem shape2 : (qu u / 2) • (Wa * Wa * (Vv u 1 - (2 : ℝ) • Vv u 3)) + (eu u / 2) • ((18 : ℝ) • K1 u + (4 * u) • B2 u) + e1 u • ((2 * u) • K1 u + (3 : ℝ) • Vv u 1) + Kc u • Vv u 1 + (-(2 * e2' u) - 8 * psi u ^ 2 + 2 * ff u ^ 5 * nn u * sl u * ll u / u) • (Vv u 0 + u • Vv u 1) = (2 : ℝ) • Nd u := by
  have h : 0 < u := q.1; have h' := h.ne'
  ext w
  have g := congrArg (fun g : Al => g w) (Gv_m q)
  have g1 := congrArg (fun g : Al => g w) (G1_e q)
  change 2 * eu u * Gv u (Vv u) w = -(1 / 2 * ((w : ℝ) * w * (qu u * (Vv u 0 w + u * Vv u 1 w - Vv u 2 w - 2 * u * Vv u 3 w)))) + 2 * m0 u * (Vv u 0 w + u * Vv u 1 w) - 1 / 4 * Vv u 5 w + Vv u 4 w at g
  change 2 * eu u * G1 u w = de u * Vv u 0 w + (4 * m1 u - 4 * m0 u) * Vv u 1 w + L4 u w + qu u * ((w : ℝ) * w * (Vv u 1 w - 2 * Vv u 3 w)) - 2 * e1 u * Gv u (Vv u) w at g1
  have l := L4_e (u := u) h w
  have d := de_eq h (offr q.2 h.le)
  have k' : 2 * u * K1 u w = -(7 * Vv u 1 w + Gv u (Vv u) w) := by change 2 * u * (-(2 * u)⁻¹ * (7 * Vv u 1 w + Gv u (Vv u) w)) = _; field_simp
  have b : u * B2 u w = (u⁻¹ / 2) * (7 * Vv u 1 w + Gv u (Vv u) w) - (7 * K1 u w + G1 u w) / 2 := by
    change u * (u⁻¹ ^ 2 / 2 * (7 * Vv u 1 w + Gv u (Vv u) w) - u⁻¹ / 2 * (7 * K1 u w + G1 u w)) = _; field_simp
  have b' : u * B2 u w = -(9 * K1 u w + G1 u w) / 2 := by rw [b, ← neg_neg (7 * Vv u 1 w + Gv u (Vv u) w), ← k']; field_simp; ring
  change qu u / 2 * ((w : ℝ) * w * (Vv u 1 w - 2 * Vv u 3 w)) + eu u / 2 * (18 * K1 u w + 4 * u * B2 u w) + e1 u * (2 * u * K1 u w + 3 * Vv u 1 w) + Kc u * Vv u 1 w + (-(2 * e2' u) - 8 * psi u ^ 2 + 2 * ff u ^ 5 * nn u * sl u * ll u / u) * (Vv u 0 w + u * Vv u 1 w) = 2 * (e2' u * (Vv u 0 w + u * Vv u 1 w) - 2 * e1 u * Vv u 1 w - 1 / 4 * L4 u w)
  have dd : 2 * ff u ^ 5 * nn u * sl u * ll u / u = de u / 2 + 6 * psi u ^ 2 - 2 * ps1 u * phi u := by rw [d]; ring
  have de' : u * de u = -12 * u * psi u ^ 2 + 4 * u * ps1 u * phi u + 4 * ff u ^ 5 * nn u * sl u * ll u := by rw [d]; field_simp
  have K : 2 * m0 u - 2 * m1 u + u * de u / 2 + Kc u = 0 := by rw [de']; unfold Kc m0 m1 e1 e2'; ring
  have E : e2' u = -(ps1 u * phi u + psi u ^ 2) / 2 := rfl
  rw [dd]; linear_combination (2 * eu u) * b' - (1 / 2) * g1 + e1 u * k' + Vv u 1 w * K - 4 * (Vv u 0 w + u * Vv u 1 w) * E
/-- the drift's equation, by the kinds of matter -/
theorem drift1 : ∑ j, (Ma j u * (ff u ^ 5 / nn u)) • (Xi j u + Vv u 2) = Th u * Vv u 2 := by
  have h : 0 < u := q.1; have n := (nn_pos h.le).ne'; have f := (ff_pos u).ne'
  have r : ∀ j, (Ma j u * (ff u ^ 5 / nn u)) • (Xi j u + Vv u 2) = -((Ma j u * Kp j u) • (Iv (ka j u) * Vv u 2)) := fun j => by
    ext w
    have i := (Iv_u (ka_b j h)).2 w; have k := wk (w := w) w.2 j h
    change Ma j u * (ff u ^ 5 / nn u) * (-((w : ℝ) * w * (Iv (ka j u) w * Vv u 2 w)) + Vv u 2 w) = -(Ma j u * Kp j u * (Iv (ka j u) w * Vv u 2 w))
    rw [i]; have k0 : (w : ℝ) ^ 2 - ka j u ≠ 0 := by linarith
    have e : ka j u = Kp j u * nn u / ff u ^ 5 := rfl
    have e' : Kp j u = ka j u * (ff u ^ 5 / nn u) := by rw [e]; field_simp
    rw [e']; field_simp; ring
  rw [Finset.sum_congr rfl fun j _ => r j]; unfold Th; rw [Finset.sum_neg_distrib, neg_mul, Finset.sum_mul]; simp only [smul_mul_assoc]
/-- MATTER'S EQUATION -/
theorem matter1 (j : Fin 2) : (Ma j u * (ff u ^ 5 / nn u)) • (Wa * Wa * (Xi j u + Vv u 2)) = (Ma j u * Kp j u) • Xi j u := by
  have h : 0 < u := q.1; have n := (nn_pos h.le).ne'; have f := (ff_pos u).ne'
  ext w
  have i := (Iv_u (ka_b j h)).2 w; have k := wk (w := w) w.2 j h
  change Ma j u * (ff u ^ 5 / nn u) * ((w : ℝ) * w * (-((w : ℝ) * w * (Iv (ka j u) w * Vv u 2 w)) + Vv u 2 w)) = Ma j u * Kp j u * (-((w : ℝ) * w * (Iv (ka j u) w * Vv u 2 w)))
  rw [i]; have k0 : (w : ℝ) ^ 2 - ka j u ≠ 0 := by linarith
  have e : ka j u = Kp j u * nn u / ff u ^ 5 := rfl
  have e' : Kp j u = ka j u * (ff u ^ 5 / nn u) := by rw [e]; field_simp
  rw [e']; field_simp; ring
end
end LCC17
