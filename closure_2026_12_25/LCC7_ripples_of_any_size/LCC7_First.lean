import LCC7_Near
import LCC2_Curvature
/-! S1: the ripple's action out of the relativistic action on flat space-time, and its form for short ripples. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC7
open LCC1 LCC2 LCC3

/-! ### flat space-time told by a clock -/

section flat
variable {T : ℝ → ℝ → ℝ} {e : Event}

lemma swap_at {f : ℝ → ℝ → ℝ} {t z : ℝ} (h : ContDiffAt ℝ 2 (Function.uncurry f) (t, z)) : dt (dz f) t z = dz (dt f) t z := by
  have s : IsSymmSndFDerivAt ℝ (Function.uncurry f) (t, z) := h.isSymmSndFDerivAt (by simp)
  have d1 : ∀ᶠ p in 𝓝 (t, z), DifferentiableAt ℝ (Function.uncurry f) p := (h.eventually (by simp)).mono fun p hp => hp.differentiableAt (by simp)
  have d2 : DifferentiableAt ℝ (fderiv ℝ (Function.uncurry f)) (t, z) := (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have b1 := (show HasFDerivAt (fun p => fderiv ℝ (Function.uncurry f) p (0, 1)) ((fderiv ℝ (fderiv ℝ (Function.uncurry f)) (t, z)).flip (0, 1)) (t, z) by
    simpa using d2.hasFDerivAt.clm_apply (hasFDerivAt_const ((0 : ℝ), (1 : ℝ)) (t, z))).congr_of_eventuallyEq (f₁ := Function.uncurry (dz f)) (d1.mono fun p hp => dz_eq hp)
  have b2 := (show HasFDerivAt (fun p => fderiv ℝ (Function.uncurry f) p (1, 0)) ((fderiv ℝ (fderiv ℝ (Function.uncurry f)) (t, z)).flip (1, 0)) (t, z) by
    simpa using d2.hasFDerivAt.clm_apply (hasFDerivAt_const ((1 : ℝ), (0 : ℝ)) (t, z))).congr_of_eventuallyEq (f₁ := Function.uncurry (dt f)) (d1.mono fun p hp => dt_eq hp)
  rw [dt_eq b1.differentiableAt, dz_eq b2.differentiableAt, b1.fderiv, b2.fderiv]
  exact s (1, 0) (0, 1)

/-- the slopes of a function of t and z, seen as one of all four numbers -/
lemma D_two {f : ℝ → ℝ → ℝ} (h : DifferentiableAt ℝ (Function.uncurry f) (e 0, e 3)) (a : Fin 4) :
    D a (fun x => f (x 0) (x 3)) e = if a = 0 then dt f (e 0) (e 3) else if a = 3 then dz f (e 0) (e 3) else 0 := by
  have hp : HasFDerivAt (fun x : Event => (x 0, x 3)) ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).prod (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)) e :=
    (hasFDerivAt_apply 0 e).prodMk (hasFDerivAt_apply 3 e)
  have := h.hasFDerivAt.comp e hp
  unfold D
  rw [show (fun x : Event => f (x 0) (x 3)) = Function.uncurry f ∘ fun x : Event => (x 0, x 3) from rfl, this.fderiv, dt_eq h, dz_eq h]
  fin_cases a <;> simp <;> exact map_zero (fderiv ℝ (Function.uncurry f) (e 0, e 3))

lemma D_one (a c : Fin 4) : D c (fun x : Event => x a) e = if a = c then 1 else 0 := by
  unfold D; rw [(hasFDerivAt_apply a e).fderiv]; simp [Pi.single_apply]

/-- the metric's table -/
noncomputable def tab (N V : ℝ) : Tab := !![-N ^ 2, 0, 0, -(N * V); 0, 1, 0, 0; 0, 0, 1, 0; -(N * V), 0, 0, 1 - V ^ 2]

lemma told_eq (h : DifferentiableAt ℝ (Function.uncurry T) (e 0, e 3)) : told T e = tab (dt T (e 0) (e 3)) (dz T (e 0) (e 3)) := by
  have J : (Matrix.of fun a c => D c (fun x : Event => if a = 0 then T (x 0) (x 3) else x a) e : Tab) = !![dt T (e 0) (e 3), 0, 0, dz T (e 0) (e 3); 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1] := by
    ext a c
    simp only [Matrix.of_apply]
    by_cases a0 : a = 0
    · subst a0; simp only [ite_true]; rw [D_two h]; fin_cases c <;> simp
    · simp only [if_neg a0]; rw [D_one]; fin_cases a <;> fin_cases c <;> simp at a0 ⊢
  unfold told; simp only
  rw [J]
  ext a c
  fin_cases a <;> fin_cases c <;> simp [Matrix.mul_apply, Fin.sum_univ_four, eta, tab, Matrix.diagonal_apply, Matrix.transpose_apply] <;> ring

lemma tab_det (N V : ℝ) : (tab N V).det = -N ^ 2 := by
  unfold tab; simp [Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]; ring

lemma tab_inv {N V : ℝ} (hN : N ≠ 0) : (tab N V)⁻¹ = !![-(1 - V ^ 2) / N ^ 2, 0, 0, -V / N; 0, 1, 0, 0; 0, 0, 1, 0; -V / N, 0, 0, 1] := by
  refine Matrix.inv_eq_right_inv ?_
  ext a c
  fin_cases a <;> fin_cases c <;> simp [Matrix.mul_apply, Fin.sum_univ_four, tab] <;> field_simp <;> ring

lemma tab_vol {N V : ℝ} (hN : 0 < N) : vol (tab N V) = N := by unfold vol; rw [tab_det, neg_neg, Real.sqrt_sq hN.le]

lemma tab_lapse {N V : ℝ} (hN : 0 < N) (hV : |V| < 1) : lapse (tab N V) = N / √(1 - V ^ 2) := by
  unfold lapse; rw [tab_inv hN.ne']
  have : -((!![-(1 - V ^ 2) / N ^ 2, 0, 0, -V / N; 0, 1, 0, 0; 0, 0, 1, 0; -V / N, 0, 0, 1] : Tab) 0 0) = (1 - V ^ 2) / N ^ 2 := by simp; ring
  rw [this, Real.sqrt_div' _ (by positivity), Real.sqrt_sq hN.le, one_div_div]

lemma tilt_pos {V : ℝ} (hV : |V| < 1) : 0 < 1 - V ^ 2 := by have := (sq_lt_one_iff_abs_lt_one V).2 hV; linarith

lemma tab_clock {N V : ℝ} (hN : 0 < N) (hV : |V| < 1) (a : Fin 4) : vol (tab N V) * clock (tab N V) a = if a = 0 then √(1 - V ^ 2) else if a = 3 then N * (V / √(1 - V ^ 2)) else 0 := by
  have s := Real.sqrt_pos.2 (tilt_pos hV)
  have sq := Real.mul_self_sqrt (tilt_pos hV).le
  have hN' := hN.ne'
  unfold clock; rw [tab_vol hN, tab_lapse hN hV, tab_inv hN']
  fin_cases a
  · simp; field_simp; nlinarith
  · simp
  · simp
  · simp; field_simp

/-- theta of the slices is the slope of tilt/sqrt(1 - tilt^2), exactly -/
lemma told_theta (h : ContDiffAt ℝ 2 (Function.uncurry T) (e 0, e 3)) (hN : 0 < dt T (e 0) (e 3)) (hV : |dz T (e 0) (e 3)| < 1) :
    Theta (told T e) (slopes (told T) e) = dz (fun t z => dz T t z / √(1 - dz T t z ^ 2)) (e 0) (e 3) := by
  have d0 : DifferentiableAt ℝ (Function.uncurry T) (e 0, e 3) := h.differentiableAt (by simp)
  have cp : ContDiff ℝ ω (fun x : Event => (x 0, x 3)) := by fun_prop
  have near : ∀ᶠ p : ℝ × ℝ in 𝓝 (e 0, e 3), ContDiffAt ℝ 2 (Function.uncurry T) p := h.eventually (by simp)
  have cN : ContDiffAt ℝ 1 (Function.uncurry (dt T)) (e 0, e 3) :=
    ((h.fderiv_right (m := 1) (by norm_num)).clm_apply (contDiffAt_const (c := ((1 : ℝ), (0 : ℝ))))).congr_of_eventuallyEq (near.mono fun p hp => dt_eq (hp.differentiableAt (by simp)))
  have cV : ContDiffAt ℝ 1 (Function.uncurry (dz T)) (e 0, e 3) :=
    ((h.fderiv_right (m := 1) (by norm_num)).clm_apply (contDiffAt_const (c := ((0 : ℝ), (1 : ℝ))))).congr_of_eventuallyEq (near.mono fun p hp => dz_eq (hp.differentiableAt (by simp)))
  have back : Tendsto (fun x : Event => (x 0, x 3)) (𝓝 e) (𝓝 (e 0, e 3)) := cp.continuous.continuousAt
  have good : ∀ᶠ x : Event in 𝓝 e, DifferentiableAt ℝ (Function.uncurry T) (x 0, x 3) ∧ 0 < dt T (x 0) (x 3) ∧ |dz T (x 0) (x 3)| < 1 := by
    refine (back.eventually (near.mono fun p hp => hp.differentiableAt (by simp))).and ((back.eventually (cN.continuousAt.eventually_const_lt hN)).and (back.eventually (cV.continuousAt.abs.eventually_lt_const hV)))
  have et : told T =ᶠ[𝓝 e] fun x => tab (dt T (x 0) (x 3)) (dz T (x 0) (x 3)) := good.mono fun x hx => told_eq hx.1
  have cd : ∀ a b, ContDiffAt ℝ 1 (fun x => told T x a b) e := fun a b => by
    have cN' : ContDiffAt ℝ 1 (fun x : Event => dt T (x 0) (x 3)) e := cN.comp e (f := fun x : Event => (x 0, x 3)) (cp.contDiffAt.of_le (by simp))
    have cV' : ContDiffAt ℝ 1 (fun x : Event => dz T (x 0) (x 3)) e := cV.comp e (f := fun x : Event => (x 0, x 3)) (cp.contDiffAt.of_le (by simp))
    refine ContDiffAt.congr_of_eventuallyEq ?_ (et.mono fun x hx => congrFun (congrFun hx a) b : (fun x => told T x a b) =ᶠ[𝓝 e] fun x => tab (dt T (x 0) (x 3)) (dz T (x 0) (x 3)) a b)
    fin_cases a <;> fin_cases b <;> simp [tab] <;> fun_prop
  have sy : ∀ x, (told T x).IsSymm := fun x => by
    unfold told; simp only
    have : eta.IsSymm := by unfold eta; exact Matrix.isSymm_diagonal _
    unfold Matrix.IsSymm; rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose, this.eq, Matrix.mul_assoc]
  have e0 := told_eq d0
  have v0 : 0 < 1 - dz T (e 0) (e 3) ^ 2 := tilt_pos hV
  have det : (told T e).det < 0 := by rw [e0, tab_det]; have := pow_pos hN 2; linarith
  have up : (told T e)⁻¹ 0 0 < 0 := by rw [e0, tab_inv hN.ne']; simp; exact div_neg_of_neg_of_pos (by linarith) (pow_pos hN 2)
  have U := u2.1 (told T) e sy cd det up
  -- the current of the clock
  have flow : ∀ a : Fin 4, D a (fun x => vol (told T x) * clock (told T x) a) e
      = D a (fun x : Event => (fun t z => if a = 0 then √(1 - dz T t z ^ 2) else if a = 3 then dt T t z * (dz T t z / √(1 - dz T t z ^ 2)) else 0) (x 0) (x 3)) e := fun a => by
    unfold D
    rw [Filter.EventuallyEq.fderiv_eq (good.mono fun x hx => by rw [told_eq hx.1, tab_clock hx.2.1 hx.2.2])]
  have r0 : √(1 - dz T (e 0) (e 3) ^ 2) ≠ 0 := (Real.sqrt_pos.2 v0).ne'
  have dV : DifferentiableAt ℝ (Function.uncurry (dz T)) (e 0, e 3) := cV.differentiableAt (by simp)
  have dN : DifferentiableAt ℝ (Function.uncurry (dt T)) (e 0, e 3) := cN.differentiableAt (by simp)
  have ds : DifferentiableAt ℝ (Function.uncurry fun t z => √(1 - dz T t z ^ 2)) (e 0, e 3) := DifferentiableAt.sqrt ((differentiableAt_const 1).sub (dV.pow 2)) v0.ne'
  have dq : DifferentiableAt ℝ (Function.uncurry fun t z => dz T t z / √(1 - dz T t z ^ 2)) (e 0, e 3) :=
    (DifferentiableAt.fun_mul dV (DifferentiableAt.comp (e 0, e 3) (differentiableAt_inv r0) ds)).congr_of_eventuallyEq (Eventually.of_forall fun p => div_eq_mul_inv _ _)
  rw [e0, tab_vol hN, ← e0, Fin.sum_univ_four, flow, flow, flow, flow] at U
  simp only [ite_true, Fin.reduceEq, ite_false] at U
  rw [D_two (f := fun t z => √(1 - dz T t z ^ 2)) ds, D_two (f := fun t z => dt T t z * (dz T t z / √(1 - dz T t z ^ 2))) (dN.mul dq)] at U
  simp only [ite_true, Fin.reduceEq, ite_false] at U
  have z1 : ∀ a : Fin 4, D a (fun _ : Event => (0 : ℝ)) e = 0 := fun a => by unfold D; simp
  rw [z1, z1] at U
  have s1 : dt (fun t z => √(1 - dz T t z ^ 2)) (e 0) (e 3) = -(dz T (e 0) (e 3) * dt (dz T) (e 0) (e 3)) / √(1 - dz T (e 0) (e 3) ^ 2) := by
    have := (((has_dt' dV).fun_pow 2).const_sub 1).sqrt v0.ne'
    unfold dt at this ⊢
    rw [this.deriv]; simp only [Nat.cast_ofNat]; field_simp; ring
  have s2 : dz (fun t z => dt T t z * (dz T t z / √(1 - dz T t z ^ 2))) (e 0) (e 3) = dz (dt T) (e 0) (e 3) * (dz T (e 0) (e 3) / √(1 - dz T (e 0) (e 3) ^ 2))
      + dt T (e 0) (e 3) * dz (fun t z => dz T t z / √(1 - dz T t z ^ 2)) (e 0) (e 3) := ((has_dz' dN).mul (has_dz' dq)).deriv
  rw [s1, s2, swap_at h] at U
  refine mul_left_cancel₀ hN.ne' (U.trans ?_)
  ring
end flat

theorem s1a (w : Law) (K : Fin 0 → Kind) (mu0 : ℝ) (b : Space) (F : Plane) (e : Event) (h : ContDiffAt ℝ 2 (Function.uncurry F.T) (e 0, e 3)) (hy : DifferentiableAt ℝ (Function.uncurry F.y) (e 0, e 3))
    (hN : 0 < dt F.T (e 0) (e 3)) (hV : |dz F.T (e 0) (e 3)| < 1) :
    dens w K (world mu0 b F) e = (Lag (told F.T e) (slopes (told F.T) e) - 2 * w.Lam * vol (told F.T e)) / (16 * Real.pi * w.c.G) + act (w.par mu0) w.lam 1 b F (e 0) (e 3) := by
  have d0 : DifferentiableAt ℝ (Function.uncurry F.T) (e 0, e 3) := h.differentiableAt (by simp)
  have th := told_theta h hN hV
  have vo : vol (told F.T e) = dt F.T (e 0) (e 3) := by rw [told_eq d0, tab_vol hN]
  have le : len (told F.T e) (F.P (e 0) (e 3)) = √((F.P (e 0) (e 3)) 0 ^ 2 + (F.P (e 0) (e 3)) 1 ^ 2 + (1 - 1 * dz F.T (e 0) (e 3) ^ 2) * (F.P (e 0) (e 3)) 2 ^ 2) := by
    unfold len; rw [told_eq d0]; congr 1
    simp [Fin.sum_univ_three, tab]; ring
  have dy : ∀ i : Fin 3, D i.succ (fun x : Event => ⟪b, place x⟫ + F.y (x 0) (x 3)) e = (grade b F (e 0) (e 3)) i := fun i => by
    have h1 : HasFDerivAt (fun x : Event => ⟪b, place x⟫) (∑ j : Fin 3, b j • (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) j.succ)) e := by
      have : (fun x : Event => ⟪b, place x⟫) = fun x : Event => ∑ j : Fin 3, b j • x j.succ := funext fun x => by
        simp [place, PiLp.inner_apply, mul_comm]
      rw [this]
      exact HasFDerivAt.fun_sum fun j _ => (hasFDerivAt_apply j.succ e).const_smul (b j)
    have h2 : DifferentiableAt ℝ (fun x : Event => F.y (x 0) (x 3)) e := hy.comp e (f := fun x : Event => (x 0, x 3)) (by fun_prop)
    have h3 := D_two hy i.succ
    unfold D at h3 ⊢
    rw [fderiv_fun_add h1.differentiableAt h2, _root_.add_apply, h3, h1.fderiv]
    unfold grade
    fin_cases i <;> simp [Fin.sum_univ_three, up_coord]
  have al : LCC3.along (F.P (e 0) (e 3)) (fun x : Event => ⟪b, place x⟫ + F.y (x 0) (x 3)) e = ⟪F.P (e 0) (e 3), grade b F (e 0) (e 3)⟫ := by
    unfold LCC3.along; simp only [dy]; simp [PiLp.inner_apply, mul_comm]
  have zr : ∀ G : Event → ℝ, LCC3.along (0 : Space) G e = 0 := fun G => by unfold LCC3.along; simp
  have G0 : (w.par mu0).G = w.c.G := rfl
  unfold dens world act
  simp only [Finset.univ_eq_empty, Finset.sum_empty, sub_zero, zr, mul_zero, zero_mul, add_zero, one_mul]
  rw [al, le, th, vo, G0]
  simp only [one_mul]
  ring

/-! ### shorter ripples -/

lemma der_scale (g : ℝ → ℝ) {k d : ℝ} (z : ℝ) : deriv (fun r => k * g (r / d)) z = k / d * deriv g (z / d) := by
  have : (fun r => k * g (r / d)) = fun r => k * (fun u => g (d⁻¹ * u)) r := funext fun r => by simp only [div_eq_inv_mul]
  rw [this, deriv_const_mul_field, deriv_comp_mul_left, smul_eq_mul, div_eq_inv_mul z d]; ring

theorem s1b (c : Par) (lam d : ℝ) (b : Space) (F : Plane) (t z : ℝ) (hd : 0 < d) : act c lam 1 b (short d F) (d ^ 2 * t) (d * z) = act c lam (d ^ 2) b F t z := by
  have d0 := hd.ne'
  have e1 : d ^ 2 * t / d ^ 2 = t := by field_simp
  have e2 : d * z / d = z := by field_simp
  have a1 : dt (short d F).T (d ^ 2 * t) (d * z) = dt F.T t z := by
    unfold dt short; simp only
    rw [der_scale (fun r => F.T r (d * z / d)), e1, e2]; field_simp
  have a2 : ∀ t' z', dz (short d F).T t' z' = d * dz F.T (t' / d ^ 2) (z' / d) := fun t' z' => by
    unfold dz short
    have := der_scale (F.T (t' / d ^ 2)) (k := d ^ 2) (d := d) z'
    rw [show d ^ 2 / d = d by field_simp] at this; exact this
  have a3 : dz (short d F).y (d ^ 2 * t) (d * z) = dz F.y t z := by
    unfold dz short
    have := der_scale (F.y (d ^ 2 * t / d ^ 2)) (k := d) (d := d) (d * z)
    rw [e1, e2, div_self d0, one_mul] at this; simpa only [e1] using this
  have a4 : (short d F).P (d ^ 2 * t) (d * z) = F.P t z := by unfold short; simp only [e1, e2]
  have a5 : dz (fun t z => dz (short d F).T t z / √(1 - 1 * dz (short d F).T t z ^ 2)) (d ^ 2 * t) (d * z) = dz (fun t z => dz F.T t z / √(1 - d ^ 2 * dz F.T t z ^ 2)) t z := by
    have := der_scale (fun r => dz F.T t r / √(1 - d ^ 2 * dz F.T t r ^ 2)) (k := d) (d := d) (d * z)
    rw [e2, div_self d0, one_mul] at this
    show deriv (fun r => dz (short d F).T (d ^ 2 * t) r / √(1 - 1 * dz (short d F).T (d ^ 2 * t) r ^ 2)) (d * z) = deriv (fun r => dz F.T t r / √(1 - d ^ 2 * dz F.T t r ^ 2)) z
    rw [← this]; congr 1; funext r
    rw [a2, e1]; ring_nf
  unfold act grade
  rw [a1, a2, a3, a4, a5, e1, e2]
  congr 5
  ring

/-- the slope of the tilt's share, in closed form -/
lemma tilt_slope {q V V' : ℝ} {f : ℝ → ℝ} {z : ℝ} (h : HasDerivAt f V' z) (e : f z = V) (p : 0 < 1 - q * V ^ 2) : deriv (fun r => f r / √(1 - q * f r ^ 2)) z = V' / ((1 - q * V ^ 2) * √(1 - q * V ^ 2)) := by
  subst e
  have s := Real.sqrt_pos.2 p
  have h1 : HasDerivAt (fun r => √(1 - q * f r ^ 2)) (-(q * (2 * f z * V')) / (2 * √(1 - q * f z ^ 2))) z := by
    have := (((h.fun_pow 2).const_mul q).const_sub 1).sqrt p.ne'
    refine this.congr_deriv ?_
    simp only [Nat.cast_ofNat]; ring
  rw [(h.fun_div h1 s.ne').deriv]
  have sq := Real.sq_sqrt p.le
  field_simp
  rw [sq]; ring

theorem s1c (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F F' : Plane) (C : Set (ℝ × ℝ)) (hJ : IsOpen J) (hF : Smooth J F) (hF' : Smooth J F') (hC : IsCompact C) (sub : C ⊆ J ×ˢ univ)
    (far : ∀ p, p ∉ C → F'.T p.1 p.2 = F.T p.1 p.2 ∧ F'.y p.1 p.2 = F.y p.1 p.2 ∧ F'.P p.1 p.2 = F.P p.1 p.2) :
    Tendsto (fun q => ∫ p : ℝ × ℝ, (act c lam q b F' p.1 p.2 - act c lam q b F p.1 p.2)) (𝓝 0) (𝓝 (change c lam b F F')) := by
  -- one ripple on C, with the tilt's slope written out
  have one : ∀ G : Plane, Smooth J G → ∃ q0 > 0, ∃ A : ℝ × (ℝ × ℝ) → ℝ, ContinuousOn A (Icc (-q0) q0 ×ˢ C) ∧ ∀ q ∈ Icc (-q0) q0, ∀ p ∈ C, act c lam q b G p.1 p.2 = A (q, p) := fun G hG => by
    have cV : ContinuousOn (Function.uncurry (dz G.T)) C := ((dz_cd hJ hG.T (m := 2) (by norm_num)).continuousOn).mono sub
    have cN : ContinuousOn (Function.uncurry (dt G.T)) C := ((dt_cd hJ hG.T (m := 2) (by norm_num)).continuousOn).mono sub
    have cth : ContinuousOn (Function.uncurry (dz (dz G.T))) C := ((dz_cd hJ (dz_cd hJ hG.T (m := 2) (by norm_num)) (m := 1) (by norm_num)).continuousOn).mono sub
    have cs : ContinuousOn (Function.uncurry (dz G.y)) C := ((dz_cd hJ hG.y (m := 0) (by simp)).continuousOn).mono sub
    have cP : ContinuousOn (Function.uncurry G.P) C := hG.P.mono sub
    obtain ⟨M, hM⟩ := hC.exists_bound_of_continuousOn cV
    have M1 : 0 < 2 * (M ^ 2 + 1) := by positivity
    refine ⟨1 / (2 * (M ^ 2 + 1)), by positivity, fun x => dt G.T x.2.1 x.2.2 * (⟪G.P x.2.1 x.2.2, b + dz G.y x.2.1 x.2.2 • up⟫
      - c.W (√((G.P x.2.1 x.2.2) 0 ^ 2 + (G.P x.2.1 x.2.2) 1 ^ 2 + (1 - x.1 * dz G.T x.2.1 x.2.2 ^ 2) * (G.P x.2.1 x.2.2) 2 ^ 2))
      - lam / (16 * Real.pi * c.G) * (dz (dz G.T) x.2.1 x.2.2 / ((1 - x.1 * dz G.T x.2.1 x.2.2 ^ 2) * √(1 - x.1 * dz G.T x.2.1 x.2.2 ^ 2))) ^ 2), ?_⟩
    have pos : ∀ q ∈ Icc (-(1 / (2 * (M ^ 2 + 1)))) (1 / (2 * (M ^ 2 + 1))), ∀ p ∈ C, 0 < 1 - q * dz G.T p.1 p.2 ^ 2 := fun q hq p hp => by
      have h1 : dz G.T p.1 p.2 ^ 2 ≤ M ^ 2 := by
        have := hM p hp
        rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (by simpa [Function.uncurry] using this) 2
      have h2 : q * dz G.T p.1 p.2 ^ 2 ≤ 1 / (2 * (M ^ 2 + 1)) * (M ^ 2 + 1) := (mul_le_mul_of_nonneg_right hq.2 (sq_nonneg _)).trans (mul_le_mul_of_nonneg_left (by linarith) (by positivity))
      have h3 : 1 / (2 * (M ^ 2 + 1)) * (M ^ 2 + 1) = 1 / 2 := by field_simp
      linarith
    constructor
    · set S := Icc (-(1 / (2 * (M ^ 2 + 1)))) (1 / (2 * (M ^ 2 + 1))) ×ˢ C with hS
      have m2 : MapsTo (fun x : ℝ × (ℝ × ℝ) => x.2) S C := fun x hx => hx.2
      have kV : ContinuousOn (fun x : ℝ × (ℝ × ℝ) => dz G.T x.2.1 x.2.2) S := cV.comp continuousOn_snd m2
      have kN : ContinuousOn (fun x : ℝ × (ℝ × ℝ) => dt G.T x.2.1 x.2.2) S := cN.comp continuousOn_snd m2
      have kth : ContinuousOn (fun x : ℝ × (ℝ × ℝ) => dz (dz G.T) x.2.1 x.2.2) S := cth.comp continuousOn_snd m2
      have ks : ContinuousOn (fun x : ℝ × (ℝ × ℝ) => dz G.y x.2.1 x.2.2) S := cs.comp continuousOn_snd m2
      have kP : ContinuousOn (fun x : ℝ × (ℝ × ℝ) => G.P x.2.1 x.2.2) S := cP.comp continuousOn_snd m2
      have kPi : ∀ i, ContinuousOn (fun x : ℝ × (ℝ × ℝ) => (G.P x.2.1 x.2.2) i) S := fun i => by fun_prop
      have kq : ContinuousOn (fun x : ℝ × (ℝ × ℝ) => 1 - x.1 * dz G.T x.2.1 x.2.2 ^ 2) S := continuousOn_const.sub (continuousOn_fst.mul (kV.pow 2))
      have k0 : ∀ x ∈ S, 0 < 1 - x.1 * dz G.T x.2.1 x.2.2 ^ 2 := fun x hx => pos x.1 hx.1 x.2 hx.2
      refine kN.mul (((kP.inner (continuousOn_const.add (ks.smul continuousOn_const))).sub (c.W_cont.comp_continuousOn ((((kPi 0).pow 2).add ((kPi 1).pow 2)).add (kq.mul ((kPi 2).pow 2))).sqrt)).sub (continuousOn_const.mul ((kth.div (kq.mul kq.sqrt) fun x hx => ?_).pow 2)))
      exact (mul_pos (k0 x hx) (Real.sqrt_pos.2 (k0 x hx))).ne'
    · intro q hq p hp
      have d : HasDerivAt (dz G.T p.1) (dz (dz G.T) p.1 p.2) p.2 := has_dz' ((at_pt hJ (dz_cd hJ hG.T (m := 2) (by norm_num)) (sub hp).1 p.2).differentiableAt (by simp))
      unfold act grade
      simp only
      rw [show dz (fun t z => dz G.T t z / √(1 - q * dz G.T t z ^ 2)) p.1 p.2 = _ from tilt_slope (q := q) d rfl (pos q hq p hp)]
  obtain ⟨q1, h1, A, cA, eA⟩ := one F hF
  obtain ⟨q2, h2, A', cA', eA'⟩ := one F' hF'
  set q0 := min q1 q2
  have h0 : 0 < q0 := lt_min h1 h2
  have in1 : Icc (-q0) q0 ⊆ Icc (-q1) q1 := Icc_subset_Icc (neg_le_neg (min_le_left _ _)) (min_le_left _ _)
  have in2 : Icc (-q0) q0 ⊆ Icc (-q2) q2 := Icc_subset_Icc (neg_le_neg (min_le_right _ _)) (min_le_right _ _)
  have cD : ContinuousOn (fun x => A' x - A x) (Icc (-q0) q0 ×ˢ C) := (cA'.mono (prod_mono in2 Subset.rfl)).sub (cA.mono (prod_mono in1 Subset.rfl))
  have eD : ∀ q ∈ Icc (-q0) q0, (fun p : ℝ × ℝ => act c lam q b F' p.1 p.2 - act c lam q b F p.1 p.2) = C.indicator fun p => A' (q, p) - A (q, p) := fun q hq => funext fun p => by
    by_cases hp : p ∈ C
    · rw [indicator_of_mem hp, eA q (in1 hq) p hp, eA' q (in2 hq) p hp]
    · rw [indicator_of_notMem hp, near_act c lam q b hC.isClosed.isOpen_compl (fun p hp => far p hp) p hp, sub_self]
  obtain ⟨B, hB⟩ := (isCompact_Icc.prod hC).exists_bound_of_continuousOn cD
  have nb : Icc (-q0) q0 ∈ 𝓝 (0 : ℝ) := Icc_mem_nhds (by linarith) h0
  have slice : ∀ q ∈ Icc (-q0) q0, ContinuousOn (fun p => A' (q, p) - A (q, p)) C := fun q hq => cD.comp (f := fun p : ℝ × ℝ => (q, p)) (by fun_prop) fun p hp => ⟨hq, hp⟩
  unfold change
  refine tendsto_integral_filter_of_dominated_convergence (C.indicator fun _ => B) ?_ ?_ ?_ ?_
  · filter_upwards [nb] with q hq
    rw [eD q hq]; exact (aestronglyMeasurable_indicator_iff hC.measurableSet).2 ((slice q hq).aestronglyMeasurable hC.measurableSet)
  · filter_upwards [nb] with q hq
    refine ae_of_all _ fun p => ?_
    have := congrFun (eD q hq) p
    rw [this]
    by_cases hp : p ∈ C
    · rw [indicator_of_mem hp, indicator_of_mem hp]; exact hB (q, p) ⟨hq, hp⟩
    · rw [indicator_of_notMem hp, indicator_of_notMem hp, norm_zero]
  · exact (integrable_indicator_iff hC.measurableSet).2 (integrableOn_const hC.measure_lt_top.ne)
  · refine ae_of_all _ fun p => ?_
    have z0 : (0 : ℝ) ∈ Icc (-q0) q0 := mem_of_mem_nhds nb
    have ev : (fun q => C.indicator (fun p => A' (q, p) - A (q, p)) p) =ᶠ[𝓝 0] fun q => act c lam q b F' p.1 p.2 - act c lam q b F p.1 p.2 := by
      filter_upwards [nb] with q hq using (congrFun (eD q hq) p).symm
    refine Tendsto.congr' ev ?_
    rw [show act c lam 0 b F' p.1 p.2 - act c lam 0 b F p.1 p.2 = C.indicator (fun p => A' (0, p) - A (0, p)) p from congrFun (eD 0 z0) p]
    by_cases hp : p ∈ C
    · simp only [indicator_of_mem hp]
      exact ((cD.comp (f := fun q : ℝ => (q, p)) (by fun_prop) fun q hq => ⟨hq, hp⟩).continuousAt nb).tendsto
    · simp only [indicator_of_notMem hp]; exact tendsto_const_nhds

theorem s1 : S1 := ⟨s1a, s1b, s1c⟩

end LCC7
