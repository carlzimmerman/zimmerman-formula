import LCC17_State
/-! The one linear law of slopes that the wave's six functions solve, and how smooth it makes them. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
/-! ### what stands in it, as functions of u -/
noncomputable def qu (u : ℝ) : ℝ := ff u ^ 7 / nn u
noncomputable def eu (u : ℝ) : ℝ := nn u * ff u
noncomputable def ku (u : ℝ) : ℝ := -(psi u * (7 / ff u + 1 / nn u))
/-- one over (w squared less a), for all w -/
noncomputable def Iv (a : ℝ) : Al := Ring.inverse (Wa * Wa - a • (1 : Al))
/-- what matter does to the wave -/
noncomputable def Th (u : ℝ) : Al := -∑ j, (Ma j u * Kp j u) • Iv (ka j u)
lemma Iv_u {a : ℝ} (h : |a| ≤ 1 / 1000000) : IsUnit (Wa * Wa - a • (1 : Al)) ∧ ∀ w : Iw, Iv a w = 1 / ((w : ℝ) ^ 2 - a) := by
  have p : ∀ w : Iw, (w : ℝ) ^ 2 - a ≠ 0 := fun w => by have := w.2.1; have := (abs_le.1 h).2; nlinarith
  let v : Al := ⟨fun w => 1 / ((w : ℝ) ^ 2 - a), continuous_const.div (by fun_prop) p⟩
  have e : (Wa * Wa - a • (1 : Al)) * v = 1 := by
    ext w; change ((w : ℝ) * w - a * 1) * (1 / ((w : ℝ) ^ 2 - a)) = 1
    have := p w; rw [show (w : ℝ) * w - a * 1 = w ^ 2 - a by ring]; field_simp
  have U : IsUnit (Wa * Wa - a • (1 : Al)) := IsUnit.of_mul_eq_one v e
  refine ⟨U, fun w => ?_⟩
  have k : Iv a = v := by
    unfold Iv; have := Ring.inverse_mul_cancel _ U
    calc _ = Ring.inverse (Wa * Wa - a • (1 : Al)) * ((Wa * Wa - a • (1 : Al)) * v) := by rw [e, mul_one]
      _ = v := by rw [← mul_assoc, this, one_mul]
  rw [k]; rfl
lemma Th_e {u : ℝ} (h : 0 < u) (w : Iw) : Th u w = th w u := by
  unfold Th th
  rw [ContinuousMap.neg_apply, ContinuousMap.sum_apply]
  congr 1; refine Finset.sum_congr rfl fun j _ => ?_
  rw [ContinuousMap.smul_apply, (Iv_u (ka_b j h)).2, smul_eq_mul, mul_one_div]
section
variable {u : ℝ} (n : u ∉ Zs) (h : 0 < u)
include n h
lemma c_qu : ContDiffAt ℝ ∞ qu u := ((c_f n h).pow 7).div (c_n n h) (nn_pos h.le).ne'
lemma c_eu : ContDiffAt ℝ ∞ eu u := (c_n n h).mul (c_f n h)
lemma c_ku : ContDiffAt ℝ ∞ ku u := ((c_ps n h).mul ((contDiffAt_const.div (c_f n h) (ff_pos u).ne').add (contDiffAt_const.div (c_n n h) (nn_pos h.le).ne'))).neg
lemma c_Th : ContDiffAt ℝ ∞ Th u := by
  refine (ContDiffAt.sum fun j _ => ((c_Ma n h j).mul (c_Kp n h j)).smul ?_).neg
  have U := (Iv_u (ka_b j h)).1
  have a : ContDiffAt ℝ ∞ (fun u => Wa * Wa - ka j u • (1 : Al)) u := contDiffAt_const.sub ((c_ka n h j).smul contDiffAt_const)
  have b := contDiffAt_ringInverse ℝ (n := ∞) U.unit
  exact ContDiffAt.comp (g := Ring.inverse) u b a
end
/-- the shear along the axis -/
noncomputable def Yv (u : ℝ) (v : Fin 6 → Al) : Al := v 0 + u • v 1 - v 2 - (2 * u) • v 3
noncomputable def Gv (u : ℝ) (v : Fin 6 → Al) : Al := (2 * eu u)⁻¹ • (-((qu u / 2) • (Wa * Wa * Yv u v)) + (2 * m0 u) • (v 0 + u • v 1) - (1 / 4 : ℝ) • v 5 + v 4)
noncomputable def P0 (p : ℝ × (Fin 6 → Al)) : Al := (1 / 2 : ℝ) • (p.2 1 + Gv p.1 p.2)
noncomputable def P1 (p : ℝ × (Fin 6 → Al)) : Al := (-(2 * p.1)⁻¹) • ((7 : ℝ) • p.2 1 + Gv p.1 p.2)
noncomputable def P2 (p : ℝ × (Fin 6 → Al)) : Al := p.2 3
noncomputable def P3 (p : ℝ × (Fin 6 → Al)) : Al := p.1⁻¹ • ((ku p.1 / 4) • Yv p.1 p.2 + (qu p.1)⁻¹ • (Th p.1 * p.2 2) - (7 / 2 : ℝ) • p.2 3)
noncomputable def P4 (p : ℝ × (Fin 6 → Al)) : Al := p.1⁻¹ • ((1 / 2 : ℝ) • p.2 5 - (4 * m1 p.1) • (p.2 0 + p.1 • p.2 1) - (5 / 2 : ℝ) • p.2 4)
noncomputable def P5 (p : ℝ × (Fin 6 → Al)) : Al := (-4 * de p.1) • p.2 0 + (8 * m0d p.1) • (p.2 0 + p.1 • p.2 1) - (16 * m1 p.1) • p.2 1 + (4 : ℝ) • (Wa * Wa * (Th p.1 * p.2 2))
/-- the law of slopes -/
noncomputable def Ph (p : ℝ × (Fin 6 → Al)) : Fin 6 → Al := ![P0 p, P1 p, P2 p, P3 p, P4 p, P5 p]
lemma eu_p {u : ℝ} (h : 0 ≤ u) : 0 < eu u := mul_pos (nn_pos h) (ff_pos u)
lemma qu_p {u : ℝ} (h : 0 ≤ u) : 0 < qu u := div_pos (pow_pos (ff_pos u) 7) (nn_pos h)
section
variable {u : ℝ} (n : u ∉ Zs) (h : 0 < u) (v : Fin 6 → Al)
lemma c1st {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : ℝ → E} (c : ContDiffAt ℝ ∞ f u) : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => f p.1) (u, v) := ContDiffAt.comp (g := f) (f := fun p : ℝ × (Fin 6 → Al) => p.1) (u, v) c contDiffAt_fst
lemma c2nd (i : Fin 6) : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => p.2 i) (u, v) := (contDiff_apply ℝ Al i).contDiffAt.comp (u, v) contDiffAt_snd
section
variable {X : Type} [NormedAddCommGroup X] [NormedSpace ℝ X] {x : X} {a : X → ℝ} {f g : X → Al}
lemma ck (c : ℝ) (h : ContDiffAt ℝ ∞ f x) : ContDiffAt ℝ ∞ (fun p => c • f p) x := (contDiffAt_const (c := c)).smul h
lemma ca (h : ContDiffAt ℝ ∞ a x) (h' : ContDiffAt ℝ ∞ f x) : ContDiffAt ℝ ∞ (fun p => a p • f p) x := h.smul h'
lemma cad (h : ContDiffAt ℝ ∞ f x) (h' : ContDiffAt ℝ ∞ g x) : ContDiffAt ℝ ∞ (fun p => f p + g p) x := h.add h'
lemma csb (h : ContDiffAt ℝ ∞ f x) (h' : ContDiffAt ℝ ∞ g x) : ContDiffAt ℝ ∞ (fun p => f p - g p) x := h.sub h'
lemma cng (h : ContDiffAt ℝ ∞ f x) : ContDiffAt ℝ ∞ (fun p => -f p) x := h.neg
lemma cml (h : ContDiffAt ℝ ∞ f x) (h' : ContDiffAt ℝ ∞ g x) : ContDiffAt ℝ ∞ (fun p => f p * g p) x := h.mul h'
lemma ckm (c : Al) (h : ContDiffAt ℝ ∞ f x) : ContDiffAt ℝ ∞ (fun p => c * f p) x := (contDiffAt_const (c := c)).mul h
lemma ckr (c : ℝ) (h : ContDiffAt ℝ ∞ a x) : ContDiffAt ℝ ∞ (fun p => c * a p) x := (contDiffAt_const (c := c)).mul h
lemma cdv (c : ℝ) (h : ContDiffAt ℝ ∞ a x) : ContDiffAt ℝ ∞ (fun p => a p / c) x := h.div_const c
lemma civ (h : ContDiffAt ℝ ∞ a x) (z : a x ≠ 0) : ContDiffAt ℝ ∞ (fun p => (a p)⁻¹) x := h.inv z
end
lemma c0u : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => p.1) (u, v) := contDiffAt_fst
lemma cT : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => p.2 0 + p.1 • p.2 1) (u, v) := cad (c2nd v 0) (ca (c0u v) (c2nd v 1))
lemma cY : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => Yv p.1 p.2) (u, v) := csb (csb (cT v) (c2nd v 2)) (ca (ckr 2 (c0u v)) (c2nd v 3))
include n h
lemma cG : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => Gv p.1 p.2) (u, v) := by
  have a := civ (ckr 2 (c1st v (c_eu n h))) (mul_ne_zero two_ne_zero (eu_p h.le).ne')
  have b := ca (cdv 2 (c1st v (c_qu n h))) (ckm (Wa * Wa) (cY v))
  have c := ca (ckr 2 (c1st v (c_m0 n h))) (cT v)
  exact ca a (cad (csb (cad (cng b) c) (ck (1 / 4) (c2nd v 5))) (c2nd v 4))
lemma cP0 : ContDiffAt ℝ ∞ P0 (u, v) := ck (1 / 2) (cad (c2nd v 1) (cG n h v))
lemma cP1 : ContDiffAt ℝ ∞ P1 (u, v) := by
  have a : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => -(2 * p.1)⁻¹) (u, v) := (civ (ckr 2 (c0u v)) (mul_ne_zero two_ne_zero h.ne')).neg
  exact ca a (cad (ck 7 (c2nd v 1)) (cG n h v))
lemma cTh : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => Th p.1 * p.2 2) (u, v) := cml (c1st v (c_Th n h)) (c2nd v 2)
omit n in
lemma cu : ContDiffAt ℝ ∞ (fun p : ℝ × (Fin 6 → Al) => p.1⁻¹) (u, v) := civ (c0u v) h.ne'
lemma cP3 : ContDiffAt ℝ ∞ P3 (u, v) := by
  have a := ca (cdv 4 (c1st v (c_ku n h))) (cY v)
  have b := ca (civ (c1st v (c_qu n h)) (qu_p h.le).ne') (cTh n h v)
  exact ca (cu h v) (csb (cad a b) (ck (7 / 2) (c2nd v 3)))
lemma cP4 : ContDiffAt ℝ ∞ P4 (u, v) := by
  have a := ca (ckr 4 (c1st v (c_m1 n h))) (cT v)
  exact ca (cu h v) (csb (csb (ck (1 / 2) (c2nd v 5)) a) (ck (5 / 2) (c2nd v 4)))
lemma cP5 : ContDiffAt ℝ ∞ P5 (u, v) := by
  have a := ca (ckr (-4) (c1st v (c_de n h))) (c2nd v 0)
  have b := ca (ckr 8 (c1st v (c_m0d n h))) (cT v)
  have c := ca (ckr 16 (c1st v (c_m1 n h))) (c2nd v 1)
  have d := ck 4 (ckm (Wa * Wa) (cTh n h v))
  exact cad (csb (cad a b) c) d
/-- it is smooth off the edges -/
lemma Ph_cd : ContDiffAt ℝ ∞ Ph (u, v) := by
  refine contDiffAt_pi.2 fun i => ?_
  fin_cases i
  · exact cP0 n h v
  · exact cP1 n h v
  · exact c2nd v 3
  · exact cP3 n h v
  · exact cP4 n h v
  · exact cP5 n h v
end
/-! ### the wave solves it -/
/-- off the edges, beyond the middle -/
def Uo : Set ℝ := Ioi 0 \ Zs
lemma Uo_op : IsOpen Uo := isOpen_Ioi.sdiff Zs_cl
section
variable {u : ℝ} (h : 0 < u) (w : Iw)
include h
lemma rt : √u ^ 2 = u := Real.sq_sqrt h.le
lemma Yv_e : Yv u (Vv u) w = Yt w √u (Fs w √u) := by
  have s := Real.sqrt_pos.2 h
  have := XY (w := w) s (Fs w √u); have r := rt h
  change Vv u 0 w + u * Vv u 1 w - Vv u 2 w - 2 * u * Vv u 3 w = _
  rw [Vv_e h, Vv_e h, Vv_e h, Vv_e h]
  change al w √u (Fs w √u) + u * ka' w √u (Fs w √u) - Fs w √u 2 - 2 * u * (Fs w √u 3 / (2 * √u ^ 7)) = _
  have e : 2 * u * (Fs w √u 3 / (2 * √u ^ 7)) = Fs w √u 3 / √u ^ 5 := by nth_rewrite 1 [← r]; field_simp
  rw [e]; rw [r] at this; unfold al; linarith
lemma ta_e : Vv u 0 w + u * Vv u 1 w = ta w √u (Fs w √u) := by
  have s := Real.sqrt_pos.2 h
  rw [Vv_e h, Vv_e h]; change al w √u _ + u * ((ta w √u _ - al w √u _) / √u ^ 2) = _
  rw [rt h]; field_simp; ring
lemma Gv_e : Gv u (Vv u) w = Gg w √u (Fs w √u) := by
  have Y := Yv_e h w; have T := ta_e h w
  change (2 * eu u)⁻¹ * (-(qu u / 2 * ((w : ℝ) * w * Yv u (Vv u) w)) + 2 * m0 u * (Vv u 0 w + u * Vv u 1 w) - 1 / 4 * Vv u 5 w + Vv u 4 w) = _
  rw [Y, T, Vv_e h, Vv_e h]
  change (2 * eu u)⁻¹ * (-(qu u / 2 * ((w : ℝ) * w * Yt w √u (Fs w √u))) + 2 * m0 u * ta w √u (Fs w √u) - 1 / 4 * Fs w √u 4 + Fs w √u 5 / √u ^ 5) = _
  unfold Gg qa ea; rw [rt h]; unfold qu eu; rw [inv_mul_eq_div]; congr 1; ring
omit h in
lemma sq_dr {g : ℝ → ℝ} {g' : ℝ} (h : 0 < u) (d : HasDerivAt g g' √u) : HasDerivAt (fun u => g √u) (g' / (2 * √u)) u := by
  have := HasDerivAt.comp (h₂ := g) (h := fun u => √u) u d (Real.hasDerivAt_sqrt h.ne'); exact this.congr_deriv (by ring)
lemma Vv_dw (n : u ∉ Zs) (i : Fin 6) : HasDerivAt (fun u => Vv u i w) (Ph (u, Vv u) i w) u := by
  have s := Real.sqrt_pos.2 h; have r := rt h
  have n' : √u ^ 2 ∉ Zs := by rwa [r]
  have d := fun i => Fs_d w s n' i
  have e : (fun u => Vv u i w) =ᶠ[𝓝 u] fun u => sxf w √u (Fs w √u) i := by filter_upwards [Ioi_mem_nhds h] with y hy; exact Vv_e hy i w
  refine HasDerivAt.congr_of_eventuallyEq ?_ e
  have Y := Yv_e h w; have T := ta_e h w; have G := Gv_e h w
  have v1 : Vv u 1 w = ka' w √u (Fs w √u) := Vv_e h 1 w
  have v3 : Vv u 3 w = Fs w √u 3 / (2 * √u ^ 7) := Vv_e h 3 w
  have v4 : Vv u 4 w = Fs w √u 5 / √u ^ 5 := Vv_e h 4 w
  have v2 : Vv u 2 w = Fs w √u 2 := Vv_e h 2 w
  have v5 : Vv u 5 w = Fs w √u 4 := Vv_e h 5 w
  have v0 : Vv u 0 w = al w √u (Fs w √u) := Vv_e h 0 w
  have t := Th_e h w
  fin_cases i
  · refine (sq_dr h (al_d w.2 s n' d)).congr_deriv ?_
    change _ = 1 / 2 * (Vv u 1 w + Gv u (Vv u) w); rw [G, v1]; field_simp
  · refine (sq_dr h (ka_d w.2 s n' d)).congr_deriv ?_
    change _ = -(2 * u)⁻¹ * (7 * Vv u 1 w + Gv u (Vv u) w); rw [G, v1, show (2 * u)⁻¹ = (2 * √u ^ 2)⁻¹ by rw [r]]; field_simp
  · refine (sq_dr h (be_d s d)).congr_deriv ?_
    change _ = Vv u 3 w; rw [v3]; field_simp
  · refine (sq_dr h (B_d s d)).congr_deriv ?_
    change _ = u⁻¹ * (ku u / 4 * Yv u (Vv u) w + (qu u)⁻¹ * (Th u w * Vv u 2 w) - 7 / 2 * Vv u 3 w)
    rw [Y, v2, v3, t]
    have q : qd √u = √u * ku u := by unfold qd ku; rw [r]; ring
    have q' : qa √u = qu u := by unfold qa qu; rw [r]
    have := (qu_p h.le).ne'
    rw [q, q', r]; generalize Yt w √u (Fs w √u) = Y0; generalize th w u = t0; generalize Fs w √u 3 = f3; generalize Fs w √u 2 = f2
    generalize √u = s0 at *; subst r; field_simp; ring
  · refine (sq_dr h (om_d s d)).congr_deriv ?_
    change _ = u⁻¹ * (1 / 2 * Vv u 5 w - 4 * m1 u * (Vv u 0 w + u * Vv u 1 w) - 5 / 2 * Vv u 4 w)
    rw [T, v4, v5, r]; generalize ta w √u (Fs w √u) = Y0; generalize Fs w √u 4 = f3; generalize Fs w √u 5 = f2
    generalize √u = s0 at *; subst r; field_simp; ring
  · refine (sq_dr h (Oh_d s d)).congr_deriv ?_
    change _ = -4 * de u * Vv u 0 w + 8 * m0d u * (Vv u 0 w + u * Vv u 1 w) - 16 * m1 u * Vv u 1 w + 4 * ((w : ℝ) * w * (Th u w * Vv u 2 w))
    rw [T, v0, v1, v2, t, r]; field_simp
end
lemma Vv_c : ContinuousOn Vv (Ioi 0) := continuousOn_pi.2 Vv_ct
/-- THE WAVE SOLVES ONE LINEAR LAW OF SLOPES, for all w at once -/
theorem Vv_d {u : ℝ} (h : u ∈ Uo) : HasDerivAt Vv (Ph (u, Vv u)) u := by
  refine hasDerivAt_pi.2 fun i => ?_
  refine cur_d Uo_op (V' := fun u => Ph (u, Vv u) i) (fun u hu => ?_) (fun u hu w => Vv_dw hu.1 w hu.2 i) h
  have c : ContinuousAt (fun u => Ph (u, Vv u)) u := ContinuousAt.comp (g := Ph) (f := fun u => (u, Vv u)) (x := u) (Ph_cd hu.2 hu.1 _).continuousAt (continuousAt_id.prodMk (Vv_c.continuousAt (Ioi_mem_nhds hu.1)))
  exact (continuousAt_pi.1 c i).continuousWithinAt
/-- and so is smooth off the edges -/
theorem Vv_cd {u : ℝ} (h : u ∈ Uo) : ContDiffAt ℝ ∞ Vv u := ode_cd Uo_op (fun _ h => Vv_d h) (fun _ h => Ph_cd h.2 h.1 _) h
end LCC17
