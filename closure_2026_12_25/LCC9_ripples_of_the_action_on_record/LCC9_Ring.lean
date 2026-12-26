import LCC9_Wave
import LCC9_Box
/-! Q7 with a potential smooth in time, the frozen Q7 false in a corner, Q8, F2 to F5. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3
open LCC4 (HasD phL ph_cd qs qs0 qsi)

section
variable {c : Par} {lam : ℝ} {b q : Space} {J : Set ℝ} {d : ℝ} {u v : ℝ → ℝ} {h : ℝ → Space} {G : Rip}

lemma u_deriv (W : Wave J q d u v h G) {t : ℝ} (ht : t ∈ J) : HasDerivAt u (deriv u t) t ∧ HasDerivAt (deriv u) (deriv (deriv u) t) t :=
  ⟨((W.u2 t ht).differentiableAt (by simp)).hasDerivAt, ((cd_deriv ((W.u2 t ht).of_le two_le_inf)).differentiableAt (by simp)).hasDerivAt⟩

/-- Q7 (a), the height's equation -/
lemma ring_eq (hJ : IsOpen J) (hb : b ≠ 0) (hs : 0 < side b q) (W : Wave J q d u v h G) (O : Obeys c lam b J G) : ∀ t ∈ J, deriv (deriv u) t = -(om2 c lam b q * u t) := fun t ht => by
  have hq := side_ne hs
  have B := big_pos (c := c) hb hs
  have s0 := nb hb
  have k := clock_wave hJ hq W O t ht
  have e : (fun t => ⟪h t, dir b⟫) =ᶠ[𝓝 t] fun t => -(‖b‖ * side b q) / big c b q * deriv u t := by
    filter_upwards [hJ.mem_nhds ht] with z hz
    have := height hJ hb hq W O z hz
    field_simp; linarith
  rw [e.deriv_eq, ((u_deriv W ht).2.const_mul _).deriv] at k
  rw [om2_eq hb hs]
  field_simp at k ⊢
  linarith

lemma kept {w : ℝ} (hJ : IsOpen J) (hc : J.OrdConnected) (h1 : ∀ t ∈ J, HasDerivAt u (deriv u t) t ∧ HasDerivAt (deriv u) (deriv (deriv u) t) t) (h2 : ∀ t ∈ J, deriv (deriv u) t = -(w * u t)) :
    ∀ t ∈ J, ∀ t' ∈ J, deriv u t ^ 2 + w * u t ^ 2 = deriv u t' ^ 2 + w * u t' ^ 2 := fun t ht t' ht' => by
  have dv : ∀ t ∈ J, HasDerivAt (fun t => deriv u t ^ 2 + w * u t ^ 2) 0 t := fun t ht => by
    refine (((h1 t ht).2.fun_pow 2).fun_add (((h1 t ht).1.fun_pow 2).const_mul w)).congr_deriv ?_
    rw [h2 t ht]; simp; ring
  exact hJ.is_const_of_deriv_eq_zero hc.isPreconnected (fun t ht => (dv t ht).differentiableAt.differentiableWithinAt) (fun t ht => (dv t ht).deriv) ht ht'

/-- Q7 with one word more: the potential is smooth in time too. This is the statement that was meant -/
def Q7s : Prop := ∀ (c : Par) (lam : ℝ) (b q : Space) (J : Set ℝ) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space) (G : Rip), c.D0 < 1 → 0 ≤ lam → b ≠ 0 → ‖b‖ ≠ c.edge → IsOpen J → J.OrdConnected →
  Wave J q d u v h G → (∀ t ∈ J, ContDiffAt ℝ ∞ v t) → Obeys c lam b J G →
  (0 < side b q → 0 < om2 c lam b q ∧ (∀ t ∈ J, deriv (deriv u) t = -(om2 c lam b q * u t)) ∧ ∀ t ∈ J, ∀ t' ∈ J, u t ^ 2 ≤ u t' ^ 2 + deriv u t' ^ 2 / om2 c lam b q) ∧
  (side b q = 0 → q ≠ 0 → 0 < lam → ∀ t ∈ J, u t = 0 ∧ v t = 0 ∧ h t = 0)

lemma ring_bound (hl : 0 ≤ lam) (hJ : IsOpen J) (hc : J.OrdConnected) (hb : b ≠ 0) (hs : 0 < side b q) (W : Wave J q d u v h G) (O : Obeys c lam b J G) :
    ∀ t ∈ J, ∀ t' ∈ J, u t ^ 2 ≤ u t' ^ 2 + deriv u t' ^ 2 / om2 c lam b q := fun t ht t' ht' => by
  have w0 := om2_pos (c := c) hl hb hs
  have k := kept hJ hc (fun t ht => u_deriv W ht) (ring_eq hJ hb hs W O) t ht t' ht'
  have : om2 c lam b q * u t ^ 2 ≤ om2 c lam b q * (u t' ^ 2 + deriv u t' ^ 2 / om2 c lam b q) := by
    rw [mul_add, mul_div_cancel₀ _ w0.ne']; nlinarith [sq_nonneg (deriv u t)]
  exact le_of_mul_le_mul_left this w0

/-- crests exactly across the push: clock and flux are still, whatever the potential does in time -/
lemma still_wave (hJ : IsOpen J) (hb : b ≠ 0) (hq : q ≠ 0) (hl : 0 < lam) (hs : side b q = 0) (W : Wave J q d u v h G) (O : Obeys c lam b J G) :
    ∀ t ∈ J, u t = 0 ∧ h t = 0 ∧ (DifferentiableAt ℝ v t → v t = 0) := by
  have q2 : 0 < ‖q‖ ^ 2 := pow_pos (norm_pos_iff.2 hq) 2
  have k0 : ⟪q, dir b⟫ ≠ 0 := fun z => by unfold side at hs; rw [z] at hs; simp at hs; exact hq hs
  have r0 : 0 < ‖b‖ / carry c ‖b‖ := div_pos (nb hb) (carry_pos c (nb hb))
  have he : ∀ t ∈ J, ⟪h t, dir b⟫ = 0 := fun t ht => by
    have := height hJ hb hq W O t ht
    rw [hs, mul_zero, neg_zero, zero_mul, big, hs, mul_zero, zero_add] at this
    exact (mul_eq_zero.1 this).resolve_left (mul_pos r0 (by positivity)).ne'
  have hu : ∀ t ∈ J, u t = 0 := fun t ht => by
    have k := clock_wave hJ hq W O t ht
    have z : (fun t => ⟪h t, dir b⟫) =ᶠ[𝓝 t] fun _ => 0 := by filter_upwards [hJ.mem_nhds ht] with z hz using he z hz
    rw [z.deriv_eq, deriv_const, mul_zero, hs, mul_zero, zero_add] at k
    refine (mul_eq_zero.1 k.symm).resolve_left (mul_pos ?_ (by positivity)).ne'
    obtain ⟨_, _, _, _, _⟩ := pars c; unfold kk; positivity
  intro t ht
  have du : deriv u t = 0 := by
    have z : u =ᶠ[𝓝 t] fun _ => 0 := by filter_upwards [hJ.mem_nhds ht] with z hz using hu z hz
    rw [z.deriv_eq, deriv_const]
  obtain ⟨γ, g1, g2⟩ := push_wave hJ hq W O t ht
  rw [du, he t ht, mul_zero, mul_zero, add_zero, zero_smul, zero_add, sub_zero] at g2
  have g0 : γ = 0 := by
    have := congrArg (fun x : Space => ⟪x, dir b⟫) g2
    simp only [real_inner_smul_left, he t ht, mul_zero] at this
    exact (mul_eq_zero.1 this).resolve_right k0
  refine ⟨hu t ht, ?_, fun hv => (g1 hv).symm.trans g0⟩
  rw [g0, zero_smul] at g2
  exact (smul_eq_zero.1 g2.symm).resolve_left r0.ne'

theorem q7s : Q7s := fun c lam b q J d u v h G _ hl hb _ hJ hc W hv O =>
  ⟨fun hs => ⟨om2_pos hl hb hs, ring_eq hJ hb hs W O, ring_bound hl hJ hc hb hs W O⟩,
   fun hs hq hl' t ht => by obtain ⟨a, b, c⟩ := still_wave hJ hb hq hl' hs W O t ht; exact ⟨a, c ((hv t ht).differentiableAt (by simp)), b⟩⟩
end

/-! ### building waves -/
section
/-- a ripple all of whose fields are smooth everywhere -/
structure Smooth (G : Rip) : Prop where
  T : ContDiff ℝ ∞ G.T
  Y : ContDiff ℝ ∞ G.Y
  P : ContDiff ℝ ∞ G.P

variable (q : Space) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space)
/-- the wave with the heights u, v, h -/
noncomputable def mk : Rip := ⟨cw q d u, sw q d v, fun e => Real.cos (phase q e + d) • h (e 0)⟩
variable {q d u v h}
lemma mk_wave (hu : ContDiff ℝ ∞ u) (hh : ContDiff ℝ ∞ h) (J : Set ℝ) : Wave J q d u v h (mk q d u v h) :=
  ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => hu.contDiffAt, fun _ _ => hh.contDiffAt⟩
lemma ph_cd' : ContDiff ℝ ∞ fun e => phase q e + d := (ph_cd q).add contDiff_const
lemma mk_smooth (hu : ContDiff ℝ ∞ u) (hv : ContDiff ℝ ∞ v) (hh : ContDiff ℝ ∞ h) : Smooth (mk q d u v h) where
  T := (hu.comp (contDiff_apply ℝ ℝ (0 : Fin 4))).mul ph_cd'.cos
  Y := (hv.comp (contDiff_apply ℝ ℝ (0 : Fin 4))).mul ph_cd'.sin
  P := ph_cd'.cos.smul (hh.comp (contDiff_apply ℝ ℝ (0 : Fin 4)))

lemma mk_T0 (hu : ContDiff ℝ ∞ u) (e : Event) : D 0 (mk q d u v h).T e = cw q d (deriv u) e := (cw_t (hu.differentiable (by simp) _).hasDerivAt).v
lemma mk_Y (hv : ContDiff ℝ ∞ v) (e : Event) : grad (mk q d u v h).Y e = (v (e 0) * Real.cos (phase q e + d)) • q := by
  ext i; simp only [grad, PiLp.smul_apply, smul_eq_mul]; erw [(sw_x (hv.differentiable (by simp) _) i).v]; unfold cw; ring
lemma mk_spread (hh : ContDiff ℝ ∞ h) (e : Event) : spread (mk q d u v h).P e = -⟪q, h (e 0)⟫ * Real.sin (phase q e + d) := by
  have p : ∀ i : Fin 3, D i.succ (fun z => (mk q d u v h).P z i) e = -(q i) * h (e 0) i * Real.sin (phase q e + d) := fun i => by
    have : (fun z => (mk q d u v h).P z i) = cw q d fun t => h t i := by funext z; simp [mk, cw]; ring
    rw [this, (cw_x (h_i (J := univ) (fun t _ => hh.contDiffAt) i _ trivial) i).v, sw]; ring
  unfold spread; simp only [p]; rw [dot, Fin.sum_univ_three, Fin.sum_univ_three]; ring
lemma mk_Pn (hh : ContDiff ℝ ∞ h) (n : Space) (e : Event) : D 0 (fun z => ⟪(mk q d u v h).P z, n⟫) e = cw q d (deriv fun t => ⟪h t, n⟫) e := by
  have : (fun z => ⟪(mk q d u v h).P z, n⟫) = cw q d fun t => ⟪h t, n⟫ := by funext z; simp only [mk, cw, real_inner_smul_left]; ring
  rw [this, (cw_t (h_n (J := univ) (fun t _ => hh.contDiffAt) n _ trivial).hasDerivAt).v]

variable {c : Par} {lam : ℝ} {b : Space}
/-- three relations between the heights make a wave that obeys -/
lemma mk_obeys (hu : ContDiff ℝ ∞ u) (hv : ContDiff ℝ ∞ v) (hh : ContDiff ℝ ∞ h) (h1 : ∀ t, ⟪q, h t⟫ = 0)
    (h2 : ∀ t, v t • q = (‖b‖ * deriv u t + stiff c ‖b‖ * ⟪h t, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (h t - ⟪h t, dir b⟫ • dir b))
    (h3 : ∀ t, ‖b‖ * deriv (fun t => ⟪h t, dir b⟫) t = (carry c ‖b‖ * ‖b‖ * side b q + kk c lam * ‖q‖ ^ 4) * u t) : Obeys c lam b univ (mk q d u v h) where
  charge e _ := by rw [mk_spread hh, h1]; ring
  push e _ := by
    rw [mk_Y hv, mk_T0 hu, mul_comm, ← smul_smul, h2]
    have : (mk q d u v h).P e = Real.cos (phase q e + d) • h (e 0) := rfl
    rw [this, real_inner_smul_left]; unfold cw; module
  clock e _ := by
    have du : ∀ t ∈ (univ : Set ℝ), DifferentiableAt ℝ u t := fun t _ => hu.differentiable (by simp) t
    have hT : ∀ e : Event, e 0 ∈ (univ : Set ℝ) → (mk q d u v h).T e = cw q d u e := fun _ _ => rfl
    rw [mk_Pn hh, cw_lap3 isOpen_univ du hT e trivial, cw_lapB isOpen_univ du hT b e trivial, cw_lap6 isOpen_univ du hT e trivial]
    have := h3 (e 0)
    unfold side kk at this; unfold cw
    linear_combination Real.cos (phase q e + d) * this

/-- potential and flux that go with the clock's height -/
noncomputable def vv (c : Par) (b q : Space) (u : ℝ → ℝ) (t : ℝ) : ℝ := ‖b‖ ^ 2 / carry c ‖b‖ * ⟪q, dir b⟫ / big c b q * deriv u t
noncomputable def hh (c : Par) (b q : Space) (u : ℝ → ℝ) (t : ℝ) : Space := deriv u t • ((-(‖b‖ * side b q) / big c b q) • dir b + (‖b‖ * ⟪q, dir b⟫ / big c b q) • (q - ⟪q, dir b⟫ • dir b))

lemma du_cd (hu : ContDiff ℝ ∞ u) : ContDiff ℝ ∞ (deriv u) := (contDiff_infty_iff_deriv.1 hu).2
lemma hh_n (hb : b ≠ 0) (t : ℝ) : ⟪hh c b q u t, dir b⟫ = -(‖b‖ * side b q) / big c b q * deriv u t := by
  unfold hh; simp only [real_inner_smul_left, inner_add_left, inner_sub_left, dir_self hb]; ring

/-- every height with u'' = -om2 u makes a wave, whatever the sign of lam -/
lemma wave_there (hb : b ≠ 0) (hs : 0 < side b q) (hu : ContDiff ℝ ∞ u) (H : ∀ t, deriv (deriv u) t = -(om2 c lam b q * u t)) :
    Smooth (mk q d u (vv c b q u) (hh c b q u)) ∧ Obeys c lam b univ (mk q d u (vv c b q u) (hh c b q u)) ∧ Wave univ q d u (vv c b q u) (hh c b q u) (mk q d u (vv c b q u) (hh c b q u)) := by
  have cv : ContDiff ℝ ∞ (vv c b q u) := contDiff_const.mul (du_cd hu)
  have ch : ContDiff ℝ ∞ (hh c b q u) := (du_cd hu).smul contDiff_const
  have B := (big_pos (c := c) hb hs).ne'
  have s0 := (nb hb).ne'; have p0 := (carry_pos c (nb hb)).ne'
  refine ⟨mk_smooth hu cv ch, mk_obeys hu cv ch (fun t => ?_) (fun t => ?_) (fun t => ?_), mk_wave hu ch univ⟩
  · unfold hh; simp only [real_inner_smul_right, inner_add_right, inner_sub_right, real_inner_self_eq_norm_sq]
    unfold side; ring
  · rw [hh_n hb]
    have e1 : ‖b‖ * deriv u t + stiff c ‖b‖ * (-(‖b‖ * side b q) / big c b q * deriv u t) = vv c b q u t * ⟪q, dir b⟫ := by
      unfold vv; field_simp; unfold big; field_simp; ring
    have e2 : hh c b q u t - (-(‖b‖ * side b q) / big c b q * deriv u t) • dir b = (deriv u t * (‖b‖ * ⟪q, dir b⟫ / big c b q)) • (q - ⟪q, dir b⟫ • dir b) := by unfold hh; module
    rw [e1, e2, smul_smul]
    have e3 : ‖b‖ / carry c ‖b‖ * (deriv u t * (‖b‖ * ⟪q, dir b⟫ / big c b q)) = vv c b q u t := by unfold vv; field_simp
    rw [e3]; module
  · have e : (fun t => ⟪hh c b q u t, dir b⟫) = fun t => -(‖b‖ * side b q) / big c b q * deriv u t := funext fun t => hh_n hb t
    rw [e, (((du_cd hu).differentiable (by simp) t).hasDerivAt.const_mul _).deriv, H, om2_eq hb hs]
    have := hs.ne'; field_simp
end

/-! ### sums of ripples -/
section
variable {m : ℕ} {G : Fin m → Rip}
lemma D_sum {F : Fin m → Event → ℝ} (h : ∀ j, ContDiff ℝ ∞ (F j)) (c : Fin 4) : (D c fun z => ∑ j, F j z) = fun e => ∑ j, D c (F j) e := funext fun _ =>
  (HasD.sum Finset.univ fun j => HasD.of (h j).contDiffAt).v
lemma D_cd {F : Event → ℝ} (h : ContDiff ℝ ∞ F) (c : Fin 4) : ContDiff ℝ ∞ (D c F) := (h.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const
/-- the sum -/
noncomputable def all (G : Fin m → Rip) : Rip := ⟨fun e => ∑ j, (G j).T e, fun e => ∑ j, (G j).Y e, fun e => ∑ j, (G j).P e⟩
lemma lap_sum {F : Fin m → Event → ℝ} (h : ∀ j, ContDiff ℝ ∞ (F j)) : (lap fun z => ∑ j, F j z) = fun e => ∑ j, lap (F j) e := by
  funext e; unfold lap; simp only [D_sum h, D_sum fun j => D_cd (h j) _]; exact Finset.sum_comm
lemma lapB_sum (b : Space) {F : Fin m → Event → ℝ} (h : ∀ j, ContDiff ℝ ∞ (F j)) (e : Event) : lapB b (fun z => ∑ j, F j z) e = ∑ j, lapB b (F j) e := by
  unfold lapB; simp only [D_sum h, D_sum fun j => D_cd (h j) _, Fin.sum_univ_three, Finset.mul_sum, Finset.sum_add_distrib]
lemma lap_cd {F : Event → ℝ} (h : ContDiff ℝ ∞ F) : ContDiff ℝ ∞ (lap F) := ContDiff.sum fun i _ => D_cd (D_cd h _) _
lemma grad_sum {F : Fin m → Event → ℝ} (h : ∀ j, ContDiff ℝ ∞ (F j)) (e : Event) : grad (fun z => ∑ j, F j z) e = ∑ j, grad (F j) e := by
  ext i; simp only [grad, D_sum h]; simp

lemma all_smooth (h : ∀ j, Smooth (G j)) : Smooth (all G) := 
  ⟨ContDiff.sum (s := Finset.univ) fun j _ => (h j).T, ContDiff.sum (s := Finset.univ) fun j _ => (h j).Y, ContDiff.sum (s := Finset.univ) fun j _ => (h j).P⟩
lemma all_obeys {c : Par} {lam : ℝ} {b : Space} (h : ∀ j, Smooth (G j)) (O : ∀ j, Obeys c lam b univ (G j)) : Obeys c lam b univ (all G) where
  charge e _ := by
    have p : ∀ i : Fin 3, D i.succ (fun z => (all G).P z i) e = ∑ j, D i.succ (fun z => (G j).P z i) e := fun i => by
      have : (fun z => (all G).P z i) = fun z => ∑ j, (G j).P z i := by funext z; simp [all]
      rw [this, D_sum fun j => (contDiff_euclidean.1 (h j).P) i]
    unfold spread; simp only [p]; rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun j _ => (O j).charge e trivial
  push e _ := by
    have k := fun j => (O j).push e trivial
    have t : D 0 (all G).T e = ∑ j, D 0 (G j).T e := congrFun (D_sum (fun j => (h j).T) 0) e
    have g : grad (all G).Y e = ∑ j, grad (G j).Y e := grad_sum (fun j => (h j).Y) e
    rw [g, Finset.sum_congr rfl fun j _ => k j, t]
    simp only [all, sum_inner, Finset.sum_add_distrib, ← Finset.sum_smul, ← Finset.smul_sum, Finset.sum_sub_distrib, Finset.mul_sum]
  clock e _ := by
    have k := fun j => (O j).clock e trivial
    have a : D 0 (fun z => ⟪(all G).P z, dir b⟫) e = ∑ j, D 0 (fun z => ⟪(G j).P z, dir b⟫) e := by
      have : (fun z => ⟪(all G).P z, dir b⟫) = fun z => ∑ j, ⟪(G j).P z, dir b⟫ := by funext z; simp only [all, sum_inner]
      rw [this, D_sum fun j => (h j).P.inner ℝ contDiff_const]
    have l1 : lap (all G).T = fun e => ∑ j, lap (G j).T e := lap_sum fun j => (h j).T
    have l2 : lapB b (all G).T e = ∑ j, lapB b (G j).T e := lapB_sum b (fun j => (h j).T) e
    have l3 : lap (lap (all G).T) e = ∑ j, lap (lap (G j).T) e := by rw [l1]; exact congrFun (lap_sum fun j => lap_cd (h j).T) e
    rw [a, l2, l3, l1, ← Finset.sum_sub_distrib, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_eq_zero fun j _ => k j
end

/-- the height of a ringing wave -/
noncomputable def tone (w A B t : ℝ) : ℝ := A * Real.cos (w * t) + B / w * Real.sin (w * t)
lemma tone_cd (w A B : ℝ) : ContDiff ℝ ∞ (tone w A B) := by unfold tone; fun_prop
lemma tone_d {w : ℝ} (hw : w ≠ 0) (A B : ℝ) : deriv (tone w A B) = tone w B (-(w ^ 2 * A)) := by
  funext t
  have l : HasDerivAt (fun t : ℝ => w * t) w t := by simpa using (hasDerivAt_id t).const_mul w
  have := (l.cos.const_mul A).fun_add (l.sin.const_mul (B / w))
  unfold tone; rw [this.deriv]; field_simp; ring
lemma tone_dd {w : ℝ} (hw : w ≠ 0) (A B t : ℝ) : deriv (deriv (tone w A B)) t = -(w ^ 2 * tone w A B t) := by
  rw [tone_d hw, tone_d hw]; unfold tone; field_simp; ring
lemma tone_le (w A B t : ℝ) : |tone w A B t| ≤ √(A ^ 2 + (B / w) ^ 2) := by
  refine Real.abs_le_sqrt ?_
  unfold tone
  nlinarith [Real.sin_sq_add_cos_sq (w * t), sq_nonneg (A * Real.sin (w * t) - B / w * Real.cos (w * t))]

theorem q8 : Q8 := fun c lam b m q d A B _ hl hb hs => by
  let w : Fin m → ℝ := fun j => √(om2 c lam b (q j))
  have w0 : ∀ j, 0 < w j := fun j => Real.sqrt_pos.2 (om2_pos hl hb (hs j))
  have w2 : ∀ j, w j ^ 2 = om2 c lam b (q j) := fun j => Real.sq_sqrt (om2_pos hl hb (hs j)).le
  let u : Fin m → ℝ → ℝ := fun j => tone (w j) (A j) (B j)
  let G : Fin m → Rip := fun j => mk (q j) (d j) (u j) (vv c b (q j) (u j)) (hh c b (q j) (u j))
  have k := fun j => wave_there (c := c) (lam := lam) (d := d j) hb (hs j) (tone_cd (w j) (A j) (B j)) fun t => by rw [tone_dd (w0 j).ne', w2]
  have s := all_smooth (G := G) fun j => (k j).1
  refine ⟨all G, s.T, s.Y, s.P, all_obeys (fun j => (k j).1) fun j => (k j).2.1, fun e e0 => ⟨?_, ?_⟩, fun e => ?_⟩
  · show ∑ j, (G j).T e = _
    refine Finset.sum_congr rfl fun j _ => ?_
    show cw (q j) (d j) (u j) e = _
    simp [cw, u, tone, e0]
  · have : D 0 (all G).T e = ∑ j, D 0 (G j).T e := congrFun (D_sum (fun j => (k j).1.T) 0) e
    rw [this]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [mk_T0 (tone_cd _ _ _), cw, tone_d (w0 j).ne', e0]; simp [tone]
  · show |∑ j, (G j).T e| ≤ _
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    show |cw (q j) (d j) (u j) e| ≤ _
    rw [cw, abs_mul]
    refine (mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)).trans ?_
    have := tone_le (w j) (A j) (B j) (e 0)
    rwa [div_pow, w2] at this

/-! ### the altered statements -/
/-- a pull of 2 along x, a wave aslant -/
noncomputable def bx : Space := EuclideanSpace.single 0 2
noncomputable def qx : Space := WithLp.toLp 2 ![1, 1, 0]
lemma bx_norm : ‖bx‖ = 2 := by simp [bx]
lemma bx0 : bx ≠ 0 := norm_pos_iff.1 (by rw [bx_norm]; norm_num)
lemma bx_dir : dir bx = EuclideanSpace.single 0 1 := by unfold dir; rw [bx_norm]; ext i; fin_cases i <;> simp [bx]
lemma qx_k : ⟪qx, dir bx⟫ = 1 := by rw [bx_dir, dot, Fin.sum_univ_three]; simp [qx]
lemma qx_norm : ‖qx‖ ^ 2 = 2 := by rw [← sumsq, Fin.sum_univ_three]; simp [qx]; norm_num
lemma qx_side : side bx qx = 1 := by unfold side; rw [qx_k, qx_norm]; norm_num
lemma ex_edge : ex.edge = 1 := by unfold Par.edge ex; norm_num
lemma ex_D0 : ex.D0 < 1 := by unfold ex; norm_num
lemma off : ‖bx‖ ≠ ex.edge := by rw [bx_norm, ex_edge]; norm_num
lemma exp_big (B : ℝ) : ¬ ∀ t : ℝ, |Real.exp t| ≤ B := fun h => by
  have := h |B|; rw [abs_of_pos (Real.exp_pos _)] at this
  linarith [Real.add_one_le_exp |B|, le_abs_self B]
lemma exp_dd (t : ℝ) : deriv (deriv Real.exp) t = Real.exp t := by simp

/-- a negative lam makes this wave grow as e^t -/
theorem f2 : ¬ F2 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have p0 := carry_pos ex (nb bx0); have B := big_pos (c := ex) bx0 hs
  obtain ⟨hG, _, _, _, hpi⟩ := pars ex
  let k : ℝ := (-(‖bx‖ ^ 2 * side bx qx / big ex bx qx) - carry ex ‖bx‖ * ‖bx‖ * side bx qx) / ‖qx‖ ^ 4
  have q4 : ‖qx‖ ^ 4 ≠ 0 := by rw [show 4 = 2 * 2 from rfl, pow_mul, qx_norm]; norm_num
  have kq : kk ex (8 * Real.pi * ex.G * k) = k := by unfold kk; field_simp
  have o : om2 ex (8 * Real.pi * ex.G * k) bx qx = -1 := by
    have s1 := hs.ne'; have n1 := (nb bx0).ne'; have B1 := B.ne'
    rw [om2_eq bx0 hs, kq]
    have : k * ‖qx‖ ^ 4 = -(‖bx‖ ^ 2 * side bx qx / big ex bx qx) - carry ex ‖bx‖ * ‖bx‖ * side bx qx := div_mul_cancel₀ _ q4
    rw [this]; field_simp; ring
  obtain ⟨_, b, c⟩ := wave_there (c := ex) (lam := 8 * Real.pi * ex.G * k) (d := 0) bx0 hs Real.contDiff_exp fun t => by rw [o, exp_dd]; ring
  obtain ⟨M, hM⟩ := h ex _ bx qx 0 _ _ _ _ ex_D0 trivial bx0 off hs (by rw [qx_k]; norm_num) c b
  exact exp_big M hM

/-- a wave of the old action that grows as e^t -/
theorem f3 : ¬ F3 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have p0 := carry_pos ex (nb bx0); have s0 := nb bx0; have K0 := stiff_pos ex ‖bx‖
  obtain ⟨hG, _, _, _, hpi⟩ := pars ex
  let P := carry ex ‖bx‖
  let m : ℝ := 1 / stiff ex ‖bx‖ + P / ‖bx‖
  have m0 : 0 < m := by have : 0 < P := p0; positivity
  let k : ℝ := (P ^ 2 / m + P * ‖bx‖) / 4
  have k0 : 0 < k := by have : 0 < P := p0; positivity
  let a : ℝ := -P / m
  let H : ℝ → Space := fun t => Real.exp t • ((a / stiff ex ‖bx‖) • dir bx + (P / ‖bx‖ * a) • (qx - dir bx))
  have cH : ContDiff ℝ ∞ H := Real.contDiff_exp.smul contDiff_const
  have cv : ContDiff ℝ ∞ fun t => a * Real.exp t := contDiff_const.mul Real.contDiff_exp
  have hn : ∀ t, ⟪H t, dir bx⟫ = Real.exp t * (a / stiff ex ‖bx‖) := fun t => by
    simp only [H, real_inner_smul_left, inner_add_left, inner_sub_left, dir_self bx0, qx_k]; ring
  have hq : ∀ t, ⟪qx, H t⟫ = -(P * Real.exp t) := fun t => by
    simp only [H, real_inner_smul_right, inner_add_right, inner_sub_right, real_inner_self_eq_norm_sq, qx_k, qx_norm]
    have : a / stiff ex ‖bx‖ + P / ‖bx‖ * a = -P := by
      have : a / stiff ex ‖bx‖ + P / ‖bx‖ * a = a * m := by simp only [m]; ring
      rw [this]; exact div_mul_cancel₀ _ m0.ne'
    linear_combination Real.exp t * this
  let G := mk qx 0 Real.exp (fun t => a * Real.exp t) H
  have de : deriv Real.exp = Real.exp := Real.deriv_exp
  have dv : deriv (fun t => a * Real.exp t) = fun t => a * Real.exp t := by funext t; simp
  have du : ∀ t ∈ (univ : Set ℝ), DifferentiableAt ℝ Real.exp t := fun t _ => Real.differentiableAt_exp
  have hT : ∀ e : Event, e 0 ∈ (univ : Set ℝ) → G.T e = cw qx 0 Real.exp e := fun _ _ => rfl
  have T0 : D 0 G.T = cw qx 0 Real.exp := funext fun e => by rw [mk_T0 Real.contDiff_exp, de]
  have gT : ∀ e, ⟪grad (D 0 G.T) e, dir bx⟫ = -sw qx 0 Real.exp e := fun e => by
    have : grad (D 0 G.T) e = (-sw qx 0 Real.exp e) • qx := by
      ext i; simp only [grad, PiLp.smul_apply, smul_eq_mul, T0]; rw [(cw_x Real.differentiableAt_exp i).v]; ring
    rw [this, real_inner_smul_left, qx_k, mul_one]
  have Y0 : D 0 G.Y = sw qx 0 fun t => a * Real.exp t := funext fun e => by
    have := (sw_t (q := qx) (d := 0) (e := e) (φ' := deriv fun t => a * Real.exp t) ((cv.differentiable (by simp) (e 0)).hasDerivAt)).v
    rw [dv] at this; exact this
  have gY : ∀ e, ⟪grad (D 0 G.Y) e, dir bx⟫ = cw qx 0 (fun t => a * Real.exp t) e := fun e => by
    have : grad (D 0 G.Y) e = (cw qx 0 (fun t => a * Real.exp t) e) • qx := by
      ext i; simp only [grad, PiLp.smul_apply, smul_eq_mul, Y0]; rw [(sw_x (cv.differentiable (by simp) (e 0)) i).v]; ring
    rw [this, real_inner_smul_left, qx_k, mul_one]
  have O : Old ex (8 * Real.pi * ex.G * k) bx univ G := {
    charge := fun e _ => by rw [mk_spread cH, hq, gT]; unfold sw; ring
    push := fun e _ => by
      rw [mk_Y cv]
      have : G.P e = Real.cos (phase qx e + 0) • H (e 0) := rfl
      rw [this, real_inner_smul_left, hn]
      have e1 : H (e 0) - (Real.exp (e 0) * (a / stiff ex ‖bx‖)) • dir bx = (Real.exp (e 0) * (P / ‖bx‖ * a)) • (qx - dir bx) := by simp only [H]; module
      have e2 : Real.cos (phase qx e + 0) • H (e 0) - (Real.cos (phase qx e + 0) * (Real.exp (e 0) * (a / stiff ex ‖bx‖))) • dir bx
          = Real.cos (phase qx e + 0) • (H (e 0) - (Real.exp (e 0) * (a / stiff ex ‖bx‖)) • dir bx) := by module
      rw [e2, e1, smul_smul, smul_smul]
      have e3 : ‖bx‖ / carry ex ‖bx‖ * (Real.cos (phase qx e + 0) * (Real.exp (e 0) * (P / ‖bx‖ * a))) = a * Real.exp (e 0) * Real.cos (phase qx e + 0) := by
        show ‖bx‖ / P * _ = _; have : P ≠ 0 := p0.ne'; field_simp
      have e4 : stiff ex ‖bx‖ * (Real.cos (phase qx e + 0) * (Real.exp (e 0) * (a / stiff ex ‖bx‖))) = a * Real.exp (e 0) * Real.cos (phase qx e + 0) := by field_simp
      have e5 : ‖bx‖ / carry ex ‖bx‖ * Real.cos (phase qx e + 0) * (Real.exp (e 0) * (P / ‖bx‖ * a)) = a * Real.exp (e 0) * Real.cos (phase qx e + 0) := by rw [mul_assoc, e3]
      rw [e5, e4]; module
    clock := fun e _ => by
      rw [gY, cw_lapB isOpen_univ du hT bx e trivial, cw_lap6 isOpen_univ du hT e trivial, qx_k]
      have kq : 8 * Real.pi * ex.G * k / (8 * Real.pi * ex.G) = k := by field_simp
      have q4 : ‖qx‖ ^ 4 = 4 := by rw [show 4 = 2 * 2 from rfl, pow_mul, qx_norm]; norm_num
      have e1 : P * a - P * ‖bx‖ + k * 4 = 0 := by simp only [k, a]; ring
      rw [kq, q4]; unfold cw
      linear_combination (Real.exp (e 0) * Real.cos (phase qx e + 0)) * e1 }
  obtain ⟨M, hM⟩ := h ex _ bx qx 0 _ _ _ _ ex_D0 (show (0 : ℝ) < _ by positivity) bx0 off hs (by rw [qx_k]; norm_num) (mk_wave Real.contDiff_exp cH univ) O
  exact exp_big M hM

/-- the tilt counts -/
theorem f4 : ¬ F4 := fun h => by
  have hs : 0 < side bx qx := by rw [qx_side]; norm_num
  have w0 := om2_pos (c := ex) (lam := 1) (by norm_num) bx0 hs
  have w1 : √(om2 ex 1 bx qx) ≠ 0 := (Real.sqrt_pos.2 w0).ne'
  have w2 : √(om2 ex 1 bx qx) ^ 2 = om2 ex 1 bx qx := Real.sq_sqrt w0.le
  obtain ⟨_, b, c⟩ := wave_there (c := ex) (lam := 1) (d := 0) bx0 hs (tone_cd (√(om2 ex 1 bx qx)) 1 0) fun t => by rw [tone_dd w1, w2]
  have k := h ex 1 bx qx 0 _ _ _ _ ex_D0 (by norm_num) bx0 off hs c b 0
  have t0 : tone (√(om2 ex 1 bx qx)) 1 0 0 = 1 := by simp [tone]
  rw [tone_dd w1, w2, t0, om2] at k
  have p := carry_pos ex (nb bx0); have s := stiff_pos ex ‖bx‖; have n := nb bx0
  have : 0 < ⟪qx, dir bx⟫ ^ 2 + carry ex ‖bx‖ * stiff ex ‖bx‖ / ‖bx‖ * side bx qx := by positivity
  nlinarith

/-- without lam the clock can be bent along the push at no cost -/
theorem f5 : ¬ F5 := fun h => by
  have s0 : side bx (dir bx) = 0 := by unfold side; rw [dir_self bx0, dir_norm bx0]; norm_num
  have q0 : dir bx ≠ 0 := norm_pos_iff.1 (by rw [dir_norm bx0]; norm_num)
  have O : Obeys ex 0 bx univ (mk (dir bx) 0 (fun _ => 1) (fun _ => 0) fun _ => 0) :=
    mk_obeys contDiff_const contDiff_const contDiff_const (fun t => by simp) (fun t => by simp) fun t => by simp [s0, kk]
  have := h ex bx (dir bx) 0 (fun _ => 1) (fun _ => 0) (fun _ => 0) _ ex_D0 bx0 off s0 q0 (mk_wave contDiff_const contDiff_const univ) O 0
  norm_num at this

/-- THE FROZEN Q7 IS FALSE, in a corner: it does not ask the potential to be smooth in time, and a potential that is there at one instant only passes the equations, whose slopes do not see it -/
theorem not_q7 : ¬ Q7 := fun h => by
  have s0 : side bx (dir bx) = 0 := by unfold side; rw [dir_self bx0, dir_norm bx0]; norm_num
  have q0 : dir bx ≠ 0 := norm_pos_iff.1 (by rw [dir_norm bx0]; norm_num)
  let v : ℝ → ℝ := fun t => if t = 0 then 1 else 0
  let G : Rip := ⟨fun _ => 0, sw (dir bx) 0 v, fun _ => 0⟩
  have hY : ∀ (e : Event) (i : Fin 3), D i.succ G.Y e = 0 := fun e i => by
    by_cases hd : DifferentiableAt ℝ G.Y e
    · by_cases e0 : e 0 = 0
      · -- along a line that leaves the instant the potential is nothing
        have l1 : ∀ w : Event, w 0 ≠ 0 → fderiv ℝ G.Y e w = 0 := fun w hw => by
          have a : HasDerivAt (fun s : ℝ => e + s • w) w 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const w).const_add e
          have b : HasFDerivAt G.Y (fderiv ℝ G.Y e) (e + (0 : ℝ) • w) := by simpa using hd.hasFDerivAt
          have k := b.comp_hasDerivAt (0 : ℝ) a
          have z : ∀ s : ℝ, s ≠ 0 → G.Y (e + s • w) = 0 := fun s hs => by simp [G, sw, v, e0, hs, hw]
          have c0 : G.Y e = 0 := by
            have c1 : Tendsto (fun s : ℝ => G.Y (e + s • w)) (𝓝[≠] 0) (𝓝 (G.Y e)) := by
              have := k.continuousAt.tendsto; simp only [Function.comp_def, zero_smul, add_zero] at this; exact this.mono_left nhdsWithin_le_nhds
            have c2 : Tendsto (fun s : ℝ => G.Y (e + s • w)) (𝓝[≠] 0) (𝓝 0) := tendsto_const_nhds.congr' (by filter_upwards [self_mem_nhdsWithin] with s hs using (z s hs).symm)
            exact tendsto_nhds_unique c1 c2
          have f0 : (G.Y ∘ fun s : ℝ => e + s • w) = fun _ => 0 := funext fun s => by
            by_cases hs : s = 0
            · simp [hs, c0]
            · exact z s hs
          rw [f0] at k; exact k.unique (hasDerivAt_const _ _)
        have x1 := l1 (Pi.single 0 1 + Pi.single i.succ 1) (by simp [(Fin.succ_ne_zero i).symm])
        have x2 := l1 (Pi.single 0 1) (by simp)
        rw [map_add, x2, zero_add] at x1; exact x1
      · have : G.Y =ᶠ[𝓝 e] fun _ => 0 := by
          filter_upwards [(isOpen_ne.preimage (continuous_apply (0 : Fin 4))).mem_nhds e0] with z hz
          have hz : z 0 ≠ 0 := hz
          simp [G, sw, v, hz]
        unfold D; rw [this.fderiv_eq]; simp
    · unfold D; rw [fderiv_zero_of_not_differentiableAt hd]; rfl
  have z0 : ∀ (c : Fin 4) (e : Event), D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c e => by unfold D; simp
  have O : Obeys ex 1 bx univ G := {
    charge := fun e _ => by simp only [spread, G]; exact Finset.sum_eq_zero fun i _ => z0 _ e
    push := fun e _ => by
      have : grad G.Y e = 0 := by ext i; simp only [grad]; rw [hY e i]; rfl
      rw [this]; simp [G, z0]
    clock := fun e _ => by
      have l0 : lap G.T = fun _ => 0 := funext fun e => Finset.sum_eq_zero fun i _ => by rw [show D i.succ G.T = fun _ => 0 from funext (z0 _)]; exact z0 _ e
      have l1 : lap (fun _ : Event => (0 : ℝ)) e = 0 := congrFun l0 e
      have l2 : lapB bx G.T e = 0 := Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j _ => by rw [show D j.succ G.T = fun _ => 0 from funext (z0 _), z0, mul_zero]
      have l3 : D 0 (fun z => ⟪G.P z, dir bx⟫) e = 0 := by simp only [G, inner_zero_left]; exact z0 0 e
      rw [l0, l1, l2, l3]; simp }
  have W : Wave univ (dir bx) 0 (fun _ => 0) v (fun _ => 0) G :=
    ⟨fun _ _ => by simp [G], fun _ _ => rfl, fun _ _ => by simp [G], fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const⟩
  have := ((h ex 1 bx (dir bx) univ 0 _ v _ G ex_D0 (by norm_num) bx0 off isOpen_univ ordConnected_univ W O).2 s0 q0 (by norm_num) 0 trivial).2.1
  norm_num [v] at this

end LCC9
