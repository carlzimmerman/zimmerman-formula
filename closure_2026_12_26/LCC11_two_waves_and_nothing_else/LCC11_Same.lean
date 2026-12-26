import LCC11_Statement
import LCC10_Limit
/-! S1: gravity's part with first slopes and the even clock's two terms change exactly as N sqrt(h) (R3 + k_ij k^ij - k^2). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near)
open LCC9 (spread)
open LCC10

/-! ### the slice that stands still -/
/-- the same place at the time of e -/
noncomputable def hold (t : ℝ) (z : Event) : Event := Fin.cons t fun i => z i.succ
lemma hold_self (e : Event) : hold (e 0) e = e := Fin.cons_self_tail e
lemma hold_cd (t : ℝ) : ContDiff ℝ ∞ (hold t) := contDiff_pi.2 fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · exact contDiff_const
  · exact contDiff_apply _ _ _
noncomputable def holdL : Event →L[ℝ] Event := ContinuousLinearMap.pi (Fin.cons 0 fun i : Fin 3 => ContinuousLinearMap.proj i.succ)
lemma hold_d (t : ℝ) (z : Event) : HasFDerivAt (hold t) holdL z := hasFDerivAt_pi'' fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · exact (hasFDerivAt_const t z).congr_fderiv (by ext v; simp [holdL])
  · exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) i.succ).hasFDerivAt (x := z)).congr_fderiv (by ext v; simp [holdL])
lemma holdL_s (i : Fin 3) : holdL (Pi.single i.succ 1) = Pi.single i.succ 1 := by
  funext c; refine Fin.cases ?_ (fun j => ?_) c
  · simp [holdL, (Fin.succ_ne_zero i).symm]
  · simp [holdL]
lemma holdL_0 : holdL (Pi.single 0 1) = 0 := by
  funext c; refine Fin.cases ?_ (fun j => ?_) c <;> simp [holdL]
variable {t : ℝ} {z e : Event} {F : Event → ℝ}
lemma hold_s (h : DifferentiableAt ℝ F (hold t z)) (i : Fin 3) : D i.succ (fun z => F (hold t z)) z = D i.succ F (hold t z) := by
  have k := h.hasFDerivAt.comp z (hold_d t z)
  have : D i.succ (fun z => F (hold t z)) z = _ := congrArg (fun L => L (Pi.single i.succ 1)) k.fderiv
  rw [this, ContinuousLinearMap.comp_apply, holdL_s]; rfl
lemma hold_0 (h : DifferentiableAt ℝ F (hold t z)) : D 0 (fun z => F (hold t z)) z = 0 := by
  have k := h.hasFDerivAt.comp z (hold_d t z)
  have : D 0 (fun z => F (hold t z)) z = _ := congrArg (fun L => L (Pi.single 0 1)) k.fderiv
  rw [this, ContinuousLinearMap.comp_apply, holdL_0, map_zero]

section slice
variable {h : Event → Shape} {q : Shape}
/-- what the clock's slope meets, times sqrt(h) -/
noncomputable def MM (h : Event → Shape) (i : Fin 3) (z : Event) : ℝ := √(Matrix.of (h z)).det * Fl (qi (h z)) (Fin.cons 0 fun m => sD h z m.succ) i
lemma sh_zero : sh 0 = 1 := by
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_
  · simp
  · rw [Matrix.one_apply_ne (Fin.succ_ne_zero j).symm]; simp
  · rw [Matrix.one_apply_ne (Fin.succ_ne_zero i)]; simp
  · rw [Matrix.one_apply]; simp
lemma still_slopes (hh : ∀ i j, DifferentiableAt ℝ (fun z => h z i j) z) :
    slopes (fun z => mix 1 0 (h z)) z = fun c => kb 1 (h z) 0 (fun _ => 0) (sD h z c) := by
  rw [slopes_mix (N := fun _ => 1) (V := fun _ => 0) (by simp) (fun i => by simp) hh]
  funext c
  have a : D c (fun _ : Event => (1 : ℝ)) z = 0 := (HasD.const 1).v
  have b : vD (fun _ => 0) z c = fun _ => 0 := funext fun i => (HasD.const 0).v
  rw [sh_zero, a, b]; simp
lemma Fl_tail (q : Shape) (s : Fin 4 → Shape) (i : Fin 3) : Fl q (Fin.cons 0 fun m => s m.succ) i = Fl q s i := by unfold Fl ga; simp only [Fin.cons_succ]
lemma L3_tail (q : Shape) (s : Fin 4 → Shape) : L3 q (Fin.cons 0 fun m => s m.succ) = L3 q s := by unfold L3 ga; simp only [Fin.cons_succ]

section still
variable (hh : ∀ i j, DifferentiableAt ℝ (fun z => h z i j) z) (hd : 0 < (Matrix.of (h z)).det) (hs : ∀ z i j, h z i j = h z j i) (h0 : ∀ i j, sD h z 0 i j = 0)
include hh hd hs h0
lemma still_flow (c : Fin 4) : flow (fun z => mix 1 0 (h z)) c z = (Fin.cons 0 fun i => MM h i z : Fin 4 → ℝ) c := by
  have ss : ∀ c i j, sD h z c i j = sD h z c j i := fun c i j => by unfold sD; congr 1; funext w; exact hs w i j
  have H := qi_inv hd
  have qs := qi_symm (hs z)
  have E0 : Eb (h z) (fun _ _ => 0) (sD h z 0) = fun _ _ => 0 := by funext i j; simp [Eb, h0]
  have v1 : vol (mix 1 0 (h z)) = √(Matrix.of (h z)).det := by rw [mix_vol one_pos, one_mul]
  have G : ∀ c a b, Chr (fun z => mix 1 0 (h z)) c a b z = Gam (blk (-1 ^ 2) (h z)) (fun d => kb 1 (h z) ((fun _ => 0 : Fin 4 → ℝ) d) ((fun _ _ => 0 : Fin 4 → Fin 3 → ℝ) d) (sD h z d)) c a b := fun c a b => by
    unfold Chr; rw [still_slopes hh, blk_mix]
  have k00 := g000 one_ne_zero H (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z)
  have k0s := g00s one_ne_zero H (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z)
  have kss := g0ss one_ne_zero H (hs z) (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z)
  have l00 := gs00 one_ne_zero H (hs z) qs (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z)
  have l0s := gs0s one_ne_zero H (hs z) qs (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z)
  have l0s' : ∀ i j : Fin 3, _ = _ := fun i j => (Gam_sym (hs z) ss (N := 1) (n := fun _ => 0) (v := fun _ _ => 0) i.succ j.succ 0).trans (l0s i j)
  have k0s' : ∀ j : Fin 3, _ = _ := fun j => (Gam_sym (hs z) ss (N := 1) (n := fun _ => 0) (v := fun _ _ => 0) 0 j.succ 0).trans (k0s j)
  have lss := gsss one_ne_zero H (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z)
  have gs : ∀ k i j, ga (qi (h z)) (sD h z) k i j = ga (qi (h z)) (sD h z) k j i := fun k i j => by unfold ga; congr 1; refine Finset.sum_congr rfl fun l _ => ?_; rw [ss l.succ i j]; ring
  have up0 : ∀ i j, up (qi (h z)) (fun _ _ => 0) i j = 0 := fun i j => by simp [up]
  unfold flow; simp only [G]
  rw [mix_inv one_ne_zero 0 H, v1]
  refine Fin.cases ?_ (fun i => ?_) c
  · simp only [Fin.sum_univ_succ (n := 3), k00, k0s, k0s', kss, l00, l0s, l0s', E0, up0, inm0s, PiLp.zero_apply, Fin.cons_zero]
    simp
  · simp only [Fin.sum_univ_succ (n := 3), k00, k0s, k0s', kss, l00, l0s, l0s', lss, E0, up0, inms0, inm00, inm0s, inmss, PiLp.zero_apply, Fin.cons_succ]
    have t : ∀ j, ∑ l, ga (qi (h z)) (sD h z) l j l = ∑ l, ga (qi (h z)) (sD h z) l l j := fun j => Finset.sum_congr rfl fun l _ => gs l j l
    unfold MM; rw [Fl_tail]; unfold Fl; simp only [t, Fin.sum_univ_three]; ring
lemma still_Lag : Lag (mix 1 0 (h z)) (slopes (fun z => mix 1 0 (h z)) z) = √(Matrix.of (h z)).det * L3 (qi (h z)) (sD h z) := by
  have ss : ∀ c i j, sD h z c i j = sD h z c j i := fun c i j => by unfold sD; congr 1; funext w; exact hs w i j
  have E0 : Eb (h z) (fun _ _ => 0) (sD h z 0) = fun _ _ => 0 := by funext i j; simp [Eb, h0]
  have k := Lag_kb one_ne_zero (qi_inv hd) (hs z) (qi_symm (hs z)) (n := fun _ => 0) (v := fun _ _ => 0) (s := sD h z) ss one_pos
  rw [still_slopes hh, ← blk_mix]
  refine k.trans ?_
  simp only [E0]; simp [up]
end still

lemma MM_cd (hh : ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) e) (hd : 0 < (Matrix.of (h e)).det) (i : Fin 3) : ContDiffAt ℝ ∞ (MM h i) e :=
  (cd_root hh hd).mul (cd_Fl (cd_qi hh hd) (s := fun z m => sD h z m.succ) (fun m i j => D_cd' (hh i j) m.succ (by simp)) i)

/-- THE SLICE'S OWN CURVATURE BY FIRST SLOPES, and slopes that are summed -/
lemma R3_eq (hh : ∀ᶠ z in 𝓝 e, ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) z) (hr : ∀ z, Real3 (h z)) :
    √(Matrix.of (h e)).det * R3 h e = √(Matrix.of (h e)).det * L3 (qi (h e)) (sD h e) + ∑ i : Fin 3, D i.succ (MM h i) e := by
  set k : Event → Shape := fun z => h (hold (e 0) z) with hk
  have ke : k e = h e := by simp only [hk, hold_self]
  have near : ∀ᶠ z in 𝓝 e, ∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) (hold (e 0) z) := (hold_cd (e 0)).continuous.continuousAt.eventually (by rw [hold_self]; exact hh)
  have kr : ∀ z, Real3 (k z) := fun z => hr _
  have ks : ∀ z i j, k z i j = k z j i := fun z => real_symm (kr z)
  have kc : ∀ z, (∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) (hold (e 0) z)) → ∀ i j, ContDiffAt ℝ ∞ (fun z => k z i j) z := fun z hz i j => ContDiffAt.comp (g := fun z => h z i j) z (hz i j) (hold_cd (e 0)).contDiffAt
  have d0 : ∀ z, (∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) (hold (e 0) z)) → ∀ i j, sD k z 0 i j = 0 := fun z hz i j => hold_0 (F := fun z => h z i j) ((hz i j).differentiableAt (by simp))
  have ds : ∀ z, (∀ i j, ContDiffAt ℝ ∞ (fun z => h z i j) (hold (e 0) z)) → ∀ m : Fin 3, sD k z m.succ = sD h (hold (e 0) z) m.succ := fun z hz m => by funext i j; exact hold_s (F := fun z => h z i j) ((hz i j).differentiableAt (by simp)) m
  have ne := near.self_of_nhds
  have kd := fun i j => (kc e ne i j).differentiableAt (by simp : (∞ : WithTop ℕ∞) ≠ 0)
  have g2 : ∀ a b, ContDiffAt ℝ 2 (fun z => mix 1 0 (k z) a b) e := fun a b => cd_mix1 (fun i j => (kc e ne i j).of_le (by simp)) a b
  have u := u1 (fun z => mix 1 0 (k z)) e (fun z => mix_symm _ _ (ks z)) g2 (by rw [det1]; have := real_det (kr e); linarith)
  have v1 : vol (mix 1 0 (k e)) = √(Matrix.of (k e)).det := by rw [mix_vol one_pos, one_mul]
  beta_reduce at u
  rw [v1, still_Lag kd (real_det (kr e)) ks (d0 e ne), ke, ← L3_tail] at u
  have r : R3 h e = Scal (fun z => mix 1 0 (k z)) e := rfl
  rw [r, u]
  congr 1
  · rw [← L3_tail (qi (h e)) (sD h e)]; congr 3; funext m; rw [ds e ne m, hold_self]
  · have f : ∀ c, ∀ᶠ z in 𝓝 e, flow (fun z => mix 1 0 (k z)) c z = (Fin.cons 0 fun i => MM h i (hold (e 0) z) : Fin 4 → ℝ) c := fun c => near.mono fun z hz => by
      rw [still_flow (fun i j => (kc z hz i j).differentiableAt (by simp)) (real_det (kr z)) ks (d0 z hz)]
      refine Fin.cases rfl (fun i => ?_) c
      simp only [Fin.cons_succ, MM, hk]; congr 3; funext m; exact ds z hz m
    rw [Fin.sum_univ_succ, D_near (f 0) 0]
    simp only [Fin.cons_zero, (HasD.const (c := 0) (e := e) 0).v, zero_add]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [D_near (f i.succ) i.succ]; simp only [Fin.cons_succ]
    have m := MM_cd hh.self_of_nhds (real_det (hr e)) i
    rw [hold_s (F := MM h i) (by rw [hold_self]; exact m.differentiableAt (by simp)), hold_self]
end slice

/-! ### the bending -/
section bend
variable {N : Event → ℝ} {V : Event → Space} {h : Event → Shape} {L : Event → Space}
lemma bow_eq (e : Event) (i j : Fin 3) : bow N V h e i j = Ee V h e i j / N e := by
  unfold bow Ee Eb vD sD; simp only [Fin.sum_univ_three]; ring
lemma pairs_eq {k K : Shape} {h : Shape} {s : ℝ} (hd : 0 < (Matrix.of h).det) (hk : ∀ i j, k i j = K i j - h i j * s) :
    pairs h k = ∑ i, ∑ j, up (qi h) K i j * up (qi h) K j i - (∑ i, up (qi h) K i i) ^ 2 + 4 * s * (∑ i, up (qi h) K i i) - 6 * s ^ 2 := by
  have H : ∀ i j : Fin 3, ∑ l, qi h i l * h l j = if i = j then 1 else 0 := fun i j => by
    have : Matrix.of (qi h) * Matrix.of h = 1 := Matrix.nonsing_inv_mul _ (isUnit_iff_ne_zero.2 hd.ne')
    have := congrFun (congrFun this i) j; rwa [Matrix.mul_apply, Matrix.one_apply] at this
  have e : ∀ i j, ((Matrix.of h)⁻¹ * Matrix.of k) i j = up (qi h) K i j - (if i = j then 1 else 0) * s := fun i j => by
    rw [Matrix.mul_apply, ← H i j, Finset.sum_mul]; unfold up; rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun l _ => ?_
    show qi h i l * k l j = _; rw [hk]; ring
  unfold pairs; simp only [e, Fin.sum_univ_three]
  simp only [Fin.isValue, Fin.reduceEq, ite_true, ite_false]; ring

/-- the leftover: slopes, summed -/
noncomputable def ZZ (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) (c : Fin 4) (z : Event) : ℝ := curlF N V h c z - (Fin.cons 0 fun i => N z * MM h i z : Fin 4 → ℝ) c

section at_e
variable (hN : ContDiffAt ℝ ∞ N e) (hV : ContDiffAt ℝ ∞ V e) (hh : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ h z) (p : 0 < N e) (hr : ∀ z, Real3 (h z))
include hN hV hh p hr
lemma ZZ_cd (c : Fin 4) : ContDiffAt ℝ 1 (ZZ N V h c) e := by
  have h' := fun i j => contDiffAt_pi.1 (contDiffAt_pi.1 hh.self_of_nhds i) j
  have v := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 hV i
  refine (curlF_cd hN v h' p (real_det (hr e)) c).sub ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · exact contDiffAt_const
  · exact (hN.mul (MM_cd h' (real_det (hr e)) i)).of_le (by simp)
/-- at one event -/
lemma same_at : Lag (mix (N e) (V e) (h e)) (slopes (fun z => mix (N z) (V z) (h z)) e)
      + vol (mix (N e) (V e) (h e)) * (4 * Theta (mix (N e) (V e) (h e)) (slopes (fun z => mix (N z) (V z) (h z)) e) * lift (fun z => mix (N z) (V z) (h z)) L e - 6 * lift (fun z => mix (N z) (V z) (h z)) L e ^ 2)
    = N e * √(Matrix.of (h e)).det * (R3 h e + pairs (h e) (bowk N V h L e)) + ∑ c, D c (ZZ N V h c) e := by
  have hc := hh.mono fun z hz i j => contDiffAt_pi.1 (contDiffAt_pi.1 hz i) j
  have h' := hc.self_of_nhds
  have v := fun i => (contDiffAt_piLp (p := 2) (𝕜 := ℝ)).1 hV i
  have hd := real_det (hr e)
  have H := qi_inv hd
  have hz : ∀ᶠ z in 𝓝 e, ∀ i j, h z i j = h z j i := Eventually.of_forall fun z => real_symm (hr z)
  have qs := qi_symm hz.self_of_nhds
  have r0 := (Real.sqrt_pos.2 hd).ne'
  have li : lift (fun z => mix (N z) (V z) (h z)) L e = spread L e / √(Matrix.of (h e)).det / N e := by
    unfold lift; rw [mix_lapse p _ H]; show spread L e / (√(Matrix.of (h e)).det * N e) = _; rw [div_div]
  have pa := pairs_eq (k := bowk N V h L e) (K := fun i j => Ee V h e i j / N e) (s := lift (fun z => mix (N z) (V z) (h z)) L e) hd fun i j => by rw [li, ← bow_eq]; rfl
  have u : ∀ i j, up (qi (h e)) (fun i j => Ee V h e i j / N e) i j = up (qi (h e)) (Ee V h e) i j / N e := fun i j => by unfold up; rw [Finset.sum_div]; exact Finset.sum_congr rfl fun l _ => by ring
  have z : ∑ c, D c (ZZ N V h c) e = curl N V h e - ∑ i : Fin 3, (N e * D i.succ (MM h i) e + D i.succ N e * MM h i e) := by
    have cu := fun c => (hof (c := c) ((curlF_cd hN v h' p hd c).differentiableAt (by simp))).sub
      (show HasD c (fun z => (Fin.cons 0 fun i => N z * MM h i z : Fin 4 → ℝ) c) ((Fin.cons 0 fun i : Fin 3 => N e * D i.succ (MM h i) e + D i.succ N e * MM h i e : Fin 4 → ℝ) c) e from by
        refine Fin.cases ?_ (fun i => ?_) c
        · exact HasD.const 0
        · exact hmul (HasD.of hN) (HasD.of (MM_cd h' hd i)))
    rw [curlF_eq, Finset.sum_congr rfl fun c _ => show D c (ZZ N V h c) e = _ from (cu c).v, Finset.sum_sub_distrib]
    congr 1; rw [Fin.sum_univ_succ]; simp
  have r3 := R3_eq hc hr
  have mm : ∀ i : Fin 3, D i.succ N e * MM h i e = √(Matrix.of (h e)).det * (D i.succ N e * Fl (qi (h e)) (sD h e) i) := fun i => by unfold MM; rw [Fl_tail]; ring
  rw [Lag_mix p H hd hz qs hN v h', Theta_mix p H hd hz qs hN v h', mix_vol p, pa, z]
  simp only [u, mm, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_div, mul_assoc, Fo]
  have e1 : ∑ i, ∑ j, up (qi (h e)) (Ee V h e) i j / N e * (up (qi (h e)) (Ee V h e) j i / N e) = (∑ i, ∑ j, up (qi (h e)) (Ee V h e) i j * up (qi (h e)) (Ee V h e) j i) / N e ^ 2 := by
    rw [Finset.sum_div]; refine Finset.sum_congr rfl fun i _ => ?_; rw [Finset.sum_div]; exact Finset.sum_congr rfl fun j _ => by field_simp
  rw [e1]
  have pn := p.ne'
  generalize ∑ i, ∑ j, up (qi (h e)) (Ee V h e) i j * up (qi (h e)) (Ee V h e) j i = EE
  generalize ∑ i, up (qi (h e)) (Ee V h e) i i = θ
  generalize ∑ i : Fin 3, D i.succ N e * Fl (qi (h e)) (sD h e) i = φ
  generalize ∑ i : Fin 3, D i.succ (MM h i) e = μ at *
  generalize L3 (qi (h e)) (sD h e) = l3 at *
  generalize lift (fun z => mix (N z) (V z) (h z)) L e = s
  generalize √(Matrix.of (h e)).det = r at *
  have q : r / N e * (EE - θ ^ 2) = N e * r * (EE / N e ^ 2 - (θ / N e) ^ 2) := by field_simp
  rw [q]
  linear_combination (exp := 1) (-(N e)) * r3
end at_e

/-! ### the same off C -/
lemma Scal_near {g g' : Event → Tab} (h : g' =ᶠ[𝓝 e] g) : Scal g' e = Scal g e := by
  have s : ∀ᶠ z in 𝓝 e, slopes g' z = slopes g z := h.eventually_nhds.mono fun z hz => by funext c a b; exact D_near (hz.mono fun y hy => by simp only [hy]) c
  have ch : ∀ c a b, ∀ᶠ z in 𝓝 e, Chr g' c a b z = Chr g c a b z := fun c a b => (s.and h).mono fun z hz => by unfold Chr; rw [hz.1, hz.2]
  have ce := fun c a b => (ch c a b).self_of_nhds
  unfold Scal Ric; simp only [fun c a b d => D_near (ch c a b) d, ce, h.self_of_nhds]
end bend

theorem s1 : S1 := by
  intro U C N N' V V' h h' L L' oU hC hCU cd ps off g g'
  have near : ∀ e ∉ C, ∀ᶠ z in 𝓝 e, z ∉ C := fun e he => hC.isClosed.isOpen_compl.mem_nhds he
  have hhU : ∀ e ∈ U, ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ h z ∧ ContDiffAt ℝ ∞ h' z := fun e he => (show ∀ᶠ z in 𝓝 e, z ∈ U from oU.mem_nhds he).mono fun z hz => ⟨(cd z hz).2.2.1, (cd z hz).2.2.2.2.2.2.1⟩
  have zo : ∀ c, ∀ e ∉ C, ZZ N' V' h' c e = ZZ N V h c e := fun c e he => by
    have o := near e he
    have a := off e he
    have v : ∀ c i, vD V' e c i = vD V e c i := fun c i => D_near (o.mono fun z hz => by simp only [(off z hz).2.1]) c
    have s : ∀ c i j, sD h' e c i j = sD h e c i j := fun c i j => D_near (o.mono fun z hz => by simp only [(off z hz).2.2.1]) c
    have s' : sD h' e = sD h e := by funext c i j; exact s c i j
    unfold ZZ
    refine Fin.cases ?_ (fun i => ?_) c
    · simp only [curlF, Fin.cons_zero, Fo, v, a.1, a.2.2.1]
    · simp only [curlF, Fin.cons_succ, Fo, v, a.1, a.2.1, a.2.2.1, MM, s']
  have nt := net0 (F := ZZ N V h) (F' := ZZ N' V' h') hC (fun c e he => by obtain ⟨a, b, _⟩ := cd e (hCU he); exact ZZ_cd a b ((hhU e (hCU he)).mono fun z hz => hz.1) (ps e).1 (fun z => (ps z).2.2.1) c)
    (fun c e he => by obtain ⟨_, _, _, _, a, b, _⟩ := cd e (hCU he); exact ZZ_cd a b ((hhU e (hCU he)).mono fun z hz => hz.2) (ps e).2.1 (fun z => (ps z).2.2.2) c) (fun c e he => zo c e he)
  set A := fun e => ((Lag (g' e) (slopes g' e) + vol (g' e) * (4 * Theta (g' e) (slopes g' e) * lift g' L' e - 6 * lift g' L' e ^ 2)) - (Lag (g e) (slopes g e) + vol (g e) * (4 * Theta (g e) (slopes g e) * lift g L e - 6 * lift g L e ^ 2)))
  set B := fun e => (N' e * √(Matrix.of (h' e)).det * (R3 h' e + pairs (h' e) (bowk N' V' h' L' e)) - N e * √(Matrix.of (h e)).det * (R3 h e + pairs (h e) (bowk N V h L e)))
  set W := fun e => ∑ c, D c (ZZ N' V' h' c) e - ∑ c, D c (ZZ N V h c) e
  have pt : ∀ e, A e = B e + W e := fun e => by
    by_cases he : e ∈ C
    · have hu := hCU he
      obtain ⟨a, b, _, _, a', b', _, _⟩ := cd e hu
      have q := same_at (L := L) a b ((hhU e hu).mono fun z hz => hz.1) (ps e).1 fun z => (ps z).2.2.1
      have q' := same_at (L := L') a' b' ((hhU e hu).mono fun z hz => hz.2) (ps e).2.1 fun z => (ps z).2.2.2
      show (_ - _ : ℝ) = (_ - _) + (_ - _); rw [q, q']; ring
    · have o := near e he
      have n1 : N' =ᶠ[𝓝 e] N := o.mono fun z hz => (off z hz).1
      have n2 : V' =ᶠ[𝓝 e] V := o.mono fun z hz => (off z hz).2.1
      have n3 : h' =ᶠ[𝓝 e] h := o.mono fun z hz => (off z hz).2.2.1
      have n4 : L' =ᶠ[𝓝 e] L := o.mono fun z hz => (off z hz).2.2.2
      have gg : g' =ᶠ[𝓝 e] g := by filter_upwards [n1, n2, n3] with z a b c; simp only [g, g', a, b, c]
      have sl : slopes g' e = slopes g e := by funext c a b; exact D_near (gg.mono fun y hy => by simp only [hy]) c
      have sp : spread L' e = spread L e := Finset.sum_congr rfl fun i _ => D_near (F := fun z => L z i) (n4.mono fun z hz => by simp only [hz]) i.succ
      have lf : lift g' L' e = lift g L e := by unfold lift; rw [sp, gg.self_of_nhds]
      have rr : R3 h' e = R3 h e := Scal_near (by
        have t : Tendsto (hold (e 0)) (𝓝 e) (𝓝 e) := by have := (hold_cd (e 0)).continuous.tendsto e; rwa [hold_self] at this
        filter_upwards [t.eventually n3] with z hz; show mix 1 0 (h' (hold (e 0) z)) = mix 1 0 (h (hold (e 0) z)); rw [hz])
      have bb : bowk N' V' h' L' e = bowk N V h L e := by
        funext i j; unfold bowk bow
        have d1 : ∀ c, D c (fun z => h' z i j) e = D c (fun z => h z i j) e := fun c => D_near (n3.mono fun z hz => by simp only [hz]) c
        have d2 : ∀ (l : Fin 3) c, D c (fun z => V' z l) e = D c (fun z => V z l) e := fun l c => D_near (n2.mono fun z hz => by simp only [hz]) c
        simp only [sp, n1.self_of_nhds, n2.self_of_nhds, n3.self_of_nhds, d1, d2]
      have w : W e = 0 := sub_eq_zero.2 (Finset.sum_congr rfl fun c _ => D_near (o.mono fun z hz => zo c z hz) c)
      rw [w]; simp only [A, B, gg.self_of_nhds, sl, lf, rr, bb, n1.self_of_nhds, n3.self_of_nhds]; ring
  have AB : A = fun e => B e + W e := funext pt
  by_cases iB : Integrable B
  · rw [AB, integral_add iB nt.1, nt.2, add_zero]
  · have iA : ¬ Integrable A := fun i => iB (by have := i.sub nt.1; refine this.congr (ae_of_all _ fun e => ?_); show A e - W e = B e; rw [pt]; ring)
    rw [integral_undef iA, integral_undef iB]
end LCC11
