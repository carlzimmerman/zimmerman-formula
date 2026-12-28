import LCC20_Ice2
/-! The story of one side, held fast: slopes, k_ij, energies and momenta on its slice are what the world comes to. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube)
open LCC10 (Shape Real3 mix qi up sD hof hmul L3 Fl)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J O : Set ℝ} {A z : ℝ} {S : Story k}

/-! ### the slope of what goes on along a line -/
lemma go_on {a b : Event → ℝ} {e : Event} (he : e 0 = z) (da : DifferentiableAt ℝ a e) (cb : ContinuousAt b e) :
    HasFDerivAt (fun u : Event => a u + (u 0 - z) * b u) (fderiv ℝ a e + b e • (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ)) e := by
  refine da.hasFDerivAt.add ?_
  rw [hasFDerivAt_iff_isLittleO]
  have o1 : (fun u : Event => u 0 - z) =O[𝓝 e] fun u => ‖u - e‖ := by
    refine Asymptotics.IsBigO.of_bound 1 (Eventually.of_forall fun u => ?_)
    rw [one_mul, norm_norm, ← he]; exact norm_le_pi_norm (u - e) 0
  have o2 : (fun u : Event => b u - b e) =o[𝓝 e] fun _ => (1 : ℝ) := by
    rw [Asymptotics.isLittleO_one_iff]; have := cb.tendsto.sub_const (b e); rwa [sub_self] at this
  have o3 := o1.mul_isLittleO o2
  simp only [mul_one] at o3
  refine (Asymptotics.isLittleO_norm_right.1 o3).congr_left fun u => ?_
  show (u 0 - z) * (b u - b e) = (u 0 - z) * b u - (e 0 - z) * b e - b e * (u 0 - e 0)
  rw [he]; ring
lemma go_D {a b : Event → ℝ} {e : Event} (he : e 0 = z) (da : DifferentiableAt ℝ a e) (cb : ContinuousAt b e) : D 0 (fun u : Event => a u + (u 0 - z) * b u) e = D 0 a e + b e ∧ ∀ c : Fin 3, D c.succ (fun u : Event => a u + (u 0 - z) * b u) e = D c.succ a e := by
  have h := go_on he da cb
  refine ⟨?_, fun c => ?_⟩
  · unfold LCC2.D; rw [h.fderiv]; show _ + b e * (Pi.single 0 1 : Event) 0 = _; simp
  · unfold LCC2.D; rw [h.fderiv]; show _ + b e * (Pi.single c.succ 1 : Event) 0 = _; simp
/-- the same at any time, for a b that stays -/
lemma go_D0 {a b : Event → ℝ} (z : ℝ) {e : Event} (da : DifferentiableAt ℝ a e) (db : DifferentiableAt ℝ b e) (a0 : D 0 a e = 0) (b0 : D 0 b e = 0) : D 0 (fun u : Event => a u + (u 0 - z) * b u) e = b e := by
  have t : DifferentiableAt ℝ (fun u : Event => u 0 - z) e := by fun_prop
  have q : (fun u : Event => a u + (u 0 - z) * b u) = fun u => a u + (u 0 - z) * b u := rfl
  have t0 : D 0 (fun u : Event => u 0 - z) e = 1 := by
    unfold LCC2.D
    have : HasFDerivAt (fun u : Event => u 0 - z) (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ) e := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt.sub_const z
    rw [this.fderiv]; show (Pi.single 0 1 : Event) 0 = 1; simp
  have s := ((hof (c := 0) da).add (hmul (hof (c := 0) t) (hof (c := 0) db))).v
  rw [s, a0, b0, t0]; ring

section half
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)
/-- near the moment the world is a motion -/
lemma Half.ev {p : ℝ → Prop} (H : Half w J O z S) (h : ∀ s ∈ J, p s) : ∀ᶠ s in 𝓝[O] z, p s := H.near.mono h
include M H
lemma Half.fzN : ContDiff ℝ 1 (fz O z S.N) ∧ ∀ e, D 0 (fz O z S.N) e = 0 ∧ ∀ c : Fin 3, D c.succ (fz O z S.N) e = fz O z (D c.succ S.N) e :=
  fz_slope H.ne (H.ev fun s hs e he => (M.N.1 e (by rw [he]; exact hs)).differentiableAt (by simp)) H.Nh fun c => H.dN c.succ
lemma Half.fzh (i j : Fin 3) : ContDiff ℝ 1 (fz O z fun u => S.h u i j) ∧ ∀ e, D 0 (fz O z fun u => S.h u i j) e = 0 ∧ ∀ c : Fin 3, D c.succ (fz O z fun u => S.h u i j) e = fz O z (D c.succ fun u => S.h u i j) e :=
  fz_slope H.ne (H.ev fun s hs e he => (M.h2 (e := e) (by rw [he]; exact hs) i j).differentiableAt (by simp)) (H.hij i j) fun c => H.dh c.succ i j
lemma Half.fzy : ContDiff ℝ 1 (fz O z S.F.y) ∧ ∀ e, D 0 (fz O z S.F.y) e = 0 ∧ ∀ c : Fin 3, D c.succ (fz O z S.F.y) e = fz O z (D c.succ S.F.y) e :=
  fz_slope H.ne (H.ev fun s hs e he => (M.y e (by rw [he]; exact hs)).differentiableAt (by simp)) H.y.1 H.y.2
lemma Half.fzv (j : Fin k) (i : Fin 3) : ContDiff ℝ 1 (fz O z fun u => S.F.v j u i) ∧ ∀ e, D 0 (fz O z fun u => S.F.v j u i) e = 0 ∧ ∀ c : Fin 3, D c.succ (fz O z fun u => S.F.v j u i) e = fz O z (D c.succ fun u => S.F.v j u i) e :=
  fz_slope H.ne (H.ev fun s hs e he => (M.v1 (e := e) (by rw [he]; exact hs) j i).differentiableAt (by simp)) (.of fun e he => (PiLp.continuous_apply 2 _ i).continuousAt.comp (H.v j e he)) fun c => H.dv j i c.succ
include oJ hA hK in
lemma Half.fzb (i j : Fin 3) : ContDiff ℝ 1 (fz O z fun u => S.bend u i j) ∧ ∀ e, D 0 (fz O z fun u => S.bend u i j) e = 0 ∧ ∀ c : Fin 3, D c.succ (fz O z fun u => S.bend u i j) e = fz O z (D c.succ fun u => S.bend u i j) e :=
  fz_slope H.ne (H.ev fun s hs e he => (LCC19.bend_c1 M (by rw [he]; exact hs) oJ hA hK i j).differentiableAt (by simp)) (H.bend i j) fun c => H.dbend c i j
/-- how fast the lengths go on -/
noncomputable def pc (O : Set ℝ) (z : ℝ) (S : Story k) (i j : Fin 3) (e : Event) : ℝ := 2 * fz O z S.N e * fz O z (fun u => S.bend u i j) e
include oJ hA hK in
lemma Half.pc1 (i j : Fin 3) : ContDiff ℝ 1 (pc O z S i j) ∧ ∀ e, D 0 (pc O z S i j) e = 0 := by
  have a := H.fzN M; have b := H.fzb oJ hA hK M i j
  refine ⟨(contDiff_const.mul a.1).mul b.1, fun e => ?_⟩
  have da := (a.1.differentiable (by simp)).differentiableAt (x := e); have db := (b.1.differentiable (by simp)).differentiableAt (x := e)
  have s := (hmul (hmul (hof (c := 0) (differentiableAt_const (2 : ℝ) (x := e))) (hof (c := 0) da)) (hof (c := 0) db)).v
  refine s.trans ?_; rw [(a.2 e).1, (b.2 e).1]; simp [D_num]
include oJ hA hK in
lemma Half.ih1 (i j : Fin 3) : ContDiff ℝ 1 fun e => (ice O z S).h e i j := (H.fzh M i j).1.add (((contDiff_apply ℝ ℝ (0 : Fin 4)).sub contDiff_const).mul (H.pc1 oJ hA hK M i j).1)
include oJ hA hK in
/-- k_ij is what the world comes to, at all times -/
lemma Half.ibend (e : Event) (i j : Fin 3) : (ice O z S).bend e i j = fz O z (fun u => S.bend u i j) e := by
  have n := (H.pN' e).ne'
  have s0 : LCC9.spread (ice O z S).l e = 0 := Finset.sum_eq_zero fun i _ => D_num _ _ _
  have d : sD (ice O z S).h e 0 i j = pc O z S i j e :=
    go_D0 z (((H.fzh M i j).1.differentiable (by simp)).differentiableAt) (((H.pc1 oJ hA hK M i j).1.differentiable (by simp)).differentiableAt) ((H.fzh M i j).2 e).1 ((H.pc1 oJ hA hK M i j).2 e)
  rw [bend_told, s0, d]
  show 2 * (ice O z S).N e * _ / (2 * (ice O z S).N e) - _ = _
  field_simp; ring
include oJ hA hK in
lemma Half.lbend (i j : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.bend u i j) (At O e) (𝓝 ((ice O z S).bend e i j)) := by rw [H.ibend oJ hA hK M]; exact H.lbend' i j he
include oJ hA hK in
lemma Half.lmb (i j : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.mb u i j) (At O e) (𝓝 ((ice O z S).mb e i j)) := by
  show Tendsto (fun u => ∑ l, S.q u i l * S.bend u l j) _ (𝓝 (∑ l, (ice O z S).q e i l * (ice O z S).bend e l j))
  exact tendsto_finsetSum _ fun l _ => (H.lq i l he).mul (H.lbend oJ hA hK M l j he)
include oJ hA hK in
lemma Half.lkk {e : Event} (he : e 0 = z) : Tendsto S.kk (At O e) (𝓝 ((ice O z S).kk e)) := by
  show Tendsto (fun u => ∑ i, ∑ j, S.mb u i j * S.mb u j i) _ (𝓝 (∑ i, ∑ j, (ice O z S).mb e i j * (ice O z S).mb e j i))
  exact tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (H.lmb oJ hA hK M i j he).mul (H.lmb oJ hA hK M j i he)
include oJ hA hK in
lemma Half.lgrow {e : Event} (he : e 0 = z) : Tendsto S.grow (At O e) (𝓝 ((ice O z S).grow e)) := by
  show Tendsto (fun u => ∑ i, S.mb u i i) _ (𝓝 (∑ i, (ice O z S).mb e i i))
  exact tendsto_finsetSum _ fun i _ => H.lmb oJ hA hK M i i he
/-- slopes in space -/
lemma Half.ldN (c : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (D c.succ S.N) (At O e) (𝓝 (D c.succ (ice O z S).N e)) := by
  show Tendsto _ _ (𝓝 (D c.succ (fz O z S.N) e)); rw [((H.fzN M).2 e).2]; exact fz_at H.ne (H.dN c.succ) he
lemma Half.ldy (c : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (D c.succ S.F.y) (At O e) (𝓝 (D c.succ (ice O z S).F.y e)) := by
  show Tendsto _ _ (𝓝 (D c.succ (fz O z S.F.y) e)); rw [((H.fzy M).2 e).2]; exact fz_at H.ne (H.y.2 c) he
lemma Half.ldY (c : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (D c.succ S.Y) (At O e) (𝓝 (D c.succ (ice O z S).Y e)) := by
  have q : ∀ {T : Story k} {u : Event}, DifferentiableAt ℝ T.N u → DifferentiableAt ℝ T.F.y u → D c.succ T.Y u = T.N u * D c.succ T.F.y u + D c.succ T.N u * T.F.y u := fun a b => (hmul (hof (c := c.succ) a) (hof (c := c.succ) b)).v
  rw [q (T := ice O z S) (((H.fzN M).1.differentiable (by simp)).differentiableAt) (((H.fzy M).1.differentiable (by simp)).differentiableAt)]
  refine (((H.lN he).mul (H.ldy M c he)).add ((H.ldN M c he).mul (H.ly he))).congr' ?_
  have nr := At_ev (e := e) (p := fun s => ∀ u : Event, u 0 = s → u 0 ∈ J) (by rw [he]; exact H.near.mono fun s hs u hu => by rw [hu]; exact hs)
  exact nr.mono fun u hu => (q ((M.N.1 u (hu u rfl)).differentiableAt (by simp)) ((M.y u (hu u rfl)).differentiableAt (by simp))).symm
include oJ hA hK in
lemma Half.ldh (c i j : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => sD S.h u c.succ i j) (At O e) (𝓝 (sD (ice O z S).h e c.succ i j)) := by
  have d := (go_D he (((H.fzh M i j).1.differentiable (by simp)).differentiableAt) ((H.pc1 oJ hA hK M i j).1.continuous.continuousAt)).2 c
  show Tendsto _ _ (𝓝 (D c.succ (fun u => fz O z (fun u => S.h u i j) u + (u 0 - z) * pc O z S i j u) e))
  rw [d, ((H.fzh M i j).2 e).2]; exact fz_at H.ne (H.dh c.succ i j) he
include oJ hA hK in
lemma Half.lL3 {e : Event} (he : e 0 = z) : Tendsto (fun u => L3 (S.q u) (sD S.h u)) (At O e) (𝓝 (L3 ((ice O z S).q e) (sD (ice O z S).h e))) := by
  unfold LCC10.L3 LCC10.ga
  refine tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => ?_
  have g : ∀ x y v : Fin 3, Tendsto (fun u => 1 / 2 * ∑ l, S.q u x l * (sD S.h u y.succ l v + sD S.h u v.succ l y - sD S.h u l.succ y v)) (At O e) (𝓝 (1 / 2 * ∑ l, (ice O z S).q e x l * (sD (ice O z S).h e y.succ l v + sD (ice O z S).h e v.succ l y - sD (ice O z S).h e l.succ y v))) := fun x y v =>
    (tendsto_finsetSum _ fun l _ => (H.lq x l he).mul (((H.ldh oJ hA hK M y l v he).add (H.ldh oJ hA hK M v l y he)).sub (H.ldh oJ hA hK M l y v he))).const_mul _
  exact (H.lq i j he).mul (((g _ _ _).mul (g _ _ _)).sub ((g _ _ _).mul (g _ _ _)))
include oJ hA hK in
lemma Half.lFl (i : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => Fl (S.q u) (sD S.h u) i) (At O e) (𝓝 (Fl ((ice O z S).q e) (sD (ice O z S).h e) i)) := by
  unfold LCC10.Fl LCC10.ga
  have g : ∀ x y v : Fin 3, Tendsto (fun u => 1 / 2 * ∑ l, S.q u x l * (sD S.h u y.succ l v + sD S.h u v.succ l y - sD S.h u l.succ y v)) (At O e) (𝓝 (1 / 2 * ∑ l, (ice O z S).q e x l * (sD (ice O z S).h e y.succ l v + sD (ice O z S).h e v.succ l y - sD (ice O z S).h e l.succ y v))) := fun x y v =>
    (tendsto_finsetSum _ fun l _ => (H.lq x l he).mul (((H.ldh oJ hA hK M y l v he).add (H.ldh oJ hA hK M v l y he)).sub (H.ldh oJ hA hK M l y v he))).const_mul _
  exact (tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => (H.lq a b he).mul (g _ _ _)).sub (tendsto_finsetSum _ fun a _ => (H.lq i a he).mul (tendsto_finsetSum _ fun l _ => g _ _ _))
/-- speeds and momenta -/
lemma Half.idash (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = z) : LCC13.dash ((ice O z S).F.v j) e i = fz O z (D 0 fun u => S.F.v j u i) e := by
  have d := (go_D he (((H.fzv M j i).1.differentiable (by simp)).differentiableAt) ((fz_cont H.ne (H.dv j i 0)).continuousAt (x := e))).1
  rw [((H.fzv M j i).2 e).1, zero_add] at d; exact d
lemma Half.ldash (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => LCC13.dash (S.F.v j) u i) (At O e) (𝓝 (LCC13.dash ((ice O z S).F.v j) e i)) := by
  rw [H.idash M j i he]; exact fz_at H.ne (H.dv j i 0) he
lemma Half.ldash' (j : Fin k) {e : Event} (he : e 0 = z) : Tendsto (LCC13.dash (S.F.v j)) (At O e) (𝓝 (LCC13.dash ((ice O z S).F.v j) e)) :=
  ((PiLp.continuous_toLp 2 fun _ : Fin 3 => ℝ).tendsto _).comp (tendsto_pi_nhds.2 fun i => H.ldash M j i he)
lemma Half.slow' (j : Fin k) {e : Event} (he : e 0 = z) : LCC13.sq ((ice O z S).h (spot ((ice O z S).F.v j) e)) (LCC13.dash ((ice O z S).F.v j) e) < (ice O z S).N (spot ((ice O z S).F.v j) e) ^ 2 := by
  have es : (spot ((ice O z S).F.v j) e) 0 = z := (spot_time _ e).trans he
  refine H.slower j he (H.pN es) ?_ ?_ (H.ldash' M j he)
  · rw [H.ispot j he] at es ⊢; exact H.lN es
  · rw [H.ispot j he] at es ⊢; exact H.lh' es
lemma Half.pown (j : Fin k) {e : Event} (he : e 0 = z) : 0 < (ice O z S).own j e := Real.sqrt_pos.2 (sub_pos.2 (H.slow' M j he))
lemma Half.lown (j : Fin k) {e : Event} (he : e 0 = z) : Tendsto (S.own j) (At O e) (𝓝 ((ice O z S).own j e)) := by
  have es : (spot (S.F.v j) e) 0 = z := (spot_time _ e).trans he
  have a : Tendsto (fun u => S.h (spot (S.F.v j) u)) (At O e) (𝓝 ((ice O z S).h (spot ((ice O z S).F.v j) e))) := by
    rw [H.ispot j he]; exact (H.lh' es).comp (spot_at (H.v j e he))
  have t1 : Tendsto (fun u => LCC13.sq (S.h (spot (S.F.v j) u)) (LCC13.dash (S.F.v j) u)) (At O e) (𝓝 (LCC13.sq ((ice O z S).h (spot ((ice O z S).F.v j) e)) (LCC13.dash ((ice O z S).F.v j) e))) := by
    have c := (sq_cont.tendsto ((ice O z S).h (spot ((ice O z S).F.v j) e), LCC13.dash ((ice O z S).F.v j) e)).comp (a.prodMk_nhds (H.ldash' M j he)); exact c
  have t2 := (H.meet j (f := S.N) (f' := (ice O z S).N) (fun _ he => H.lN he) he).pow 2
  exact Tendsto.sqrt (t2.sub t1)
lemma Half.lgam (j : Fin k) {e : Event} (he : e 0 = z) : Tendsto (S.gam j) (At O e) (𝓝 ((ice O z S).gam j e)) :=
  (H.meet j (f := S.N) (f' := (ice O z S).N) (fun _ he => H.lN he) he).div (H.lown M j he) (H.pown M j he).ne'
lemma Half.pgam (j : Fin k) {e : Event} (he : e 0 = z) : 0 < (ice O z S).gam j e := div_pos (H.pN ((spot_time _ e).trans he)) (H.pown M j he)
lemma Half.lspeed (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 = z) : Tendsto (fun u => S.speed j u i) (At O e) (𝓝 ((ice O z S).speed j e i)) :=
  (H.ldash M j i he).div (H.meet j (f := S.N) (f' := (ice O z S).N) (fun _ he => H.lN he) he) (H.pN ((spot_time _ e).trans he)).ne'
end half
end LCC20
