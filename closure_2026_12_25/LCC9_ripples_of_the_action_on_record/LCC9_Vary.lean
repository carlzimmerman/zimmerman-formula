import LCC9_Cost
/-! How the action changes to first order, any field changed: under the integral sign, over a bounded piece of the box. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

section
variable {J : Set ℝ} {L a b : ℝ} {F G : Rip} {c : Par} {lam : ℝ}

/-- near a place at a time of J the times are in J -/
lemma soon (hJ : IsOpen J) {e : Event} (he : e 0 ∈ J) : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J :=
  ((continuous_apply (0 : Fin 4)).continuousAt (x := e)).eventually (hJ.mem_nhds he)

lemma dat_cont (hF : Fair J F) (hG : Brief a b G) {e : Event} (he : e 0 ∈ J) : ContinuousAt (dat F G) e :=
  ((cdD (hF.T e he) 0).continuousAt.prodMk (cdD hG.T.contDiffAt 0).continuousAt).prodMk
    (((grad_cd (hF.Y e he)).continuousAt.prodMk (grad_cd hG.Y.contDiffAt).continuousAt).prodMk
      ((jet_cd (hF.T e he) (hF.P e he)).continuousAt.prodMk (jet_cd hG.T.contDiffAt hG.P.contDiffAt).continuousAt))

/-- first and second of a product, one after the other -/
lemma two_cd {A B : Type*} [NormedAddCommGroup A] [NormedSpace ℝ A] [NormedAddCommGroup B] [NormedSpace ℝ B] {f g : A → B} (hf : ContDiff ℝ 1 f) (hg : ContDiff ℝ 1 g) : ContDiff ℝ 1 fun p : ℝ × A => f p.2 + p.1 • g p.2 :=
  (hf.comp contDiff_snd).add (contDiff_fst.smul (hg.comp contDiff_snd))

lemma gg_cd {e : Event} (ht : ‖grad F.T e‖ < 1) : ContDiffAt ℝ 1 (gg c lam) (0, dat F G e) := by
  have j1 : ContDiff ℝ 1 fun q : Dat => q.2.2.1 := contDiff_fst.comp (contDiff_snd.comp contDiff_snd)
  have j2 : ContDiff ℝ 1 fun q : Dat => q.2.2.2 := contDiff_snd.comp (contDiff_snd.comp contDiff_snd)
  have p : ContDiff ℝ 1 fun j : Jet => j.2.2 := contDiff_snd.comp contDiff_snd
  have y1 : ContDiff ℝ 1 fun q : Dat => q.2.1.1 := contDiff_fst.comp (contDiff_fst.comp contDiff_snd)
  have y2 : ContDiff ℝ 1 fun q : Dat => q.2.1.2 := contDiff_snd.comp (contDiff_fst.comp contDiff_snd)
  have t1 : ContDiff ℝ 1 fun q : Dat => q.1.1 := contDiff_fst.comp contDiff_fst
  have t2 : ContDiff ℝ 1 fun q : Dat => q.1.2 := contDiff_snd.comp contDiff_fst
  have u1 := two_cd j1 j2
  have u2 := (two_cd (p.comp j1) (p.comp j2)).inner ℝ (two_cd y1 y2)
  have u3 := two_cd t1 t2
  have k : ContDiffAt ℝ 1 (Cst c lam) (jet F e + (0 : ℝ) • jet G e) := by rw [zero_smul, add_zero]; exact Cst_cd c lam (j := jet F e) ht
  have v : ContDiffAt ℝ 1 (fun x : ℝ × Dat => Cst c lam (x.2.2.2.1 + x.1 • x.2.2.2.2)) (0, dat F G e) := ContDiffAt.comp (0, dat F G e) (g := Cst c lam) k u1.contDiffAt
  exact u2.contDiffAt.sub (u3.contDiffAt.mul v)

/-- at small r the action on the slices bent by r G, written out -/
lemma act_gg {e : Event} (hj : e 0 ∈ J) (hF : Fair J F) (hG : Brief a b G) {s : ℝ} (hs : ‖grad F.T e + s • grad G.T e‖ < 1) : act c lam 0 (plus F G s) e = gg c lam (s, dat F G e) := by
  have t1 := (hF.T e hj).differentiableAt (by simp); have t2 := (hG.T.contDiffAt (x := e)).differentiableAt (by simp)
  have y1 := (hF.Y e hj).differentiableAt (by simp); have y2 := (hG.Y.contDiffAt (x := e)).differentiableAt (by simp)
  have gT : grad (plus F G s).T e = grad F.T e + s • grad G.T e := grad_plus t1 t2 s
  have gY : grad (plus F G s).Y e = grad F.Y e + s • grad G.Y e := grad_plus y1 y2 s
  have dT : D 0 (plus F G s).T e = D 0 F.T e + s * D 0 G.T e := D_plus t1 t2 s 0
  have cT : ContDiffAt ℝ ∞ (plus F G s).T e := (hF.T e hj).add (contDiffAt_const.mul hG.T.contDiffAt)
  unfold act; rw [cost_eq c lam cT (by rw [gT]; exact hs), jet_plus (hF.T e hj) hG.T.contDiffAt, gY, dT]
  simp only [Pi.zero_apply, zero_mul, sub_zero]; rfl

lemma first_out (hG : Brief a b G) : ∀ e : Event, e 0 ∉ Icc a b → first c lam F G e = 0 := fun e he => by
  have g0 : grad G.Y e = 0 := by ext i; exact D_out hG.outY i.succ e he
  have g1 : grad G.T e = 0 := by ext i; exact D_out hG.outT i.succ e he
  have g2 : jet G e = 0 := Prod.ext g1 (Prod.ext (by funext i k; exact D_out (D_out hG.outT k.succ) i.succ e he) (hG.outP e he))
  unfold first; rw [g0, g2, hG.outP e he, D_out hG.outT 0 e he]; simp

/-- the tilt of the slices bent by r G, as a function of r and the slopes -/
noncomputable def tt (p : ℝ × Dat) : Space := p.2.2.2.1.1 + p.1 • p.2.2.2.2.1
lemma tt_cont : Continuous tt := by unfold tt; fun_prop
lemma tt_at (s : ℝ) (e : Event) : tt (s, dat F G e) = grad F.T e + s • grad G.T e := rfl

/-- for small r the slices stay tilted less than light, all over the piece -/
lemma tilt_small {K : Set Event} (hK : IsCompact K) (cq : ContinuousOn (dat F G) K) (h : ∀ e ∈ K, ‖grad F.T e‖ < 1) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e ∈ K, ‖grad F.T e + s • grad G.T e‖ < 1 := by
  have k : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ q ∈ dat F G '' K, ‖tt (s, q)‖ < 1 := by
    refine (hK.image_of_continuousOn cq).eventually_forall_of_forall_eventually (P := fun s (q : Dat) => ‖tt (s, q)‖ < 1) fun q hq => ?_
    obtain ⟨e, he, w⟩ := hq
    have t0 : ‖tt (0, q)‖ < 1 := by rw [← w, tt_at, zero_smul, add_zero]; exact h e he
    exact (tt_cont.norm.continuousAt (x := ((0 : ℝ), q))).eventually_lt_const t0
  exact k.mono fun s hs e he => by have := hs _ ⟨e, he, rfl⟩; rwa [tt_at] at this

/-- FIRST ORDER: the derivative of the action's change along r G is the sum of `first` over the box -/
lemma vary (hab : Icc a b ⊆ J) (hF : Fair J F) (hG : Brief a b G) : HasDerivAt (fun r => change c lam L F (plus F G r)) (∫ e in slab L, first c lam F G e) 0 := by
  classical
  have inJ : ∀ e ∈ brick L a b, e 0 ∈ J := fun e he => hab (mem_brick.1 he).1
  have cq : ContinuousOn (dat F G) (brick L a b) := fun e he => (dat_cont hF hG (inJ e he)).continuousWithinAt
  have k := under (μ := volume) (brick_compact (L := L) (a := a) (b := b)) (q := dat F G) cq (G := gg c lam) (fun e he => gg_cd (hF.tilts e (inJ e he)))
    (f := fun s e => if e ∈ brick L a b then gg c lam (s, dat F G e) - gg c lam (0, dat F G e) else 0) (fun s e he => by simp only [he, ite_true]) (fun s e he => by simp only [he, ite_false])
    (fun e he => gg_line (hF.T e (inJ e he)) (hF.tilts e (inJ e he)))
  rw [slab_brick (first_out hG)]
  refine k.congr_of_eventuallyEq ?_
  filter_upwards [tilt_small brick_compact cq fun e he => hF.tilts e (inJ e he)] with s hs
  unfold change
  rw [slab_brick fun e he => by rw [out_same hG he, sub_self]]
  have ms : MeasurableSet (brick L a b) := measurableSet_Icc
  have e1 : ∫ e, (if e ∈ brick L a b then gg c lam (s, dat F G e) - gg c lam (0, dat F G e) else 0) = ∫ e in brick L a b, (gg c lam (s, dat F G e) - gg c lam (0, dat F G e)) := by
    rw [← integral_indicator ms]; rfl
  rw [e1]
  refine setIntegral_congr_fun ms fun e he => ?_
  have hj := inJ e he
  have h0 := act_gg (c := c) (lam := lam) hj hF hG (s := 0) (by rw [zero_smul, add_zero]; exact hF.tilts e hj)
  have p0 : plus F G 0 = F := by simp [plus]
  rw [p0] at h0
  show act c lam 0 (plus F G s) e - act c lam 0 F e = _
  rw [act_gg hj hF hG (hs e he), h0]
end
end LCC9
