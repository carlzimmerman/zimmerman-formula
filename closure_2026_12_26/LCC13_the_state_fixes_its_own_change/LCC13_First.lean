import LCC13_Motion
import LCC13_Weak
/-! THE FIRST CHANGE OF THE ACTION, all fields but the places of matter changed at once: from "stationary under every smooth bounded change" to an equation on every slice of the box. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same

/-- the derivative of the action, where the density is a smooth function of what is read and what is read goes along a line -/
lemma vary {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] {Φ : Q → ℝ} {q δ : Event → Q} {C : Set Event} (hC : IsCompact C) (cq : ContinuousOn q C) (cδ : ContinuousOn δ C) (hΦ : ∀ e ∈ C, ContDiffAt ℝ 1 Φ (q e))
    {f : ℝ → Event → ℝ} (h1 : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, (e ∈ C → f s e = Φ (q e + s • δ e) - Φ (q e)) ∧ (e ∉ C → f s e = 0)) :
    HasDerivAt (fun s => ∫ e, f s e) (∫ e in C, fderiv ℝ Φ (q e) (δ e)) 0 := by
  classical
  have u := under (μ := (MeasureTheory.MeasureSpace.volume : Measure Event)) (G := fun z : ℝ × Q × Q => Φ (z.2.1 + z.1 • z.2.2)) (q := fun e => (q e, δ e)) (f := fun s e => if e ∈ C then Φ (q e + s • δ e) - Φ (q e) else 0) (c := fun e => fderiv ℝ Φ (q e) (δ e))
    hC (cq.prodMk cδ) (fun e he => by
      refine ContDiffAt.comp (g := Φ) (f := fun z : ℝ × Q × Q => z.2.1 + z.1 • z.2.2) _ ?_ (by fun_prop)
      simpa using hΦ e he) (fun s e he => by simp [he]) (fun s e he => by simp [he]) fun e he => by
      have a : HasDerivAt (fun s : ℝ => q e + s • δ e) (δ e) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (δ e)).const_add (q e)
      have b : HasFDerivAt Φ (fderiv ℝ Φ (q e)) (q e + (0 : ℝ) • δ e) := by simpa using ((hΦ e he).differentiableAt (by simp)).hasFDerivAt
      exact b.comp_hasDerivAt (0 : ℝ) a
  refine u.congr_of_eventuallyEq ?_
  filter_upwards [h1] with s hs
  refine integral_congr_ae (ae_of_all _ fun e => ?_)
  by_cases h : e ∈ C
  · simp [h, (hs e).1 h]
  · simp [h, (hs e).2 h]

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- the action's first change, by what is read: away from matter, and at a bit of matter -/
noncomputable def Fd (w : Law) (S : Story k) (e : Event) : Jets →L[ℝ] ℝ := fderiv ℝ (fun x => Act w (hat x)) (raw S.F S.l e)
noncomputable def par1 (K : Fin k → Kind) (S : Story k) (j : Fin k) (e : Event) : ℝ × ℝ × Space := ((K j).M (place e), (K j).m (place e), dash (S.F.v j) e)
noncomputable def Fd1 (K : Fin k → Kind) (S : Story k) (j : Fin k) (e : Event) : Spt →L[ℝ] ℝ := fderiv ℝ (Lumq (K j).f) (par1 K S j e, raw1 S.F (spot (S.F.v j) e)) ∘L ContinuousLinearMap.inr ℝ (ℝ × ℝ × Space) Spt

section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S)

lemma place_cont : Continuous place := (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => continuous_apply i.succ)

include hK M in
lemma par1_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (par1 K S j) e :=
  ((hK.smooth j).1.comp place_cont).continuousAt.prodMk (((hK.smooth j).2.comp place_cont).continuousAt.prodMk (M.dash_ca he j))
include M in
lemma Fd_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (Fd w S) e :=
  (((M.act_c1 he).fderiv_right (m := 0) (by simp)).continuousAt).comp (f := raw S.F S.l) (M.raw_ca he)
include M in
lemma lump_c1 {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContDiffAt ℝ 1 (Lumq (K j).f) (par1 K S j e, raw1 S.F (spot (S.F.v j) e)) := by
  have p := M.plain (e := spot (S.F.v j) e) he
  refine Lumq_cd _ (show 0 < -(S.F.g (spot (S.F.v j) e) 0 0) by linarith [p.run]) ?_
  show sq (fun a b => S.F.g (spot (S.F.v j) e) a.succ b.succ) (dash (S.F.v j) e) < -(S.F.g (spot (S.F.v j) e) 0 0)
  rw [M.g00, neg_neg]; simp only [M.gss]
  exact M.slow j e he
include hK M in
lemma Fd1_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (Fd1 K S j) e := by
  have a : ContinuousAt (fun e => (par1 K S j e, raw1 S.F (spot (S.F.v j) e))) e := (par1_ca hK M he j).prodMk (ContinuousAt.comp (g := raw1 S.F) (f := spot (S.F.v j)) (M.raw1_ca (e := spot (S.F.v j) e) he) (M.spot_ca he j))
  have b := (((lump_c1 M he j).fderiv_right (m := 0) (by simp)).continuousAt).comp (f := fun e => (par1 K S j e, raw1 S.F (spot (S.F.v j) e))) a
  exact b.clm_comp continuousAt_const
include M in
lemma Fd_glue : Glued A (Fd w S) := M.glue_raw.map fun x => fderiv ℝ (fun x => Act w (hat x)) x
include hK M in
lemma par1_glue (j : Fin k) : Glued A (par1 K S j) := fun e i => by
  have a : (K j).M (place (e + A • Pi.single i.succ 1)) = (K j).M (place e) := (hK.glued j).1 e i
  have b : (K j).m (place (e + A • Pi.single i.succ 1)) = (K j).m (place e) := (hK.glued j).2 e i
  unfold par1; rw [a, b, glue_dash (M.glue_v j) e i]
include hK M in
lemma Fd1_glue (j : Fin k) : Glued A (Fd1 K S j) := fun e i => by
  have a : raw1 S.F (spot (S.F.v j) (e + A • Pi.single i.succ 1)) = raw1 S.F (spot (S.F.v j) e) := Glued_spot (M.glue_v j) M.glue_raw1 e i
  unfold Fd1; rw [par1_glue hK M j e i, a]

/-! ### a change of the fields, read -/
section read
variable {f : Event → Fld} {e : Event}
include M in
lemma raw_nudge (he : e 0 ∈ J) (df : DifferentiableAt ℝ f e) (s : ℝ) : raw (nudge S.F f s) (nudgeL S.l f s) e = raw S.F S.l e + s • look (f e, slop f e) := by
  have g := fun a b => (M.g2 he a b).differentiableAt (by simp : (2 : WithTop ℕ∞) ≠ 0)
  have y := (M.y e he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0); have n := (M.even.1 e he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have kp := (M.even.2.1 e he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0); have m := (M.even.2.2 e he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have l := fun i => (M.l2 he i).differentiableAt (by simp : (2 : WithTop ℕ∞) ≠ 0)
  have key : ∀ {F G : Event → ℝ} (L : Fld →L[ℝ] ℝ), DifferentiableAt ℝ F e → (∀ z, G z = F z + s * L (f z)) → ∀ c, D c G e = D c F e + s * L (slop f e c) := fun {F G} L hF h c => by
    have a : HasD c (fun z => F z + s * L (f z)) (D c F e + s * D c (fun z => L (f z)) e) e := (hof hF).add ((hof (L.differentiableAt.comp e df)).cmul s)
    rw [show G = _ from funext h, a.v, slop_of df]
  let fs := ContinuousLinearMap.fst; let sn := ContinuousLinearMap.snd
  let pr1 : Fin 3 → Fin 3 → (Shape →L[ℝ] ℝ) := fun i j => ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j ∘L ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => Fin 3 → ℝ) i
  have pT := key (F := fun z => -(S.F.g z 0 0)) (G := fun z => -((nudge S.F f s).g z 0 0)) (fs ℝ ℝ Shape ∘L fs ℝ (ℝ × Shape) _) (g 0 0).fun_neg (fun z => by
    show -((S.F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) 0 0) = -(S.F.g z 0 0) + s * (f z).1.1
    rw [Matrix.add_apply, Matrix.smul_apply, blk00, smul_eq_mul]; ring)
  have pX := fun i j : Fin 3 => key (F := fun z => S.F.g z i.succ j.succ) (G := fun z => (nudge S.F f s).g z i.succ j.succ)
    ((1 / 2 : ℝ) • ((pr1 i j + pr1 j i) ∘L sn ℝ ℝ Shape ∘L fs ℝ (ℝ × Shape) _)) (g _ _) (fun z => by
    show (S.F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) i.succ j.succ = S.F.g z i.succ j.succ + s * (1 / 2 * ((f z).1.2 i j + (f z).1.2 j i))
    rw [Matrix.add_apply, Matrix.smul_apply, blkss, smul_eq_mul]; unfold half; ring)
  have py := key (F := S.F.y) (G := (nudge S.F f s).y) (fs ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ (ℝ × Shape) _) y fun z => rfl
  have pn := key (F := S.F.nu) (G := (nudge S.F f s).nu) (fs ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ (ℝ × Shape) _) n fun z => rfl
  have pk := key (F := S.F.kap) (G := (nudge S.F f s).kap) (fs ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ (ℝ × Shape) _) kp fun z => rfl
  have pm := key (F := S.F.mu) (G := (nudge S.F f s).mu) (sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L sn ℝ ℝ _ ∘L fs ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ (ℝ × Shape) _) m fun z => rfl
  have pl := fun i : Fin 3 => key (F := fun z => S.l z i) (G := fun z => nudgeL S.l f s z i) (EuclideanSpace.proj i ∘L sn ℝ (Space × Space × Space × Space) Space ∘L sn ℝ (ℝ × ℝ × ℝ × ℝ) _ ∘L sn ℝ (ℝ × Shape) _) (l i) fun z => rfl
  rw [look_eq]
  unfold raw
  refine Prod.ext (Prod.ext ?_ (funext fun i => pT i.succ)) (Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ (Prod.ext (Prod.ext (Prod.ext rfl (funext fun i => py i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => pn i.succ)) (Prod.ext (Prod.ext rfl (funext fun i => pk i.succ)) (Prod.ext rfl (funext fun i => pm i.succ))))) rfl)))
  · show -((S.F.g e + s • blk (-(f e).1.1) (half (f e).1.2)) 0 0) = -(S.F.g e 0 0) + s * (f e).1.1
    rw [Matrix.add_apply, Matrix.smul_apply, blk00, smul_eq_mul]; ring
  · funext i j; show (S.F.g e + s • blk (-(f e).1.1) (half (f e).1.2)) i.succ j.succ = S.F.g e i.succ j.succ + s * half (f e).1.2 i j
    rw [Matrix.add_apply, Matrix.smul_apply, blkss, smul_eq_mul]
  · funext c i j; refine (pX i j c).trans ?_
    show _ = D c (fun z => S.F.g z i.succ j.succ) e + s * half (slop f e c).1.2 i j
    congr 2; show (1 / 2 : ℝ) * ((slop f e c).1.2 i j + (slop f e c).1.2 j i) = _; unfold half; ring
  · show spread (nudgeL S.l f s) e = spread S.l e + s * ∑ i, (slop f e i.succ).2.2.2 i
    unfold LCC9.spread; rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => pl i i.succ
lemma raw1_nudge (F : World k) (f : Event → Fld) (s : ℝ) (z : Event) : raw1 (nudge F f s) z = raw1 F z + s • look1 (f z) := by
  rw [look1_eq]; unfold raw1
  refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext rfl rfl))
  · show -((F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) 0 0) = -(F.g z 0 0) + s * (f z).1.1
    rw [Matrix.add_apply, Matrix.smul_apply, blk00, smul_eq_mul]; ring
  · funext i j; show (F.g z + s • blk (-(f z).1.1) (half (f z).1.2)) i.succ j.succ = F.g z i.succ j.succ + s * half (f z).1.2 i j
    rw [Matrix.add_apply, Matrix.smul_apply, blkss, smul_eq_mul]
end read
end one
end LCC13
