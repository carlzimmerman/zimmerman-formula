import LCC13_Motion
import LCC13_Sums
import LCC19_Statement
/-! For the wider class of motions: what LCC13_Motion proves of a motion, changed in 12 places where the wider class asks for it. What a motion's fields are like at the times J: how smooth, above zero, glued. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}
export LCC13 (sq Sum)
namespace Motion
open LCC13.Motion hiding N P act_c1 dash_ca det even g00 g0s g2 glue_g glue_raw glue_raw1 glue_v glued gs0 gss h h2 hat_raw keep l l2 mk n2 nice obeys plain raw1_ca raw_ca raw_run slow spot_ca symm thr told v v1 vc vd y
section
variable (M : Motion w K J A S)
include M
lemma n1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 S.N e := M.N.1 e he
lemma h2 {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : ContDiffAt ℝ 2 (fun z => S.h z i j) e := contDiffAt_pi.1 (contDiffAt_pi.1 (M.h.1 e he) i) j
lemma l1 {e : Event} (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => S.l z i) e := contDiffAt_euclidean.1 (M.l e he) i
lemma v1 {e : Event} (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (fun z => S.F.v j z i) e := contDiffAt_euclidean.1 ((M.v j).1 e he) i
lemma vd {e : Event} (he : e 0 ∈ J) (j : Fin k) (i : Fin 3) : ContDiffAt ℝ 1 (D 0 fun z => S.F.v j z i) e := (M.v j).2 i e he
lemma det {e : Event} (he : e 0 ∈ J) : 0 < (Matrix.of (S.h e)).det := real_det (M.h.2 e he)
lemma symm {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : S.h e i j = S.h e j i := real_symm (M.h.2 e he) i j
lemma g00 (e : Event) : S.F.g e 0 0 = -(S.N e) ^ 2 := by rw [M.told]; simp
lemma gss (e : Event) (i j : Fin 3) : S.F.g e i.succ j.succ = S.h e i j := by rw [M.told]; simp
lemma g0s (e : Event) (i : Fin 3) : S.F.g e 0 i.succ = 0 := by rw [M.told]; simp
lemma gs0 (e : Event) (i : Fin 3) : S.F.g e i.succ 0 = 0 := by rw [M.told]; simp
lemma g1 {e : Event} (he : e 0 ∈ J) (a b : Fin 4) : ContDiffAt ℝ 1 (fun z => S.F.g z a b) e := by
  refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
  · simp only [M.g00]; exact ((M.n1 he).pow 2).neg
  · simp only [M.g0s]; exact contDiffAt_const
  · simp only [M.gs0]; exact contDiffAt_const
  · simp only [M.gss]; exact (M.h2 he i j).of_le (by norm_num)
lemma plain {e : Event} (he : e 0 ∈ J) : Plain (S.F.g e) where
  off i := ⟨M.g0s e i, M.gs0 e i⟩
  run := by rw [M.g00]; have := pow_pos (M.N.2 e he) 2; linarith
  det := by simp only [M.gss]; exact M.det he
  symm i j := by rw [M.gss, M.gss]; exact M.symm he i j
/-- what the action reads, from the metric and from clock and shape -/
lemma hat_raw {e : Event} (he : e 0 ∈ J) : hat (raw S.F S.l e) = jets S.N S.h S.l S.F e := by
  have n0 := M.N.2 e he
  have r : √(-(S.F.g e 0 0)) = S.N e := by rw [M.g00, neg_neg, Real.sqrt_sq n0.le]
  have d : ∀ i : Fin 3, D i.succ (fun z => -(S.F.g z 0 0)) e / (2 * S.N e) = D i.succ S.N e := fun i => by
    have a : (fun z => -(S.F.g z 0 0)) = fun z => S.N z * S.N z := by funext z; rw [M.g00]; ring
    have dn := (M.n1 he).differentiableAt (by simp)
    rw [a, D_mul dn dn]; field_simp; ring
  unfold hat raw jets
  simp only [r, d, M.gss]; rfl
lemma raw_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (raw S.F S.l) e := by
  have g := fun a b => (M.g1 he a b).continuousAt
  have dg := fun a b c => D_ca (M.g1 he a b) c
  have y := M.y e he; have n := M.even.1 e he; have kp := M.even.2.1 e he; have m := M.even.2.2 e he
  have dn : ∀ i : Fin 3, ContinuousAt (D i.succ (fun z => -(S.F.g z 0 0))) e := fun i => D_ca (M.g1 he 0 0).neg i.succ
  have sp : ContinuousAt (spread S.l) e := by
    unfold LCC9.spread; exact tendsto_finsetSum _ fun i _ => D_ca (M.l1 he i) i.succ
  have pr : ∀ {f : Event → ℝ}, ContDiffAt ℝ 1 f e → ContinuousAt (fun z => (f z, fun i : Fin 3 => D i.succ f z)) e := fun h => h.continuousAt.prodMk (continuousAt_pi.2 fun i => D_ca h i.succ)
  exact ((g 0 0).neg.prodMk (continuousAt_pi.2 dn)).prodMk (((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => g _ _).prodMk (continuousAt_pi.2 fun c => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => dg _ _ c)).prodMk
    (sp.prodMk (((pr y).prodMk ((pr n).prodMk ((pr kp).prodMk (pr m)))).prodMk ((M.P e he).prodMk ((M.keep.1 e he).continuousAt.prodMk ((M.keep.2.1 e he).continuousAt.prodMk (M.keep.2.2 e he).continuousAt))))))
lemma raw1_ca {e : Event} (he : e 0 ∈ J) : ContinuousAt (raw1 S.F) e :=
  (M.g1 he 0 0).continuousAt.neg.prodMk ((continuousAt_pi.2 fun _ => continuousAt_pi.2 fun _ => (M.g1 he _ _).continuousAt).prodMk ((M.y e he).continuousAt.prodMk (M.even.2.1 e he).continuousAt))
lemma raw_run {e : Event} (he : e 0 ∈ J) : 0 < (raw S.F S.l e).1.1 := by have := (M.plain he).run; show 0 < -(S.F.g e 0 0); linarith
lemma nice {e : Event} (he : e 0 ∈ J) : Nice w (hat (raw S.F S.l e)) := by
  rw [M.hat_raw he]; exact ⟨M.N.2 e he, M.h.2 e he, M.thr e he⟩
lemma act_c1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (fun x => Act w (hat x)) (raw S.F S.l e) :=
  ContDiffAt.comp (g := Act w) (f := hat) _ (Act_cd (M.nice he)) (hat_cd (M.raw_run he))
lemma vc {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (S.F.v j) e := ((M.v j).1 e he).continuousAt
lemma spot_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (spot (S.F.v j)) e := by
  have : spot (S.F.v j) = fun e => e + LCC4.emb (S.F.v j e) := funext fun e => LCC4.spot_emb _ _
  rw [this]; exact continuousAt_id.add (LCC4.emb.continuous.continuousAt.comp (M.vc he j))
lemma dash_ca {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (dash (S.F.v j)) e :=
  (PiLp.continuous_toLp 2 _).continuousAt.comp (continuousAt_pi.2 fun i => (M.vd he j i).continuousAt)
lemma glue_g : Glued A S.F.g := fun e i => by rw [M.told, M.told, M.glued.1 e i, M.glued.2.1 e i]
lemma glue_v (j : Fin k) : Glued A (S.F.v j) := M.glued.2.2.2.2.2.2.2.2.2.2.2 j
lemma glue_raw : Glued A (raw S.F S.l) := fun e i => by
  obtain ⟨-, -, gl, gy, gP, gn, gk, gm, gQ, gZ, gX, -⟩ := M.glued
  have gg := M.glue_g
  unfold raw
  have a : ∀ c : Fin 4, D c (fun z => -(S.F.g z 0 0)) (e + A • Pi.single i.succ 1) = D c (fun z => -(S.F.g z 0 0)) e := fun c => (gg.map fun g => -(g 0 0)).D c e i
  have b : ∀ (c : Fin 4) (a b : Fin 4), D c (fun z => S.F.g z a b) (e + A • Pi.single i.succ 1) = D c (fun z => S.F.g z a b) e := fun c a b => (gg.map fun g => g a b).D c e i
  have s : spread S.l (e + A • Pi.single i.succ 1) = spread S.l e := Finset.sum_congr rfl fun m _ => (gl.map fun v => v m).D m.succ e i
  simp only [a, b, s, gg e i, gy e i, gn e i, gk e i, gm e i, gP e i, gQ e i, gZ e i, gX e i, gy.D _ e i, gn.D _ e i, gk.D _ e i, gm.D _ e i]
lemma glue_raw1 : Glued A (raw1 S.F) := fun e i => by
  obtain ⟨-, -, -, gy, -, -, gk, -⟩ := M.glued
  unfold raw1; rw [M.glue_g e i, gy e i, gk e i]
end
end Motion
end LCC19
