import LCC19_Level
import LCC19_p13Eqs
/-! HOW FAST A SLICE GROWS, with one slope of the helper only. Growth is told by the helper's spreading, which here has no jumps and no more. The helper's equation says that growth has no slope against any test, so it is one number on each slice (`level`). The helper's spreading sums to nothing round the box, so that number is told by the shape and the clock's rate alone, and has one continuous slope. So has, then, the helper's spreading, and all that LCC13 reads from it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab)
open LCC10 (Shape Real3 qi up sD)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}

/-! ### a sum over the slice, as time goes on -/
lemma Sum_ca (oJ : IsOpen J) (hA : 0 < A) (ht : t ∈ J) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) (gf : Glued A f) : ContinuousAt (fun s => Sum A s f) t := by
  obtain ⟨δ, δ0, hδ⟩ := Metric.isOpen_iff.1 oJ t ht
  have sub : Icc (t - δ / 2) (t + δ / 2) ⊆ J := fun s hs => hδ (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hs.1, hs.2])
  obtain ⟨B, -, hB⟩ := glued_bdd hA (isCompact_Icc (a := t - δ / 2) (b := t + δ / 2)) sub (f := f) hf gf
  have nb : Icc (t - δ / 2) (t + δ / 2) ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  have cs : ∀ s ∈ J, Cs s f := fun s hs e he => hf e (by rwa [he])
  refine continuousAt_of_dominated (bound := fun _ => B) ?_ ?_ (integrableOn_const (LCC9.cube_compact A).measure_lt_top.ne) ?_
  · filter_upwards [oJ.mem_nhds ht] with s hs using (cs s hs).cont.aestronglyMeasurable
  · filter_upwards [nb] with s hs using Eventually.of_forall fun x => hB _ hs
  · refine Eventually.of_forall fun x => ?_
    have c : Continuous fun s : ℝ => (Fin.cons s x : Event) := continuous_pi fun c => by
      refine Fin.cases ?_ (fun i => ?_) c
      · exact continuous_id
      · exact continuous_const
    exact ContinuousAt.comp (g := f) (f := fun s : ℝ => (Fin.cons s x : Event)) (hf _ ht) c.continuousAt
lemma Sum_c1 (oJ : IsOpen J) (hA : 0 < A) (ht : t ∈ J) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (gf : Glued A f) : ContDiffAt ℝ 1 (fun s => Sum A s f) t := by
  refine contDiffAt_one_iff.2 ⟨fun s => ContinuousLinearMap.toSpanSingleton ℝ (Sum A s (D 0 f)), J, oJ.mem_nhds ht, fun s hs => ?_, fun s hs => (Sum_ddt oJ hA hs hf gf).hasFDerivAt⟩
  have a := Sum_ca oJ hA hs (f := D 0 f) (fun e he => D_ca (hf e he) 0) (gf.D 0)
  have c : Continuous fun x : ℝ => ContinuousLinearMap.toSpanSingleton ℝ x := (ContinuousLinearMap.toSpanSingletonCLE (𝕜 := ℝ) (E := ℝ)).continuous
  exact (c.continuousAt.comp a).continuousWithinAt
/-- a number of the slice, as a field -/
lemma time_c1 {n : WithTop ℕ∞} {f : ℝ → ℝ} {e : Event} (h : ContDiffAt ℝ n f (e 0)) : ContDiffAt ℝ n (fun z : Event => f (z 0)) e := ContDiffAt.comp (g := f) (f := fun z : Event => z 0) e h (contDiffAt_apply _ _ _ _)

section one
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
lemma U_c1 (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => S.U z i j) e := by
  unfold Story.U up; exact ContDiffAt.sum fun l _ => ((q_c2 M he i l).of_le (by norm_num)).mul ((sD_c1 M he 0 l j).div_const 2)
lemma th_c1 : ContDiffAt ℝ 1 S.θ e := by unfold Story.θ; exact ContDiffAt.sum fun i _ => U_c1 M he i i
lemma bend_ca (i j : Fin 3) : ContinuousAt (fun z => S.bend z i j) e := by
  have n := (M.N.2 e he).ne'
  simp only [LCC13.bend_told]
  exact ((sD_c1 M he 0 i j).continuousAt.div (continuousAt_const.mul (n1 M he).continuousAt) (mul_ne_zero two_ne_zero n)).sub
    ((M.h2 he i j).continuousAt.mul (((spread_ca M he).div (root_c2 M he).continuousAt (root_pos M he).ne').div (n1 M he).continuousAt n))
lemma mb_ca (i j : Fin 3) : ContinuousAt (fun z => S.mb z i j) e := by
  unfold Story.mb up; exact tendsto_finsetSum _ fun l _ => (q_c2 M he i l).continuousAt.mul (bend_ca M he l j)
lemma grow_ca : ContinuousAt S.grow e := by
  have : S.grow = fun z => ∑ i, S.mb z i i := funext fun z => grow_sum
  rw [this]; exact tendsto_finsetSum _ fun i _ => mb_ca M he i i
end one

/-- the helper's spreading sums to nothing round the box -/
lemma helper_none (hA : 0 < A) (M : Motion w K J A S) (ht : t ∈ J) : Sum A t (LCC9.spread S.l) = 0 :=
  Sum_div hA (F := fun i e => S.l e i) (fun i _ he => M.l1 (by rwa [he]) i) fun i => M.glued.2.2.1.map fun L => L i

section even
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A)
include M he oJ hA hK
/-- the clock is even: growth is one number on a slice -/
theorem grow_level {e' : Event} (h : e' 0 = e 0) : S.grow e' = S.grow e := by
  have J' : ∀ {z : Event}, z 0 = e 0 → z 0 ∈ J := fun h => by rwa [h]
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  refine level hA (t := e 0) (f := S.grow) (fun z hz => grow_ca M (J' hz)) (glue_grow M) (fun i φ hφ gφ => ?_) h rfl
  have a := law_still oJ hA hK M he (g := cL fun z => φ z • (EuclideanSpace.single i 1 : Space)) (fun z _ => contDiffAt_const.prodMk (contDiffAt_const.prodMk (contDiffAt_const.prodMk (vec_c1 hφ i z)))) ((vec_glue gφ i).map fun v => (0, 0, 0, v)) fun _ => rfl
  have b : ∀ j, Sum A (e 0) (Mt K S j (cL fun z => φ z • (EuclideanSpace.single i 1 : Space))) = 0 := fun j => by
    have : Mt K S j (cL fun z => φ z • (EuclideanSpace.single i 1 : Space)) = fun _ => 0 := funext fun z => by simp [Mt, cL, sq]
    rw [this]; unfold Sum; simp
  rw [Finset.sum_eq_zero fun j _ => b j] at a
  have dv : ∀ z, ∑ m : Fin 3, D m.succ (fun y => (φ y • (EuclideanSpace.single i 1 : Space)) m) z = D i.succ φ z := fun z => by
    have : ∀ m : Fin 3, D m.succ (fun y => (φ y • (EuclideanSpace.single i 1 : Space)) m) z = if m = i then D m.succ φ z else 0 := fun m => by
      by_cases h : m = i
      · subst h; simp
      · simp only [h, ite_false]
        have : (fun y => (φ y • (EuclideanSpace.single i 1 : Space)) m) = fun _ => 0 := funext fun y => by simp [h]
        rw [this, D_none]
    simp only [this, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have : Sum A (e 0) (fun z => Gd w S z (look (cL (fun z => φ z • (EuclideanSpace.single i 1 : Space)) z, slop (cL fun z => φ z • (EuclideanSpace.single i 1 : Space)) z))) = (1 / (4 * Real.pi * w.c.G)) * Sum A (e 0) (fun z => S.grow z * D i.succ φ z) := by
    rw [← Sum_mul]; exact Sum_congr fun z hz => by rw [Gd_L M (J' hz) ((vec_c1 hφ i z).differentiableAt (by simp)), dv]; ring
  rw [this] at a; exact (mul_eq_zero.1 a).resolve_left (by positivity)
/-- growth is told by the shape and the clock's rate alone -/
theorem grow_is : S.grow e = Sum A (e 0) (fun z => S.root z * S.θ z) / Sum A (e 0) (fun z => S.root z * S.N z) := by
  have J' : ∀ {z : Event}, z 0 = e 0 → z 0 ∈ J := fun h => by rwa [h]
  have r : Fn A (e 0) S.root := ⟨fun z hz => (root_c2 M (J' hz)).continuousAt, glue_root M⟩
  have n : Fn A (e 0) S.N := ⟨fun z hz => (n1 M (J' hz)).continuousAt, M.glued.1⟩
  have sp : Fn A (e 0) (LCC9.spread S.l) := ⟨fun z hz => spread_ca M (J' hz), glue_spread M⟩
  have g : Fn A (e 0) S.grow := ⟨fun z hz => grow_ca M (J' hz), glue_grow M⟩
  have p : 0 < Sum A (e 0) fun z => S.root z * S.N z := Sum_pos hA (r.mul n).c (r.mul n).g fun z hz => mul_pos (root0 M (J' hz)) (M.N.2 z (J' hz))
  rw [eq_div_iff p.ne', ← Sum_mul]
  have a : Sum A (e 0) (fun z => S.root z * S.θ z) = Sum A (e 0) fun z => S.root z * (S.N z * S.grow z) + 3 * LCC9.spread S.l z := Sum_congr fun z hz => by
    rw [grow_eq M (J' hz), sig_root M (J' hz)]; ring
  rw [a, SFadd (r.mul (n.mul g)) ((Fn.const _).mul sp), show Sum A (e 0) (fun z => 3 * LCC9.spread S.l z) = 0 by rw [Sum_mul 3]; rw [helper_none hA M he, mul_zero], add_zero]
  exact Sum_congr fun z hz => by rw [grow_level M he oJ hA hK hz]; ring
/-- so it has one continuous slope -/
lemma grow_c1 : ContDiffAt ℝ 1 S.grow e := by
  have r : ∀ z, z 0 ∈ J → ContDiffAt ℝ 1 S.root z := fun z hz => (root_c2 M hz).of_le (by norm_num)
  have gt : Glued A S.θ := by
    have : S.θ = fun z => ∑ i, up (S.q z) (fun i j => sD S.h z 0 i j / 2) i i := rfl
    rw [this]; exact (glue_q M).pair (glue_sD M) fun a b => ∑ i, up a (fun i j => b 0 i j / 2) i i
  have p : 0 < Sum A (e 0) fun z => S.root z * S.N z := by
    have J' : ∀ {z : Event}, z 0 = e 0 → z 0 ∈ J := fun h => by rwa [h]
    exact Sum_pos hA (fun z hz => (r z (J' hz)).continuousAt.mul (n1 M (J' hz)).continuousAt) ((glue_root M).pair M.glued.1 fun a b => a * b) fun z hz => mul_pos (root0 M (J' hz)) (M.N.2 z (J' hz))
  have a := (Sum_c1 oJ hA he (f := fun z => S.root z * S.θ z) (fun z hz => (r z hz).mul (th_c1 M hz)) ((glue_root M).pair gt fun a b => a * b)).div
    (Sum_c1 oJ hA he (f := fun z => S.root z * S.N z) (fun z hz => (r z hz).mul (n1 M hz)) ((glue_root M).pair M.glued.1 fun a b => a * b)) p.ne'
  refine (time_c1 (e := e) a).congr_of_eventuallyEq ?_
  filter_upwards [(continuous_apply (0 : Fin 4)).continuousAt.preimage_mem_nhds (oJ.mem_nhds he)] with z hz using grow_is M hz oJ hA hK
lemma sig_c1 : ContDiffAt ℝ 1 S.sig e := by
  have a := (((th_c1 M he).sub ((n1 M he).mul (grow_c1 M he oJ hA hK))).div_const 3)
  refine a.congr_of_eventuallyEq ?_
  filter_upwards [(continuous_apply (0 : Fin 4)).continuousAt.preimage_mem_nhds (oJ.mem_nhds he)] with z hz
  have := grow_eq M hz; show S.sig z = (S.θ z - S.N z * S.grow z) / 3; linarith
lemma spread_c1 : ContDiffAt ℝ 1 (fun z => LCC9.spread S.l z) e := by
  refine (((root_c2 M he).of_le (by norm_num)).mul (sig_c1 M he oJ hA hK)).congr_of_eventuallyEq ?_
  filter_upwards [(continuous_apply (0 : Fin 4)).continuousAt.preimage_mem_nhds (oJ.mem_nhds he)] with z hz using sig_root M hz
lemma bend_c1 (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => S.bend z i j) e := by
  have n := (M.N.2 e he).ne'
  simp only [LCC13.bend_told]
  exact ((sD_c1 M he 0 i j).div (contDiffAt_const.mul (n1 M he)) (mul_ne_zero two_ne_zero n)).sub
    (((M.h2 he i j).of_le (by norm_num)).mul (((spread_c1 M he oJ hA hK).div ((root_c2 M he).of_le (by norm_num)) (root_pos M he).ne').div (n1 M he) n))
lemma mb_c1 (i j : Fin 3) : ContDiffAt ℝ 1 (fun z => S.mb z i j) e := by
  unfold Story.mb up; exact ContDiffAt.sum fun l _ => ((q_c2 M he i l).of_le (by norm_num)).mul (bend_c1 M he oJ hA hK l j)
lemma kk_c1 : ContDiffAt ℝ 1 S.kk e := by
  unfold Story.kk; exact ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (mb_c1 M he oJ hA hK i j).mul (mb_c1 M he oJ hA hK j i)
end even
/-- growth has no slope along a slice -/
theorem grow_even (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : D i.succ S.grow e = 0 := by
  have d := (grow_c1 M he oJ hA hK).differentiableAt (by simp)
  have l := D_line d i.succ
  have q : (fun r : ℝ => S.grow (e + r • (Pi.single i.succ 1 : Event))) = fun _ => S.grow e := funext fun r => grow_level M he oJ hA hK (by simp [(Fin.succ_ne_zero i).symm])
  rw [q] at l; exact l.unique (hasDerivAt_const _ _)
end LCC19
