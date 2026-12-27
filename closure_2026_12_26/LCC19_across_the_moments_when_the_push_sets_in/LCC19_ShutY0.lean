import LCC19_ShutY
/-! Y0 AND Y3. A motion of the first set passes any moments that do not pile up; to the moments of a world that passes one may add others; and it does so on every shorter stretch of times. With this, X2's step at one moment and Y1 for the course give Y3. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC10 (Real3)
open LCC15 (pt Carried Within Look One Matter Close)
open LCC18 (Sheets Wave)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J Z Z' : Set ℝ} {A z : ℝ} {S : Story k}
/-- the moments of both together do not pile up -/
lemma apart_union (a : Apart J Z) (b : Apart J Z') : Apart J (Z ∪ Z') := fun s hs => by
  filter_upwards [a s hs, b s hs] with u h h' q using q.elim h h'
lemma apart_mono (h : I ⊆ J) (a : Apart J Z) : Apart I Z := fun s hs => a s (h hs)
/-- what closes up at the moments Z and has no jump elsewhere closes up at more moments -/
lemma closes_more {f : Event → ℝ} (c : Closes J Z f) (o : ∀ e, e 0 ∈ J \ Z → ContinuousAt f e) : Closes J (Z ∪ Z') f := fun e he => by
  have m : 𝓝[{u : Event | u 0 ∉ Z ∪ Z'}] e ≤ 𝓝[{u : Event | u 0 ∉ Z}] e := nhdsWithin_mono e fun u hu q => hu (.inl q)
  by_cases h : e 0 ∈ Z
  · obtain ⟨y, t⟩ := c e ⟨he.1, h⟩; exact ⟨y, t.mono_left m⟩
  · exact ⟨f e, (o e ⟨he.1, h⟩).tendsto.mono_left nhdsWithin_le_nhds⟩
/-- how fast the shape changes is bounded near a time at which the world is a motion -/
lemma rate_near (oJ : IsOpen J) (hA : 0 < A) (M : Motion w K J A S) {s : ℝ} (hs : s ∈ J) : ∃ B : ℝ, ∀ᶠ u in 𝓝 s, ∀ e, e 0 = u → ∀ i j, |D 0 (fun z => S.h z i j) e| ≤ B := by
  obtain ⟨r, r0, hr⟩ := Metric.nhds_basis_closedBall.mem_iff.1 (oJ.mem_nhds hs)
  have b : ∀ i j : Fin 3, ∃ B, 0 ≤ B ∧ ∀ e : Event, e 0 ∈ Metric.closedBall s r → ‖D 0 (fun z => S.h z i j) e‖ ≤ B := fun i j =>
    glued_bdd hA (isCompact_closedBall s r) hr (f := D 0 fun z => S.h z i j) (fun e he => (D_c1 (M.h2 he i j) 0).continuousAt) ((M.glued.2.1.map fun h => h i j).D 0)
  choose B B0 hB using b
  refine ⟨∑ i, ∑ j, B i j, Filter.eventually_of_mem (Metric.closedBall_mem_nhds s r0) fun u hu e he i j => ?_⟩
  refine (hB i j e (by rw [he]; exact hu)).trans ?_
  exact (Finset.single_le_sum (f := fun j => B i j) (fun j _ => B0 i j) (Finset.mem_univ j)).trans (Finset.single_le_sum (f := fun i => ∑ j, B i j) (fun i _ => Finset.sum_nonneg fun j _ => B0 i j) (Finset.mem_univ i))
/-- TO THE MOMENTS OF A WORLD THAT PASSES ONE MAY ADD OTHERS -/
theorem more (oJ : IsOpen J) (ap : Apart J Z) (hA : 0 < A) (hK : Stuff K A) (P : Passes w K J Z A S) : Passes w K J (Z ∪ Z') A S := by
  have M := P.between
  have U := open_off oJ ap
  have q := P.toJoined
  have sm : J \ (Z ∪ Z') ⊆ J \ Z := fun s h => ⟨h.1, fun a => h.2 (.inl a)⟩
  exact
  { between := Relabel.motion_mono sm M
    N := fun e he => ⟨(cN q).ca e he.1, N0 q he.1⟩
    slope := fun c => closes_more (P.slope c) fun e he => D_ca (M.N.1 e he) c.succ
    h := fun e he => ⟨ch_all q he.1, real q he.1⟩
    bent := fun i j c => ⟨closes_more (P.bent i j c).1 fun e he => (D_c1 (M.h2 he i j) c.succ).continuousAt, fun d => closes_more ((P.bent i j c).2 d) fun e he => D_ca (D_c1 (M.h2 he i j) d.succ) c.succ⟩
    rate := fun s hs => by
      by_cases h : s ∈ Z
      · exact P.rate s ⟨hs.1, h⟩
      · obtain ⟨B, b⟩ := rate_near U hA M (s := s) ⟨hs.1, h⟩
        exact ⟨B, nhdsWithin_le_nhds b⟩
    push := fun e he => ⟨(cy q).ca e he.1, cPall q he.1⟩
    even := fun e he => ⟨(cnu q).ca e he.1, (ckap q).ca e he.1, (cmu q).ca e he.1⟩
    v := fun j e he => v_c1 q j he.1
    slow := fun j e he => slow' q j he.1
    bend := fun i j => ⟨closes_more (P.bend i j).1 fun e he => (bend_c1 M he U hA hK i j).continuousAt, fun c => closes_more ((P.bend i j).2 c) fun e he => D_ca (bend_c1 M he U hA hK i j) c.succ⟩ }
/-- a motion passes: no moment at all is set apart -/
lemma none_apart (M : Motion w K J A S) : Passes w K J ∅ A S where
  between := Relabel.motion_mono sdiff_subset M
  N _ he := he.2.elim
  slope _ _ he := he.2.elim
  h _ he := he.2.elim
  bent _ _ _ := ⟨fun _ he => he.2.elim, fun _ _ he => he.2.elim⟩
  rate _ hz := hz.2.elim
  push _ he := he.2.elim
  even _ he := he.2.elim
  v _ _ he := he.2.elim
  slow _ _ he := he.2.elim
  bend _ _ := ⟨fun _ he => he.2.elim, fun _ _ he => he.2.elim⟩
lemma passes_mono (h : I ⊆ J) (P : Passes w K J Z A S) : Passes w K I Z A S where
  between := Relabel.motion_mono (sdiff_subset_sdiff_left h) P.between
  N e he := P.N e ⟨h he.1, he.2⟩
  slope c e he := P.slope c e ⟨h he.1, he.2⟩
  h e he := P.h e ⟨h he.1, he.2⟩
  bent i j c := ⟨fun e he => (P.bent i j c).1 e ⟨h he.1, he.2⟩, fun d e he => (P.bent i j c).2 d e ⟨h he.1, he.2⟩⟩
  rate z hz := P.rate z ⟨h hz.1, hz.2⟩
  push e he := P.push e ⟨h he.1, he.2⟩
  even e he := P.even e ⟨h he.1, he.2⟩
  v j e he := P.v j e ⟨h he.1, he.2⟩
  slow j e he := P.slow j e ⟨h he.1, he.2⟩
  bend i j := ⟨fun e he => (P.bend i j).1 e ⟨h he.1, he.2⟩, fun c e he => (P.bend i j).2 c e ⟨h he.1, he.2⟩⟩
end Shut
open Shut
theorem y0 : Y0 := fun k w K J Z A S oJ ap hA hK => ⟨fun M => by
  have := more (Z' := Z) oJ (Z := ∅) (fun _ _ => .of_forall fun _ => notMem_empty _) hA hK (none_apart M)
  rwa [empty_union] at this, fun _ _ P => more oJ ap hA hK P⟩
theorem y3 : Y3 := by
  intro k w K J Z A B t S oJ ap ht hA hK hC thr P F W
  have U := open_off oJ ap
  obtain ⟨eta, e0, H⟩ := beside U ht hA hK hC (fun e he => thr e he.1) P.between (sheets_mono sdiff_subset F) W
  refine ⟨eta, e0, fun I Z' S' oI tI sI ap' nt P' F' m b v pc c => ?_⟩
  have apI := apart_mono sI ap
  have both := apart_union apI ap'
  have oU := open_off oI both
  have sub : I \ (Z ∪ Z') ⊆ J \ Z := fun s h => ⟨sI h.1, fun q => h.2 (.inl q)⟩
  have sub' : I \ (Z ∪ Z') ⊆ I \ Z' := fun s h => ⟨h.1, fun q => h.2 (.inr q)⟩
  have tU : t ∈ I \ (Z ∪ Z') := ⟨tI, fun q => q.elim ht.2 nt⟩
  have o := H (I \ (Z ∪ Z')) S' oU tU sub (Relabel.motion_mono sub' P'.between) (sheets_mono sdiff_subset F') m b v pc c
  refine ⟨o, fun cI pc' W' I' => ?_⟩
  have Q' : Passes w K I (Z ∪ Z') A S' := by rw [union_comm]; exact more oI ap' hA hK P'
  exact y1 k w K I (Z ∪ Z') A B t S S' oI cI both tU hA hK hC (fun e he => thr e (sI he)) (more oI apI hA hK (passes_mono sI P)) Q' (sheets_mono sI F) F' o.look pc' W' I'
end LCC19
