import LCC15_Ends1
import LCC19_Statement
import LCC19_p15Relabel2
/-! For the wider class of motions: what LCC15_Ends1 proves of a motion, word for word. The times at which two motions are in one state are closed among the times of both. -/
open MeasureTheory Set Filter Topology
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
namespace Ends
open LCC15.Ends hiding look_all look_closed speed_cont usual_cont
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J : Set ℝ} {A : ℝ} {S S' : Story k}
lemma usual_cont (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) : ContinuousAt S.usual e :=
  continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => by
    have a : ContDiffAt ℝ 2 (fun z => S.h z i j) e := contDiffAt_pi.1 (contDiffAt_pi.1 (M.h.1 e he) i) j
    have b : ContinuousAt (D 0 fun z => S.h z i j) e :=
      ((a.fderiv_right (m := 1) (by norm_num)).continuousAt).clm_apply continuousAt_const
    exact b.div (continuousAt_const.mul (M.N.1 e he).continuousAt) (mul_ne_zero two_ne_zero (M.N.2 e he).ne')
lemma speed_cont (M : Motion w K J A S) (j : Fin k) {e : Event} (he : e 0 ∈ J) : ContinuousAt (S.speed j) e :=
  continuousAt_pi.2 fun i => (speed_c1 M he j i).continuousAt
/-- one state at the times T, one state at a time that T comes near to -/
lemma look_closed (M : Motion w K J A S) (M' : Motion w K J A S') {T : Set ℝ} (h : ∀ s ∈ T, Look K s S S') {s : ℝ} (hs : s ∈ J) (c : s ∈ closure T) :
    Look K s S S' where
  shape := by
    rintro e rfl
    exact pass c (M'.h.1 e hs).continuousAt (M.h.1 e hs).continuousAt fun s i => (h s i).shape _ rfl
  usual := by
    rintro e rfl
    exact pass c (usual_cont M' hs) (usual_cont M hs) fun s i => (h s i).usual _ rfl
  spots := by
    rintro j e rfl m
    exact pass c ((M'.v j).1 e hs).continuousAt ((M.v j).1 e hs).continuousAt fun s i => (h s i).spots j _ rfl m
  speed := by
    rintro j e rfl m
    exact pass c (speed_cont M' j hs) (speed_cont M j hs) fun s i => (h s i).speed j _ rfl m
/-- one state at one time, and each time of one state has others all around it: one state at all times -/
lemma look_all (cJ : IsPreconnected J) (M : Motion w K J A S) (M' : Motion w K J A S') {t : ℝ} (ht : t ∈ J) (L : Look K t S S')
    (o : ∀ s ∈ J, Look K s S S' → ∀ᶠ r in 𝓝 s, Look K r S S') : ∀ s ∈ J, Look K s S S' := by
  let U := interior {s | Look K s S S'}
  have W : U ⊆ {s | Look K s S S'} := interior_subset
  have a : J ⊆ U := by
    refine cJ.subset_of_closure_inter_subset isOpen_interior ⟨t, ht, mem_interior_iff_mem_nhds.2 (o t ht L)⟩ ?_
    rintro s ⟨c, hs⟩
    exact mem_interior_iff_mem_nhds.2 (o s hs (look_closed M M' (T := U) (fun r hr => W hr) hs c))
  exact fun s hs => W (a hs)
end Ends
end LCC19
