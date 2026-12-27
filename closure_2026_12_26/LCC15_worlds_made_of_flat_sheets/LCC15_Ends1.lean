import LCC15_Relabel2
/-! The times at which two motions are in one state are closed among the times of both. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace Ends
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J : Set ℝ} {A : ℝ} {S S' : Story k}

/-- a world made of flat sheets is one on every shorter stretch of times -/
lemma flat_mono (h : I ⊆ J) (F : Flat K J S) : Flat K I S where
  stuff := F.stuff
  clock := fun e he => F.clock e (h he)
  shape := fun e he => F.shape e (h he)
  round := fun e he => F.round e (h he)
  push := fun e he => F.push e (h he)
  places := fun j e he => F.places j e (h he)

/-- the same places at another time -/
def at_time (e : Event) (s : ℝ) : Event := Fin.cons s fun i => e i.succ
lemma at_self (e : Event) : at_time e (e 0) = e := by
  funext c; refine Fin.cases rfl (fun i => rfl) c
lemma at_cont (e : Event) : Continuous (at_time e) := continuous_pi fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · exact continuous_id
  · exact continuous_const

/-- what is equal at the times T is equal at a time that T comes near to -/
lemma pass {E : Type*} [TopologicalSpace E] [T2Space E] {f g : Event → E} {T : Set ℝ} {e : Event} (hT : e 0 ∈ closure T)
    (cf : ContinuousAt f e) (cg : ContinuousAt g e) (h : ∀ s ∈ T, f (at_time e s) = g (at_time e s)) : f e = g e := by
  have : (𝓝[T] (e 0)).NeBot := mem_closure_iff_nhdsWithin_neBot.1 hT
  have a : Tendsto (at_time e) (𝓝[T] (e 0)) (𝓝 e) := by
    have := (at_cont e).tendsto (e 0); rw [at_self] at this; exact this.mono_left nhdsWithin_le_nhds
  refine tendsto_nhds_unique_of_eventuallyEq (cf.tendsto.comp a) (cg.tendsto.comp a) ?_
  filter_upwards [self_mem_nhdsWithin] with s hs using h s hs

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
end LCC15
