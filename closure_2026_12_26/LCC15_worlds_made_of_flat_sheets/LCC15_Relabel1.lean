import LCC15_Statement
import LCC13_Proof
/-! Bits of matter without rest mass and without charge do not enter the action: their places can be told otherwise. And a motion stays one on a shorter stretch of times. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
namespace Relabel
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {I J : Set ℝ} {A : ℝ}

/-- the same places near every label that has rest mass or charge -/
def Twin (K : Fin k → Kind) (v v2 : Fin k → Event → Space) : Prop := ∀ j e, ((K j).M (place e) = 0 ∧ (K j).m (place e) = 0) ∨ v2 j =ᶠ[𝓝 e] v j

lemma dens_twin {F : World k} {v2 : Fin k → Event → Space} (h : Twin K F.v v2) (L : Event → Space) (e : Event) :
    LCC11.dens w K { F with v := v2 } L e = LCC11.dens w K F L e := by
  unfold LCC11.dens LCC9.dens LCC3.dens
  have : ∀ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (F.g (spot (v2 j) e)) (F.y (spot (v2 j) e)) (F.kap (spot (v2 j) e)) (pace (v2 j) e)
      = bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (F.g (spot (F.v j) e)) (F.y (spot (F.v j) e)) (F.kap (spot (F.v j) e)) (pace (F.v j) e) := fun j => by
    rcases h j e with ⟨a, b⟩ | a
    · simp [bit, a, b]
    · have s : spot (v2 j) e = spot (F.v j) e := by unfold spot; rw [a.eq_of_nhds]
      have p : pace (v2 j) e = pace (F.v j) e := by
        unfold pace; congr 1; funext i; unfold D
        have q : (fun z => v2 j z i) =ᶠ[𝓝 e] fun z => F.v j z i := a.fun_comp fun u : Space => u i
        rw [q.fderiv_eq]
      rw [s, p]
  simp only [this]

lemma change_twin {F G : World k} {v2 u2 : Fin k → Event → Space} (h : Twin K F.v v2) (h' : Twin K G.v u2) (L L' : Event → Space) :
    LCC12.change w K { F with v := v2 } L { G with v := u2 } L' = LCC12.change w K F L G L' := by
  unfold LCC12.change; simp only [dens_twin h, dens_twin h']

lemma steady_twin {F : World k} {L : Event → Space} {v2 : Fin k → Event → Space} (h : Twin K F.v v2) (O : LCC12.Steady w K J F L) :
    LCC12.Steady w K J { F with v := v2 } L where
  metric H a b := (O.metric H a b).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with g := fun e => F.g e + s • H e }) h h L L)
  y f a := (O.y f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with y := fun e => F.y e + s * f e }) h h L L)
  nu f a := (O.nu f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with nu := fun e => F.nu e + s * f e }) h h L L)
  kap f a := (O.kap f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with kap := fun e => F.kap e + s * f e }) h h L L)
  mu f a := (O.mu f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with mu := fun e => F.mu e + s * f e }) h h L L)
  P f a := (O.P f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with P := fun e => F.P e + s • f e }) h h L L)
  Q f a := (O.Q f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with Q := fun e => F.Q e + s • f e }) h h L L)
  Z f a := (O.Z f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with Z := fun e => F.Z e + s • f e }) h h L L)
  Xi f a := (O.Xi f a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := { F with Xi := fun e => F.Xi e + s • f e }) h h L L)
  v j V a := (O.v j V a).congr_of_eventuallyEq (Eventually.of_forall fun s =>
    change_twin (G := { F with v := Function.update F.v j fun e => F.v j e + s • V e }) h (fun i e => by
      rcases h i e with z | z
      · exact Or.inl z
      · refine Or.inr ?_
        by_cases c : i = j
        · subst c; simp only [Function.update_self]
          filter_upwards [z] with x hx; rw [hx]
        · simp only [Function.update_of_ne c]; exact z) L L)
  helper V a := (O.helper V a).congr_of_eventuallyEq (Eventually.of_forall fun s => change_twin (G := F) h h L _)

lemma bump_mono {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E} (h : I ⊆ J) (b : LCC3.Bump I f) : LCC3.Bump J f := ⟨b.1, b.2.1, fun e he => h (b.2.2 e he)⟩
lemma steady_mono {F : World k} {L : Event → Space} (h : I ⊆ J) (O : LCC12.Steady w K J F L) : LCC12.Steady w K I F L where
  metric H a b := O.metric H a fun i j => bump_mono h (b i j)
  y f a := O.y f (bump_mono h a)
  nu f a := O.nu f (bump_mono h a)
  kap f a := O.kap f (bump_mono h a)
  mu f a := O.mu f (bump_mono h a)
  P f a := O.P f (bump_mono h a)
  Q f a := O.Q f (bump_mono h a)
  Z f a := O.Z f (bump_mono h a)
  Xi f a := O.Xi f (bump_mono h a)
  v j f a := O.v j f (bump_mono h a)
  helper f a := O.helper f (bump_mono h a)

/-- a motion is one on every shorter stretch of times -/
lemma motion_mono {S : Story k} (h : I ⊆ J) (M : Motion w K J A S) : Motion w K I A S where
  told := M.told
  N := ⟨fun e he => M.N.1 e (h he), fun e he => M.N.2 e (h he)⟩
  h := ⟨fun e he => M.h.1 e (h he), fun e he => M.h.2 e (h he)⟩
  l := fun e he => M.l e (h he)
  y := fun e he => M.y e (h he)
  P := fun e he => M.P e (h he)
  even := ⟨fun e he => M.even.1 e (h he), fun e he => M.even.2.1 e (h he), fun e he => M.even.2.2 e (h he)⟩
  keep := ⟨fun e he => M.keep.1 e (h he), fun e he => M.keep.2.1 e (h he), fun e he => M.keep.2.2 e (h he)⟩
  v := fun j => ⟨fun e he => (M.v j).1 e (h he), fun i e he => (M.v j).2 i e (h he)⟩
  slow := fun j e he => M.slow j e (h he)
  glued := M.glued
  thr := fun e he => M.thr e (h he)
  obeys := steady_mono h M.obeys

/-- what is above zero on the slice t, has no jumps and fits the box is above zero for a while -/
lemma tube {t : ℝ} (hA : 0 < A) {f : Event → ℝ} (c : ∀ e, e 0 = t → ContinuousAt f e) (g : LCC9.Glued A f) (p : ∀ e, e 0 = t → 0 < f e) :
    ∀ᶠ s in 𝓝 t, ∀ e, e 0 = s → 0 < f e := by
  have cc : Continuous fun q : ℝ × (Fin 3 → ℝ) => (Fin.cons q.1 q.2 : Event) := continuous_pi fun c => by
    refine Fin.cases ?_ (fun i => ?_) c
    · exact continuous_fst
    · exact (continuous_apply i).comp continuous_snd
  have a : ∀ᶠ s in 𝓝 t, ∀ x ∈ LCC9.cube A, 0 < f (Fin.cons s x) :=
    (LCC9.cube_compact A).eventually_forall_of_forall_eventually fun x _ => by
      have z : ContinuousAt (fun q : ℝ × (Fin 3 → ℝ) => f (Fin.cons q.1 q.2)) (t, x) :=
        ContinuousAt.comp (g := f) (f := fun q : ℝ × (Fin 3 → ℝ) => (Fin.cons q.1 q.2 : Event)) (c (Fin.cons t x) rfl) cc.continuousAt
      exact z.eventually (lt_mem_nhds (p (Fin.cons t x) rfl))
  filter_upwards [a] with s hs e he
  rw [← back_same g e]
  have : back A e = Fin.cons s fun i => back A e i.succ := by rw [← he, ← back_time A e]; exact (Fin.cons_self_tail _).symm
  rw [this]; exact hs _ ⟨fun i => (back_mem hA e i).1, fun i => (back_mem hA e i).2⟩
end Relabel
end LCC15
