import LCC19_Cut
/-! THE FIRST CHANGE WHERE THINGS JUMP. A density is a function of what it reads, with one continuous slope; what it reads comes to a value from before and to a value from after at finitely many moments, and has no jump elsewhere. Then the sum over space-time still has a first change, and it is the sum of the changes event by event. Calculus only. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC20
open LCC1 LCC2 LCC3

/-- one moment has no volume in space-time -/
lemma ae_ne (z : ℝ) : ∀ᵐ e : Event, e 0 ≠ z := Measure.ae_eval_ne (μ := fun _ : Fin 4 => (volume : Measure ℝ)) 0 z
lemma ae_off {Z : Set ℝ} (fZ : Z.Finite) : ∀ᵐ e : Event, e 0 ∉ Z := by
  have : ∀ᵐ e : Event, ∀ z ∈ Z, e 0 ≠ z := (ae_ball_iff fZ.countable).2 fun z _ => ae_ne z
  filter_upwards [this] with e he h using he _ h rfl
lemma off_open {Z : Set ℝ} (fZ : Z.Finite) : IsOpen {e : Event | e 0 ∉ Z} := by
  have c : Continuous fun e : Event => e 0 := continuous_apply 0
  exact fZ.isClosed.isOpen_compl.preimage c
lemma off_meas {Z : Set ℝ} (fZ : Z.Finite) : MeasurableSet {e : Event | e 0 ∉ Z} := (off_open fZ).measurableSet

/-- the first change under the sum over a bounded piece, from one bound near each event -/
theorem varyZ {g g' : ℝ → Event → ℝ} {C : Set Event} {Z : Set ℝ} (hC : IsCompact C) (fZ : Z.Finite)
    (h : ∀ a ∈ C, ∃ B : ℝ, ∀ᶠ p : ℝ × Event in 𝓝 ((0 : ℝ), a), p.2 ∈ C → p.2 0 ∉ Z → ContinuousAt (g p.1) p.2 ∧ ContinuousAt (g' 0) p.2 ∧ HasDerivAt (fun s => g s p.2) (g' p.1 p.2) p.1 ∧ |g' p.1 p.2| ≤ B) :
    IntegrableOn (g' 0) C ∧ HasDerivAt (fun s => ∫ e in C, (g s e - g 0 e)) (∫ e in C, g' 0 e) 0 := by
  -- one bound for all of the piece
  have all : ∃ B : ℝ, ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e ∈ C, e ∈ C → e 0 ∉ Z → ContinuousAt (g s) e ∧ ContinuousAt (g' 0) e ∧ HasDerivAt (fun s => g s e) (g' s e) s ∧ |g' s e| ≤ B := by
    refine hC.induction_on (p := fun K => ∃ B : ℝ, ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e ∈ K, e ∈ C → e 0 ∉ Z → ContinuousAt (g s) e ∧ ContinuousAt (g' 0) e ∧ HasDerivAt (fun s => g s e) (g' s e) s ∧ |g' s e| ≤ B) ?_ ?_ ?_ ?_
    · exact ⟨0, Eventually.of_forall fun _ e he => absurd he (notMem_empty e)⟩
    · rintro K L KL ⟨B, hB⟩; exact ⟨B, hB.mono fun s hs e he => hs e (KL he)⟩
    · rintro K L ⟨B, hB⟩ ⟨B', hB'⟩
      refine ⟨max B B', ?_⟩
      filter_upwards [hB, hB'] with s h1 h2 e he eC eZ
      rcases he with q | q
      · obtain ⟨a, b, c, d⟩ := h1 e q eC eZ; exact ⟨a, b, c, d.trans (le_max_left _ _)⟩
      · obtain ⟨a, b, c, d⟩ := h2 e q eC eZ; exact ⟨a, b, c, d.trans (le_max_right _ _)⟩
    · intro a ha
      obtain ⟨B, hB⟩ := h a ha
      rw [nhds_prod_eq] at hB
      obtain ⟨U, hU, V, hV, UV⟩ := Filter.eventually_prod_iff.1 hB
      exact ⟨{e | V e}, mem_nhdsWithin_of_mem_nhds hV, B, hU.mono fun s hs e he => UV hs he⟩
  obtain ⟨B, hB⟩ := all
  have off : ∀ᵐ e ∂(volume.restrict C : Measure Event), e ∈ C ∧ e 0 ∉ Z := (ae_restrict_mem hC.measurableSet).and (ae_restrict_of_ae (ae_off fZ))
  have mC : MeasurableSet (C ∩ {e : Event | e 0 ∉ Z}) := hC.measurableSet.inter (off_meas fZ)
  have same : (volume.restrict C : Measure Event) = volume.restrict (C ∩ {e : Event | e 0 ∉ Z}) := by
    refine Measure.restrict_congr_set ?_
    filter_upwards [ae_off fZ] with e he
    exact propext ⟨fun q => ⟨q, he⟩, fun q => q.1⟩
  have meas : ∀ f : Event → ℝ, (∀ e ∈ C, e 0 ∉ Z → ContinuousAt f e) → AEStronglyMeasurable f (volume.restrict C) := fun f hf => by
    rw [same]; exact ContinuousOn.aestronglyMeasurable (fun e he => (hf e he.1 he.2).continuousWithinAt) mC
  have at0 := hB.self_of_nhds
  have fin : IsFiniteMeasure (volume.restrict C : Measure Event) := ⟨by rw [Measure.restrict_apply_univ]; exact hC.measure_lt_top⟩
  refine hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict C) (F := fun s e => g s e - g 0 e) (F' := g') (x₀ := (0 : ℝ)) (bound := fun _ => B) hB ?_ ?_ ?_ ?_ (integrable_const B) ?_
  · filter_upwards [hB] with s hs
    exact meas _ fun e he hz => (hs e he he hz).1.sub (at0 e he he hz).1
  · simp only [sub_self]; exact integrable_zero _ _ _
  · exact meas _ fun e he hz => (at0 e he he hz).2.1
  · filter_upwards [off] with e he s hs
    rw [Real.norm_eq_abs]; exact (hs e he.1 he.1 he.2).2.2.2
  · filter_upwards [off] with e he s hs
    exact ((hs e he.1 he.1 he.2).2.2.1).sub_const _

/-- THE SAME FOR A SMOOTH FUNCTION OF WHAT IS READ. X s e: what is read at the event e of the fields changed by s; X' its rate -/
theorem varyX {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] {Φ : Q → ℝ} {X X' : ℝ → Event → Q} {C : Set Event} {Z : Set ℝ} (hC : IsCompact C) (fZ : Z.Finite)
    (d : ∀ e ∈ C, e 0 ∉ Z → ∀ s, HasDerivAt (fun s => X s e) (X' s e) s) (cX : ∀ s, ∀ e ∈ C, e 0 ∉ Z → ContinuousAt (X s) e) (cX' : ∀ e ∈ C, e 0 ∉ Z → ContinuousAt (X' 0) e)
    (l0 : ∀ a ∈ C, a 0 ∉ Z → ∃ x x', ContDiffAt ℝ 1 Φ x ∧ Tendsto (fun p : ℝ × Event => (X p.1 p.2, X' p.1 p.2)) (𝓝 0 ×ˢ 𝓝 a) (𝓝 (x, x')))
    (lb : ∀ a ∈ C, a 0 ∈ Z → ∃ x x', ContDiffAt ℝ 1 Φ x ∧ Tendsto (fun p : ℝ × Event => (X p.1 p.2, X' p.1 p.2)) (𝓝 0 ×ˢ 𝓝[{u | u 0 < a 0}] a) (𝓝 (x, x')))
    (la : ∀ a ∈ C, a 0 ∈ Z → ∃ x x', ContDiffAt ℝ 1 Φ x ∧ Tendsto (fun p : ℝ × Event => (X p.1 p.2, X' p.1 p.2)) (𝓝 0 ×ˢ 𝓝[{u | a 0 < u 0}] a) (𝓝 (x, x'))) :
    IntegrableOn (fun e => fderiv ℝ Φ (X 0 e) (X' 0 e)) C ∧ HasDerivAt (fun s => ∫ e in C, (Φ (X s e) - Φ (X 0 e))) (∫ e in C, fderiv ℝ Φ (X 0 e) (X' 0 e)) 0 := by
  -- near a value at which the density is smooth it is smooth, and its rate is bounded
  have near : ∀ {l : Filter (ℝ × Event)} {x x' : Q}, ContDiffAt ℝ 1 Φ x → Tendsto (fun p : ℝ × Event => (X p.1 p.2, X' p.1 p.2)) l (𝓝 (x, x')) →
      ∀ᶠ p in l, ContDiffAt ℝ 1 Φ (X p.1 p.2) ∧ |fderiv ℝ Φ (X p.1 p.2) (X' p.1 p.2)| ≤ |fderiv ℝ Φ x x'| + 1 := fun {l x x'} cx t => by
    have t1 := (continuous_fst.tendsto (x, x')).comp t; have t2 := (continuous_snd.tendsto (x, x')).comp t
    have a := t1.eventually (cx.eventually (by simp))
    have f1 : Tendsto (fun p : ℝ × Event => fderiv ℝ Φ (X p.1 p.2)) l (𝓝 (fderiv ℝ Φ x)) := ((cx.fderiv_right (m := 0) (by simp)).continuousAt.tendsto).comp t1
    have b : Tendsto (fun p : ℝ × Event => fderiv ℝ Φ (X p.1 p.2) (X' p.1 p.2)) l (𝓝 (fderiv ℝ Φ x x')) :=
      ((isBoundedBilinearMap_apply (𝕜 := ℝ) (E := Q) (F := ℝ)).continuous.tendsto (fderiv ℝ Φ x, x')).comp (f1.prodMk_nhds t2)
    filter_upwards [a, b.abs.eventually (eventually_le_nhds (lt_add_one |fderiv ℝ Φ x x'|))] with p h1 h2 using ⟨h1, h2⟩
  have go : ∀ {p : ℝ × Event} {B : ℝ}, (ContDiffAt ℝ 1 Φ (X p.1 p.2) ∧ |fderiv ℝ Φ (X p.1 p.2) (X' p.1 p.2)| ≤ B) → p.2 ∈ C → p.2 0 ∉ Z → ContDiffAt ℝ 1 Φ (X 0 p.2) →
      ContinuousAt (fun e => Φ (X p.1 e)) p.2 ∧ ContinuousAt (fun e => fderiv ℝ Φ (X 0 e) (X' 0 e)) p.2 ∧ HasDerivAt (fun s => Φ (X s p.2)) (fderiv ℝ Φ (X p.1 p.2) (X' p.1 p.2)) p.1 ∧ |fderiv ℝ Φ (X p.1 p.2) (X' p.1 p.2)| ≤ B := fun {p B} h hp hz h0 => by
    refine ⟨h.1.continuousAt.comp (cX _ _ hp hz), ?_, ?_, h.2⟩
    · exact (ContinuousAt.comp (g := fderiv ℝ Φ) (f := X 0) ((h0.fderiv_right (m := 0) (by simp)).continuousAt) (cX 0 _ hp hz)).clm_apply (cX' _ hp hz)
    · exact ((h.1.differentiableAt (by simp)).hasFDerivAt).comp_hasDerivAt p.1 (d _ hp hz p.1)
  have at0 : ∀ e ∈ C, e 0 ∉ Z → ContDiffAt ℝ 1 Φ (X 0 e) := fun e he hz => by
    obtain ⟨x, x', cx, t⟩ := l0 e he hz
    have a : Tendsto (fun p : ℝ × Event => X p.1 p.2) (𝓝 0 ×ˢ 𝓝 e) (𝓝 x) := (continuous_fst.tendsto (x, x')).comp t
    have b : Tendsto (fun y : Event => X 0 y) (𝓝 e) (𝓝 x) := a.comp (tendsto_const_nhds.prodMk tendsto_id)
    have q : X 0 e = x := tendsto_nhds_unique (cX 0 e he hz).tendsto b
    rwa [q]
  refine varyZ (g := fun s e => Φ (X s e)) (g' := fun s e => fderiv ℝ Φ (X s e) (X' s e)) hC fZ fun a ha => ?_
  by_cases hz : a 0 ∈ Z
  · obtain ⟨x, x', cx, t⟩ := lb a ha hz
    obtain ⟨y, y', cy, u⟩ := la a ha hz
    refine ⟨max (|fderiv ℝ Φ x x'| + 1) (|fderiv ℝ Φ y y'| + 1), ?_⟩
    have ev : ∀ {O : Set Event} {q : ℝ × Event → Prop}, (∀ᶠ p in 𝓝 (0 : ℝ) ×ˢ 𝓝[O] a, q p) → ∀ᶠ p in 𝓝 ((0 : ℝ), a), p.2 ∈ O → q p := fun {O q} h => by
      have : 𝓝 (0 : ℝ) ×ˢ 𝓝[O] a = 𝓝[univ ×ˢ O] ((0 : ℝ), a) := by rw [nhdsWithin_prod_eq, nhdsWithin_univ]
      rw [this, eventually_nhdsWithin_iff] at h
      exact h.mono fun p hp hO => hp ⟨mem_univ _, hO⟩
    filter_upwards [ev (near cx t), ev (near cy u)] with p h1 h2 pC pZ
    rcases lt_trichotomy (p.2 0) (a 0) with q | q | q
    · obtain ⟨i, j⟩ := h1 q; exact go ⟨i, j.trans (le_max_left _ _)⟩ pC pZ (at0 _ pC pZ)
    · exact absurd (by rw [q]; exact hz) pZ
    · obtain ⟨i, j⟩ := h2 q; exact go ⟨i, j.trans (le_max_right _ _)⟩ pC pZ (at0 _ pC pZ)
  · obtain ⟨x, x', cx, t⟩ := l0 a ha hz
    refine ⟨|fderiv ℝ Φ x x'| + 1, ?_⟩
    rw [nhds_prod_eq]
    filter_upwards [near cx t] with p h pC pZ using go h pC pZ (at0 _ pC pZ)

end LCC20
