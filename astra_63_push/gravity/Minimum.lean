import Trial
import Modular

/-! Direct attainment for the actual shifted Form B density. -/
noncomputable section
open MeasureTheory Filter Topology
namespace Astra63.Gap
variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {μ : Measure X} {K : SOB1.Coef} {T : Submodule ℝ (X → E)} {p q H : X → E}

theorem lower_limit {u : ℕ → X → E} {b : ℝ} (hp : AEStronglyMeasurable p μ)
    (hh : Source μ H) (hu : ∀ i, Trial K μ T p (u i))
    (ht : Tendsto (fun i => obj K μ p H (u i)) atTop (𝓝 b))
    (hq : AEStronglyMeasurable q μ)
    (hae : ∀ᵐ x ∂μ, Tendsto (fun i => u i x) atTop (𝓝 (q x))) :
    Integrable (energy K p q) μ ∧ obj K μ p H q ≤ b := by
  let C := ∫ x, guardCost K H x ∂μ
  have hl : Tendsto (fun i => ∫ x, shifted K p H (u i) x ∂μ) atTop (𝓝 (b+C)) :=
    (ht.add_const C).congr fun i => (shifted_int K hh (hu i).meas (hu i).finite).2.symm
  have hn (r : X → E) (x : X) : 0 ≤ shifted K p H r x :=
    (div_nonneg (energy_nn K p r x) (by norm_num : (0:ℝ) ≤ 2)).trans (shifted_bound K p r H x)
  have hbc : 0 ≤ b+C := ge_of_tendsto hl (Eventually.of_forall fun i => integral_nonneg (hn _))
  have hf (ε : ℝ) (he : 0 < ε) : Integrable (shifted K p H q) μ ∧
      (∫ x, shifted K p H q x ∂μ) ≤ b + C + ε := by
    refine fatou_bound (add_nonneg hbc he.le)
      (fun i => (shifted_int K hh (hu i).meas (hu i).finite).1)
      (fun i => Eventually.of_forall (hn _)) (Eventually.of_forall (hn _))
      ((hl.eventually (gt_mem_nhds (lt_add_of_pos_right _ he))).mono fun _ h => h.le) ?_
    filter_upwards [hae] with x hx
    have hcont : Continuous (fun v : E => K.Pf (p x + v) - K.Pf (p x) -
        inner ℝ (K.Df (p x)) v - inner ℝ (H x) v + guardCost K H x) := by
      have hc := K.Pf_continuous (E := E)
      fun_prop
    exact (hcont.tendsto _).comp hx
  have hfi := (hf 1 one_pos).1
  have hE : Integrable (energy K p q) μ := by
    apply (hfi.const_mul 2).mono' (energy_meas K hp hq)
    refine Eventually.of_forall fun x => ?_
    rw [Real.norm_of_nonneg (energy_nn K p q x)]
    linarith only [shifted_bound K p q H x]
  have hbound : (∫ x, shifted K p H q x ∂μ) ≤ b + C := by
    apply le_of_forall_pos_le_add
    exact fun ε he => (hf ε he).2
  rw [(shifted_int K hh hq hE).2] at hbound
  exact ⟨hE,le_of_add_le_add_right hbound⟩

/-- Every minimizing sequence converges in the mixed integral to a
minimizer. No shifted operator is assumed to act on a Banach space. -/
theorem attain [CompleteSpace E] {u : ℕ → X → E} {b : ℝ}
    (hp : AEStronglyMeasurable p μ) (hh : Source μ H)
    (hT : ∀ z ∈ T, AEStronglyMeasurable z μ)
    (hb : ∀ r, Trial K μ T p r → b ≤ obj K μ p H r)
    (hu : ∀ i, Trial K μ T p (u i))
    (ht : Tendsto (fun i => obj K μ p H (u i)) atTop (𝓝 b)) :
    ∃ q, Minimizer K μ T p H q ∧ obj K μ p H q = b ∧
      (∀ i, Integrable (distanceCost K (u i) q) μ) ∧
      Tendsto (fun i => ∫ x, distanceCost K (u i) q x ∂μ) atTop (𝓝 0) := by
  have hi (i j : ℕ) := (integrated K hp (hu i).meas (hu j).meas (hu i).finite (hu j).finite).2.1
  have hmid (i j : ℕ) := hb _ ((hu i).midpoint (hu j) hp hT)
  have hm (i j : ℕ) := (hmid i j).trans_eq (mid_obj (hu i) (hu j) hh)
  have hc := minimizing K (L := fun i => ∫ x, inner ℝ (H x) (u i x) ∂μ)
    hp (fun i => (hu i).meas) (fun i => (hu i).finite) hm ht
  obtain ⟨q,φ,hφ,hq,hae,hf,hd⟩ := modular_limit K (fun i => (hu i).meas) hi hc
  obtain ⟨ie,hb'⟩ := lower_limit (u := u ∘ φ) hp hh (fun i => hu (φ i))
    (ht.comp hφ.tendsto_atTop) hq hae
  have htrial : Trial K μ T p q :=
    ⟨hq,Adherent.limit (fun i => (hu i).approx) hT hq hf hd,ie⟩
  exact ⟨q,⟨htrial,fun r hr => hb'.trans (hb r hr)⟩,le_antisymm hb' (hb _ htrial),hf,hd⟩

theorem exists_minimizer [CompleteSpace E] (K : SOB1.Coef) (hp : AEStronglyMeasurable p μ)
    (hh : Source μ H) (hT : ∀ z ∈ T, AEStronglyMeasurable z μ) :
    ∃ q, Minimizer K μ T p H q := by
  obtain ⟨_,_,hb,hu,ht⟩ := minimizing_seq K T p hh
  obtain ⟨q,hq,_⟩ := attain hp hh hT hb hu ht
  exact ⟨q,hq⟩

#print axioms attain
#print axioms exists_minimizer
end Astra63.Gap
