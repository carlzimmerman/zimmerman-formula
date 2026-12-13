import QWMD_Space
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.Analysis.InnerProductSpace.Completion
import Mathlib.Analysis.InnerProductSpace.Subspace
import Mathlib.MeasureTheory.Measure.SeparableMeasure
import Mathlib.Topology.Bases

/-!
# QW5_S2B_MULTID — the admissible space is a separable Hilbert space, for every `Omega`

`H Omega = UniformSpace.Completion (GraphSpace Omega)` is the completion of a submodule of
`Ambient Omega = WithLp 2 (L^2(Omega;R) x L^2(Omega;E))`, and every piece below is *pinned
Mathlib*, not a construction of this lane:

* `InnerProductSpace R (Ambient Omega)` — `WithLp.instProdInnerProductSpace` (`ProdL2.lean`);
* `InnerProductSpace R (GraphSpace Omega)` — `Submodule.innerProductSpace`;
* `InnerProductSpace R (H Omega)` — `UniformSpace.Completion.innerProductSpace`;
* `CompleteSpace (H Omega)` — `UniformSpace.Completion.completeSpace`;
* `SeparableSpace (H Omega)` — `volume.restrict Omega` is a separable measure (`IsSeparable`, from
  `CountablyGenerated E` + `SFinite`, both unconditional in the pinned Mathlib: no hypothesis on
  `Omega`), so `L^2(Omega;R)` and `L^2(Omega;E)` are second countable (`Lp.SecondCountableTopology`),
  so the product and `WithLp 2` are separable, so every subspace and the completion of one are.

This answers Q3 of FROZEN_CRITERIA: separability of `L^2(volume.restrict Omega)` needed **no** new
instance, for an arbitrary `Omega`. The only declarations *added* to the environment are the two
`Fact` instances that make `2` an admissible `Lp` exponent for the pinned
`Lp.SecondCountableTopology`, and the separability instance on `H Omega` itself (a completion has
no separability instance in the pinned Mathlib).
-/

noncomputable section

open MeasureTheory Topology
open scoped Topology ENNReal InnerProductSpace RealInnerProductSpace

/-- `2` is an admissible `Lp` exponent: `1 <= 2`. -/
instance qwmd_fact_one_le_two : Fact (1 ≤ (2 : ℝ≥0∞)) := ⟨by norm_num⟩

/-- `2` is an admissible `Lp` exponent: `2 != infinity`. -/
instance qwmd_fact_two_ne_top : Fact ((2 : ℝ≥0∞) ≠ ⊤) := ⟨by norm_num⟩

namespace QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- `volume.restrict Omega` is a separable measure, for every `Omega`. -/
theorem isSeparable_μΩ (Ω : Set E) : IsSeparable (μΩ Ω) := inferInstance

/-- `L^2(Omega;R)` is second countable. -/
theorem secondCountableTopology_lp (Ω : Set E) : SecondCountableTopology (Lp ℝ 2 (μΩ Ω)) :=
  inferInstance

/-- `L^2(Omega;R)` is separable. -/
theorem separableSpace_lp (Ω : Set E) : TopologicalSpace.SeparableSpace (Lp ℝ 2 (μΩ Ω)) :=
  inferInstance

/-- `L^2(Omega;E)` is second countable. -/
theorem secondCountableTopology_lp_vec (Ω : Set E) :
    SecondCountableTopology (Lp E 2 (μΩ Ω)) := inferInstance

/-- `L^2(Omega;E)` is separable. -/
theorem separableSpace_lp_vec (Ω : Set E) : TopologicalSpace.SeparableSpace (Lp E 2 (μΩ Ω)) :=
  inferInstance

/-- `Ambient Omega` carries its pinned inner product. -/
theorem innerProductSpace_ambient (Ω : Set E) : Nonempty (InnerProductSpace ℝ (Ambient Ω)) :=
  ⟨inferInstance⟩

/-- The graph space carries the restricted inner product. -/
theorem innerProductSpace_graphSpace (Ω : Set E) :
    Nonempty (InnerProductSpace ℝ (GraphSpace Ω)) := ⟨inferInstance⟩

/-- The completion `H Omega` is an inner product space. -/
theorem innerProductSpace_H (Ω : Set E) : Nonempty (InnerProductSpace ℝ (H Ω)) :=
  ⟨inferInstance⟩

/-- The completion `H Omega` is complete. -/
theorem completeSpace_H (Ω : Set E) : CompleteSpace (H Ω) := inferInstance

/-- The inner product of `Ambient` is the sum of the inner products of the two slots. -/
theorem inner_ambient_eq (Ω : Set E) (x y : Ambient Ω) :
    ⟪x, y⟫_ℝ = ⟪WithLp.fst x, WithLp.fst y⟫_ℝ + ⟪WithLp.snd x, WithLp.snd y⟫_ℝ :=
  WithLp.prod_inner_apply x y

/-- `Ambient Omega` is separable. -/
theorem separableSpace_ambient (Ω : Set E) : TopologicalSpace.SeparableSpace (Ambient Ω) :=
  (WithLp.prodContinuousLinearEquiv 2 ℝ (Lp ℝ 2 (μΩ Ω)) (Lp E 2 (μΩ Ω))).symm.surjective
    |>.denseRange.separableSpace
      (WithLp.prodContinuousLinearEquiv 2 ℝ (Lp ℝ 2 (μΩ Ω)) (Lp E 2 (μΩ Ω))).symm.continuous

/-- Every subspace of a separable space is separable (pinned instance). -/
theorem separableSpace_graphSpace (Ω : Set E) :
    TopologicalSpace.SeparableSpace (GraphSpace Ω) :=
  TopologicalSpace.IsSeparable.separableSpace <|
    (TopologicalSpace.isSeparable_univ_iff.mpr (separableSpace_ambient Ω)).mono
      (Set.subset_univ _)

/-- The completion of a separable uniform space is separable. -/
instance separableSpace_H (Ω : Set E) : TopologicalSpace.SeparableSpace (H Ω) :=
  (denseRange_toH Ω).separableSpace (toH Ω).continuous

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
