import QW5S2B_Space
import Mathlib.Analysis.InnerProductSpace.ProdL2
import Mathlib.Analysis.InnerProductSpace.Completion
import Mathlib.Analysis.InnerProductSpace.Subspace
import Mathlib.MeasureTheory.Measure.SeparableMeasure
import Mathlib.Topology.Bases

/-!
# QW5_WSEQ — the admissible space is a separable Hilbert space

`H a b = UniformSpace.Completion (GraphSpace a b)` is the completion of a submodule of
`Ambient a b = WithLp 2 (L²(Ω) × L²(Ω))`, `Ω = Ioo a b`, `μΩ = volume.restrict (Ioo a b)`.

Everything this module certifies is *pinned Mathlib*, not a construction of this lane:

* `InnerProductSpace ℝ (Ambient a b)` — `WithLp.instProdInnerProductSpace`
  (`Mathlib/Analysis/InnerProductSpace/ProdL2.lean`, `inner x y = ⟪fst,fst⟫ + ⟪snd,snd⟫`), so the
  graph norm `sqrt(‖incl‖² + ‖grad‖²)` is the norm of a genuine inner product;
* `InnerProductSpace ℝ (GraphSpace a b)` — `Submodule.innerProductSpace`;
* `InnerProductSpace ℝ (H a b)` — `UniformSpace.Completion.innerProductSpace`
  (`Mathlib/Analysis/InnerProductSpace/Completion.lean`), compatible with the completion norm;
* `CompleteSpace (H a b)` — `UniformSpace.Completion.completeSpace`;
* `TopologicalSpace.SeparableSpace (H a b)` — `volume.restrict (Ioo a b)` is a separable measure
  (`IsSeparable`, from `CountablyGenerated ℝ` + `SFinite`), so `L²(Ω)` is second countable
  (`Lp.SecondCountableTopology`), so the product and `WithLp 2` are separable, so every subspace
  and the completion of one are separable.

The only declarations *added* to the environment are the two `Fact` instances that make `2` an
admissible `Lp` exponent for the pinned `Lp.SecondCountableTopology`, and the separability
instance on `H a b` (a completion has no separability instance in the pinned Mathlib).
-/

noncomputable section

open MeasureTheory Topology
open scoped Topology ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.Wseq

open QW5.S2bBuild

/-! ## 1. `2` is an admissible `Lp` exponent -/

instance fact_one_le_two : Fact (1 ≤ (2 : ENNReal)) := ⟨by norm_num⟩

instance fact_two_ne_top : Fact ((2 : ENNReal) ≠ ∞) := ⟨by norm_num⟩

/-! ## 2. The pieces are pinned-Mathlib instances -/

/-- `L²(Ω)` is second countable: `volume.restrict (Ioo a b)` is a separable measure. -/
theorem secondCountableTopology_lp (a b : ℝ) : SecondCountableTopology (Lp ℝ 2 (μΩ a b)) :=
  inferInstance

/-- `L²(Ω)` is separable. -/
theorem separableSpace_lp (a b : ℝ) : TopologicalSpace.SeparableSpace (Lp ℝ 2 (μΩ a b)) :=
  inferInstance

/-- `Ambient a b = WithLp 2 (L²(Ω) × L²(Ω))` carries its pinned inner product. -/
theorem innerProductSpace_ambient (a b : ℝ) : Nonempty (InnerProductSpace ℝ (Ambient a b)) :=
  ⟨inferInstance⟩

/-- The graph space carries the restricted inner product. -/
theorem innerProductSpace_graphSpace (a b : ℝ) :
    Nonempty (InnerProductSpace ℝ (GraphSpace a b)) :=
  ⟨inferInstance⟩

/-- The completion `H a b` is an inner product space. -/
theorem innerProductSpace_H (a b : ℝ) : Nonempty (InnerProductSpace ℝ (H a b)) :=
  ⟨inferInstance⟩

/-- The completion `H a b` is complete. -/
theorem completeSpace_H (a b : ℝ) : CompleteSpace (H a b) :=
  inferInstance

/-- The inner product of `Ambient` is the sum of the inner products of the two `L²` slots. -/
theorem inner_ambient_eq (a b : ℝ) (x y : Ambient a b) :
    ⟪x, y⟫_ℝ = ⟪WithLp.fst x, WithLp.fst y⟫_ℝ + ⟪WithLp.snd x, WithLp.snd y⟫_ℝ :=
  WithLp.prod_inner_apply x y

/-! ## 3. Separability of `Ambient a b` and of `H a b` -/

/-- `Ambient a b` is separable: a countable dense set of pairs of `L²` approximations, read through
the continuous linear equivalence `WithLp.prodContinuousLinearEquiv 2 ℝ`. -/
theorem separableSpace_ambient (a b : ℝ) : TopologicalSpace.SeparableSpace (Ambient a b) :=
  (WithLp.prodContinuousLinearEquiv 2 ℝ (Lp ℝ 2 (μΩ a b)) (Lp ℝ 2 (μΩ a b))).symm.surjective
    |>.denseRange.separableSpace
      (WithLp.prodContinuousLinearEquiv 2 ℝ (Lp ℝ 2 (μΩ a b)) (Lp ℝ 2 (μΩ a b))).symm.continuous

/-- Every subspace of a separable space is separable (pinned instance). -/
theorem separableSpace_graphSpace (a b : ℝ) : TopologicalSpace.SeparableSpace (GraphSpace a b) :=
  TopologicalSpace.IsSeparable.separableSpace <|
    (TopologicalSpace.isSeparable_univ_iff.mpr (separableSpace_ambient a b)).mono
      (Set.subset_univ _)

/-- The completion of a separable uniform space is separable (`DenseRange.separableSpace`),
applied to the dense embedding `toH : GraphSpace a b → H a b`. -/
instance separableSpace_H (a b : ℝ) : TopologicalSpace.SeparableSpace (H a b) :=
  (denseRange_toH a b).separableSpace (toH a b).continuous

end QW5.Wseq
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
