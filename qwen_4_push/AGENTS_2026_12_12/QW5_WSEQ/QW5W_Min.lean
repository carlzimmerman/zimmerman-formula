import QW5W_Seq

/-!
# QW5_WSEQ — `ExistsUniqueMin` closed, unconditionally

With `WeakSeqCompact` proved, the imported theorem
`QW5.S2bClose.existsUniqueMin_of_weakSeqCompact` gives, for every record coefficient `K`, every
interval `(a,b)` and every `ell : H a b →L[ℝ] ℝ`, a unique minimiser of `Qfun K - ell` on `H a b`.
No residual remains: the direct method (coercivity, minimising sequence, extraction, minimality,
uniqueness) is entirely discharged.
-/

noncomputable section

open Filter Topology
open scoped Topology

namespace QW5.Wseq

open QW5.S2bBuild

/-- **`ExistsUniqueMin` CLOSED (unconditional).** -/
theorem existsUniqueMin (K : SOB1.Coef) (a b : ℝ) (ell : H a b →L[ℝ] ℝ) :
    QW5.S2bBuild.ExistsUniqueMin K a b ell :=
  QW5.S2bClose.existsUniqueMin_of_weakSeqCompact K a b ell (weakSeqCompact a b)

/-- A concrete coefficient, so the hypothesis set of `existsUniqueMin` is inhabited by an
explicitly written term (`c = 1`, `a0 = 1`). -/
def coefOne : SOB1.Coef :=
  ⟨1, 1, one_pos, one_pos⟩

/-- **Witness for the whole chain**: on `(0,1)`, with the record coefficient `c = a0 = 1` and the
zero functional, the direct-method functional `Qfun - ell` has a unique minimiser. -/
theorem existsUniqueMin_witness :
    ∃! x : H 0 1, ∀ y : H 0 1, Qfun coefOne x - 0 ≤ Qfun coefOne y - 0 :=
  existsUniqueMin coefOne 0 1 0

/-- The hypothesis set of `weakSeqCompact` at the frozen instance parameters `a = 0, b = 1` is
inhabited: the admissible space there is a separable complete inner product space. -/
theorem instances_at_witness :
    Nonempty (InnerProductSpace ℝ (H 0 1)) ∧ CompleteSpace (H 0 1) ∧
      TopologicalSpace.SeparableSpace (H 0 1) :=
  ⟨innerProductSpace_H 0 1, completeSpace_H 0 1, separableSpace_H 0 1⟩

end QW5.Wseq
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
