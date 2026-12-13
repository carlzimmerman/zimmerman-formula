import QW4S14B_Foundations

/-!
# Control C1 — T1 with the mutation undone

The true C3, `Nontrivial E` restored: compiles by invoking the lane's theorem.

Lane QW4_S14B_DOMAIN, 2026-12-11.  Information only; adopts nothing; changes no gate word.
-/

noncomputable section
open MeasureTheory Set
open scoped ENNReal

namespace QW4.S14B

theorem control_defect_exclusion {W E : Type*}
    [NormedAddCommGroup W] [InnerProductSpace ℂ W] [CompleteSpace W]
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    (J : W →L[ℂ] E) (hd : DenseRange J) (hE : Nontrivial E) : Nontrivial W :=
  defect_exclusion J hd hE

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
