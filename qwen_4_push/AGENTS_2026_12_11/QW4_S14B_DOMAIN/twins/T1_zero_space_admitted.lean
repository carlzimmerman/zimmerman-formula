import QW4S14B_Foundations

/-!
# Twin T1 — the zero-space defect admitted

C3 with the `Nontrivial E` hypothesis DROPPED.  This twin must fail to compile: the
zero-space supply satisfies every remaining hypothesis, so `Nontrivial W` cannot follow.
The failure is the missing hypothesis, exactly the defect SPINE3's `FormDomain` admitted.

Lane QW4_S14B_DOMAIN, 2026-12-11.  Information only; adopts nothing; changes no gate word.
-/

noncomputable section
open MeasureTheory Set
open scoped ENNReal

namespace QW4.S14B

theorem twin_zero_space_admitted {W E : Type*}
    [NormedAddCommGroup W] [InnerProductSpace ℂ W] [CompleteSpace W]
    [NormedAddCommGroup E] [InnerProductSpace ℂ E] [CompleteSpace E]
    (J : W →L[ℂ] E) (hd : DenseRange J) : Nontrivial W := by
  by_contra hW
  rw [not_nontrivial_iff_subsingleton] at hW
  have hJ : J = 0 := by
    ext w
    have hw : w = 0 := Subsingleton.elim w 0
    rw [hw]
    simp
  have hrange : Set.range J = {0} := by
    rw [hJ]
    simp
  have hzero : ∀ y : E, y = 0 := by
    intro y
    have hy : y ∈ closure (Set.range J) := hd y
    rw [hrange, closure_singleton] at hy
    simpa using hy
  have hsub : Subsingleton E := ⟨fun x y => by rw [hzero x, hzero y]⟩
  exact (not_subsingleton_iff_nontrivial.mpr (inferInstance : Nontrivial E)) hsub

end QW4.S14B

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
