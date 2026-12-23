import Gap
import Mathlib

/-! The admissible generating submodule for the three-dimensional static problem. -/
noncomputable section
open InnerProductSpace
open scoped ContDiff
namespace Astra63.Gap

abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- Gradients of smooth real potentials supported in compact subsets of ℝ³. -/
def gradients : Submodule ℝ (Space → Space) where
  carrier := {z | ∃ φ : Space → ℝ, ContDiff ℝ ∞ φ ∧ HasCompactSupport φ ∧ z = gradient φ}
  zero_mem' := by
    refine ⟨fun _ => 0, contDiff_const, HasCompactSupport.zero, ?_⟩
    funext x
    exact (gradient_fun_const x (0 : ℝ)).symm
  add_mem' := by
    rintro _ _ ⟨φ,hφ,cφ,rfl⟩ ⟨ψ,hψ,cψ,rfl⟩
    refine ⟨φ + ψ, hφ.add hψ, cφ.add cψ, ?_⟩
    funext x
    rw [Pi.add_apply,gradient,gradient,gradient,
      fderiv_add (hφ.differentiable (by simp) x) (hψ.differentiable (by simp) x),map_add]
  smul_mem' := by
    rintro c _ ⟨φ,hφ,cφ,rfl⟩
    have hs : HasCompactSupport (c • φ) :=
      cφ.comp_left (show (fun r : ℝ => c • r) 0 = 0 from smul_zero c)
    refine ⟨c • φ, contDiff_const.smul hφ, hs, ?_⟩
    funext x
    rw [Pi.smul_apply,gradient,gradient,fderiv_const_smul (hφ.differentiable (by simp) x)]
    simp

theorem of_test {φ : Space → ℝ} (hφ : ContDiff ℝ ∞ φ) (hc : HasCompactSupport φ) :
    (fun x => gradient φ x) ∈ gradients := ⟨φ,hφ,hc,rfl⟩

theorem grad_reg (z : Space → Space) (hz : z ∈ gradients) :
    Continuous z ∧ HasCompactSupport z := by
  obtain ⟨φ,hφ,hc,rfl⟩ := hz
  have hd : HasCompactSupport (fderiv ℝ φ) := hc.fderiv ℝ
  exact ⟨(toDual ℝ Space).symm.continuous.comp (hφ.continuous_fderiv (by simp)),
    hd.comp_left (map_zero (toDual ℝ Space).symm)⟩

#print axioms of_test
#print axioms grad_reg
end Astra63.Gap
