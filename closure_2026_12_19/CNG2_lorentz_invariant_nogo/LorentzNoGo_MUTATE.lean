import Mathlib

/-!
# CNG2 false twin — must FAIL to build (3 errors expected)

1. `mut_no_deep`: M3 without the deep limit. A constant f' (no deep regime) never increases,
   so "some ξ with f''(ξ) > 0" is false.
2. `mut_no_premise`: the no-go with P-AADNR removed. Superluminality alone does not give
   ¬UVAnalytic.
3. `mut_linear`: f' = kY (not k√Y) claimed to give trial speed² 2; it gives 3.
-/

namespace LorentzNoGoMutate

open Set

theorem mut_no_deep : ∃ ξ ∈ Ioo (0:ℝ) 1, 0 < deriv (fun _ : ℝ => (1:ℝ)) ξ :=
  ⟨1/2, by norm_num, by simp⟩

theorem mut_no_premise {Theory : Type} (Realises : Theory → Prop) (UVAnalytic : Theory → Prop)
    (Superluminal : Theory → Prop) (hS : ∀ T, Realises T → Superluminal T) :
    ∀ T, Realises T → ¬ UVAnalytic T := by
  intro T hT hU
  exact hS T hT

theorem mut_linear {k Y : ℝ} (hk : 0 < k) (hY : 0 < Y) :
    1 + 2 * Y * deriv (fun y => k * y) Y / (k * Y) = 2 := by
  rw [deriv_const_mul_field']
  simp
  field_simp
  ring

end LorentzNoGoMutate
