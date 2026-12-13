/- Twin T3: asserts c_T^2 = 1 with G_T != F_T (G4 running). FALSE; fails. -/
import Mathlib
import QW6PhantomBraid
namespace QWBT3
open QWB
theorem twin_cT2_running (G_T F_T : ℝ) (h : G_T ≠ F_T) (hF : F_T ≠ 0) :
    cT2 G_T F_T = 1 := by
  -- no proof: the module proves the opposite conditional
  exact absurd (cT2_ne_one_of_neq G_T F_T h hF) (by simp)
end QWBT3

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
