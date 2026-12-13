import QW5B7_Lambda

/-!
# TWIN A (must FAIL to compile)

`Lam > 0` has at most one positive root — the claim is FALSE (there are two), and the proof below is
`exists_two_roots` handed to the opposite goal, so the failure is on content.
-/

noncomputable section
namespace QW5B7TwinA
open QW5B7L

theorem at_most_one_positive_root {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    ¬ ∃ rh rc, 2*M < rh ∧ rh < 3*M ∧ 3*M < rc ∧ rc < 3/Real.sqrt Lam ∧
      fL M Lam rh = 0 ∧ fL M Lam rc = 0 := by
  exact exists_two_roots hM hL h9

end QW5B7TwinA

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
