import QW5B7_Lambda

/-!
# CONTROL A (must COMPILE)

The two-root statement with distinct roots — the twin A mutation undone.
-/

noncomputable section
namespace QW5B7ControlA
open QW5B7L

theorem two_positive_roots_distinct {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    ∃ rh rc, 2*M < rh ∧ rh < 3*M ∧ 3*M < rc ∧ rc < 3/Real.sqrt Lam ∧
      fL M Lam rh = 0 ∧ fL M Lam rc = 0 ∧ rh < rc := by
  obtain ⟨rh, rc, h1, h2, h3, h4, h5, h6, h7⟩ := exists_two_roots hM hL h9
  exact ⟨rh, rc, h1, h2, h3, h4, h5, h6, by linarith⟩

end QW5B7ControlA

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
