import QW5B7_Lambda

/-!
# TWIN C (must FAIL to compile)

The cosmological region beyond `r_c` claimed static (`f > 0`, so `xi` timelike there) — FALSE
(`f < 0` beyond `r_c`), and the proof below is `fL_neg_above` handed to the opposite goal.
-/

noncomputable section
namespace QW5B7TwinC
open QW5B7L

theorem f_pos_above_rc {M Lam rc r : ℝ} (hL : 0 < Lam)
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc) (h : rc < r) :
    0 < fL M Lam r := by
  exact fL_neg_above hL fc fci h

end QW5B7TwinC

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
