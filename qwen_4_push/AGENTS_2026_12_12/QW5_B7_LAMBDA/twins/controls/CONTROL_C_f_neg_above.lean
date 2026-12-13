import QW5B7_Lambda

/-!
# CONTROL C (must COMPILE)

`f < 0` beyond `r_c` — the twin C mutation undone.
-/

noncomputable section
namespace QW5B7ControlC
open QW5B7L

theorem f_neg_above_rc {M Lam rc r : ℝ} (hL : 0 < Lam)
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc) (h : rc < r) :
    fL M Lam r < 0 :=
  fL_neg_above hL fc fci h

end QW5B7ControlC

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
