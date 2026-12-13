import QW4W_Trunc

/-!
# Control for twin T1 (must COMPILE): the true localized fact

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

The twin's mutation undone: what lane QW4W actually proves about the law's potential is continuity on the interval
`Set.Icc (-(1/2)) (1/2)` (witness radius `a0/2`), not on the whole line.
-/

noncomputable section
namespace QW4W

theorem control_T1_local_continuousOn :
    ContinuousOn (SRA1.Wlaw 1 1) (Set.Icc (-(1 / 2)) (1 / 2)) :=
  wlaw_continuousOn (a0 := 1) (K := 1) (r := 1 / 2) (by norm_num) (by norm_num) (by norm_num)

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
