import QW4W_Local

/-!
# Control for twin T3 (must COMPILE): the kink absorbed at zero by Wlaw'(0) = 0

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

The twin's mutation undone: what lane QW4W proves about the law's potential at `p = 0` is the TRUE absorption
statement — the composed corner function `eps |-> Wlaw a0 K (k |eps|)` is differentiable at `eps = 0` with
derivative `0`, because `Wlaw'(0) = 0` (lane SRA1's `lg_W0`, record mechanism `BHS1.A7.W_abs`). No claim is made at
the boundary `s = a0`, where the potential is not differentiable.
-/

noncomputable section
namespace QW4W

theorem control_T3_kink_absorbed : HasDerivAt (fun ε => SRA1.Wlaw 1 1 (1 * |ε|)) 0 0 :=
  wlaw_kink_absorbed (a0 := 1) (K := 1) (by norm_num) (by norm_num) 1

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
