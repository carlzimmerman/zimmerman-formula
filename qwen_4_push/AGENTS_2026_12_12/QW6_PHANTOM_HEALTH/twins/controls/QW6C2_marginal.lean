import QW6PhantomHealth

/-!
Control for TWIN T2 (must COMPILE): the `w = -1` marginal control — ZERO GROWTH.

With the gradient term removed (`c_s^2 = 0`) the symbol is zero for every `k`: no growth.  This is
the pivot of the rule (`w = -1` is marginal, not a cut-off), and the record's own `p = -rho` case
(`ELV1.FRW.lambda_rho_const`) is the constant-density statement behind it.
-/

namespace QW6

theorem control_marginal_zero_growth (k : ℝ) : omega2 0 k = 0 := marginal_zero_growth k

theorem control_cs2_at_record_point : cs2 1 1 = 1 / 5 := by
  norm_num [cs2]

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
