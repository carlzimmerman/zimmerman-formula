import QW4B7_NovikovKruskal

/-!
# Control B (must COMPILE)

Twin B with the mutation undone: the chart's coefficient is positive at the HORIZON `r = 2M`
(`Omega(2M) = 16 M^2/e`), which is where the extension is regular — not at `r = 0`.
-/

noncomputable section
namespace QW4B7CtrlB

theorem regular_at_horizon : 0 < QW4B7.Omega 1 2 :=
  QW4B7.Omega_pos (M := 1) (r := 2) (by norm_num) (by norm_num)

end QW4B7CtrlB

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
