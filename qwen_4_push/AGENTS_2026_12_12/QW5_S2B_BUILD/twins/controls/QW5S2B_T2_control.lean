import QW5S2B_Energy
namespace QW5.S2bBuild
/-- CONTROL T2: the frozen graph-norm decomposition, proved. Must COMPILE. -/
theorem control_norm_decomp (x : H a b) :
    ‖x‖ ^ 2 = ‖incl a b x‖ ^ 2 + ‖grad a b x‖ ^ 2 :=
  norm_sq_decomp x
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
