import QW5S2B_Energy
namespace QW5.S2bBuild
/-- TWIN T2: the graph norm drops the `L^2` component (false: the decomposition carries both
squares). Must FAIL to compile. -/
theorem twin_norm_drop (x : H a b) : ‖x‖ ^ 2 = ‖incl a b x‖ ^ 2 := by
  have h := norm_sq_decomp (a := a) (b := b) x
  linarith
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
