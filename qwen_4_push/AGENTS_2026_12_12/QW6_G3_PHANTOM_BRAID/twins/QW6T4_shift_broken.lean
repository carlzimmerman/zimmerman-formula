/- Twin T4: asserts the braid current is nonzero on a static configuration (u = 0). FALSE. -/
import Mathlib
namespace QWBT4
def J (beta rho dTheta w u : ℝ) : ℝ := beta * rho * dTheta * w * u
theorem twin_static_nonzero : J 1 1 1 1 0 ≠ 0 := by
  unfold J
  norm_num
end QWBT4

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
