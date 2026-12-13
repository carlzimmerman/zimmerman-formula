import QWMD_Space
-- CONTROL T2: the proved decomposition, plus signs.
namespace QW5.S2bMulti
example (Ω : Set ℝ) (x : H Ω) : ‖x‖ ^ 2 = ‖incl Ω x‖ ^ 2 + ‖grad Ω x‖ ^ 2 :=
  norm_sq_decomp x
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
