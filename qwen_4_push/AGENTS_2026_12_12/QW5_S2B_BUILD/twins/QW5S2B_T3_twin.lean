import QW5S2B_Energy
namespace QW5.S2bBuild
/-- TWIN T3: the quadratic upper bound with the acceleration scale dropped from the constant
(false for `K.a0 < 1`). Must FAIL to compile. -/
theorem twin_ub_no_scale (K : SOB1.Coef) (x : H a b) :
    Qfun K x ≤ K.c * ‖grad a b x‖ ^ 2 := by
  have h := Qfun_le K x
  nlinarith [h, K.a0_pos, K.c_pos, sq_nonneg (‖grad a b x‖)]
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
