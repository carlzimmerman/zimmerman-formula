import QW5S2B_Energy
namespace QW5.S2bBuild
/-- CONTROL T3: the frozen quadratic upper bound, proved. Must COMPILE. -/
theorem control_ub (K : SOB1.Coef) (x : H a b) :
    Qfun K x ≤ (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 :=
  Qfun_le K x
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
