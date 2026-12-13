import QW5S2B_Energy
namespace QW5.S2bBuild
/-- CONTROL T1: the frozen coercivity statement, proved. Must COMPILE. -/
theorem control_coercive (K : SOB1.Coef) (hab : a < b) (x : H a b) :
    (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 / 2 - 2 * K.c * (b - a) ≤ Qfun K x :=
  Qfun_coercive K hab x
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
