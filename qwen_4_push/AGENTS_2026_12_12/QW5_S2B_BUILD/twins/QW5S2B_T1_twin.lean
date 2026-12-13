import QW5S2B_Energy
namespace QW5.S2bBuild
/-- TWIN T1: coercivity with the offset deleted (false: the pointwise bound `Pf_ge` carries
`- 2 K.c`). Must FAIL to compile. -/
theorem twin_no_offset (K : SOB1.Coef) (hab : a < b) (x : H a b) :
    (K.c / K.a0 ^ 2) * ‖grad a b x‖ ^ 2 / 2 ≤ Qfun K x := by
  have h := Qfun_coercive K hab x
  linarith
end QW5.S2bBuild
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
