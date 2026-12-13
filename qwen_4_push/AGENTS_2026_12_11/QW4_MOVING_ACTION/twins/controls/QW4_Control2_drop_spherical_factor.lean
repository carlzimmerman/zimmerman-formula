import QW4_SphAction

/-!
QW4_MOVING_ACTION control for twin T2: the SAME file with the spherical-factor mutation
undone (the total charge N = rho + (r^2 P_r)_r / r^2 kept). It MUST compile; it is
discharged by citing the certified closed form directly.
-/

namespace QW4Control2
open QW4

variable {W W1 : ℝ → ℝ}

theorem control2_spherical_factor_kept (hW : ∀ p, HasDerivAt W (W1 p) p)
    {K mu G Lam r : ℝ} (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .thr Q
      = -(r ^ 2 * Q .rho + (r ^ 2 * Q .Prr + 2 * r * Q .Pr)) * Q .thr :=
  pdS_thr hW hmu hK hG

end QW4Control2

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
