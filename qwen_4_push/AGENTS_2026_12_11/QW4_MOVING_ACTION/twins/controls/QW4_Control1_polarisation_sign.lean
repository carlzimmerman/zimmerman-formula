import QW4_SphAction

/-!
QW4_MOVING_ACTION control for twin T1: the SAME file with the polarisation-sign mutation
undone. It MUST compile; it is discharged by citing the certified closed form directly, so
its compilation ties the twin's failure to the mutation alone.
-/

namespace QW4Control1
open QW4

variable {W W1 : ℝ → ℝ}

theorem control1_P_sign_correct (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .P Q = -r ^ 2 * W1 (Q .P) :=
  pdS_P hW hmu hK hG

end QW4Control1

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
