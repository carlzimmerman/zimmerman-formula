import QW4_SphAction

/-!
QW4_MOVING_ACTION twin T1: POLARISATION SIGN REVERSED (frozen criteria section 5;
handoff instruction "test the polarization sign ... independently").

Mutation: the claimed P-slot balance carries +r^2 W'(P) where the action's own slot
partial is -r^2 W'(P) (the p -> -p effect on the W sector). The action is unchanged; only
the CLAIM is mutated. This MUST fail to compile: after rewriting with the true closed form
the remaining goal -r^2 W'(P) = +r^2 W'(P) is not a ring identity (it holds only where
W'(P) = 0), so the proof is left unfinished and the file does not compile.

The companion control (twins/controls/QW4_Control1.lean) is this file with the mutation
undone and MUST compile.
-/

namespace QW4Twin1
open QW4

variable {W W1 : ℝ → ℝ}

theorem twin1_P_sign_flipped (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .P Q = r ^ 2 * W1 (Q .P) := by
  rw [pdS_P hW hmu hK hG]
  ring

end QW4Twin1

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
