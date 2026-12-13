import QW4_SphAction

/-!
QW4_MOVING_ACTION twin T2: SPHERICAL FACTOR REMOVED (frozen criteria section 5; handoff
instruction "test ... the factor 2/r ... independently").

Mutation: the claimed thr-slot (flux) partial drops the 2 P_r / r spherical divergence
term, i.e. it claims the planar-style charge rho + P_rr instead of the total charge
N = rho + (r^2 P_r)_r / r^2. The action is unchanged; only the CLAIM is mutated. This
MUST fail to compile: after rewriting with the true closed form the remaining goal differs
by 2 r P_r theta_r, which is not identically zero, so ring cannot close it.

The companion control (twins/controls/QW4_Control2.lean) is this file with the mutation
undone and MUST compile.
-/

namespace QW4Twin2
open QW4

variable {W W1 : ℝ → ℝ}

theorem twin2_no_spherical_factor (hW : ∀ p, HasDerivAt W (W1 p) p) {K mu G Lam r : ℝ}
    (hmu : mu ≠ 0) (hK : K ≠ 0) (hG : G ≠ 0) {Q : PtS} :
    pdS (LdensS K mu G Lam W W1 r) .thr Q
      = -(r ^ 2 * Q .rho + r ^ 2 * Q .Prr) * Q .thr := by
  rw [pdS_thr hW hmu hK hG]
  ring

end QW4Twin2

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
