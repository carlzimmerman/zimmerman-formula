import QW4_SphAction

/-!
QW4_MOVING_ACTION twin T3: NONZERO INNER FLUX (handoff instruction "test ... a nonzero
inner flux independently"; frozen criteria section 5, script twin mode --mutate-flux).

Mutation: the moving-surface law is claimed unconditionally, with the centre term
J0 = 4 pi eps^2 (N v)(eps)/M silently dropped. The true boundary algebra leaves exactly
that term (surface_law_boundary_algebra), so the mutated claim is false whenever the inner
boundary data are nonzero and MUST fail to compile: after field_simp clears denominators
the remaining polynomial identity 4 pi eps^2 nE vE = 0 is not a ring identity.

The companion control (twins/controls/QW4_Control3.lean) cites the true theorem unchanged
and MUST compile.
-/

namespace QW4Twin3
open QW4

theorem twin3_inner_flux_dropped (M R Rdot nR vR nE vE eps : ℝ) (hM : M ≠ 0) :
    (4 * Real.pi * R ^ 2 * nR / M * Rdot - 4 * Real.pi * R ^ 2 * nR * vR / M
        + 4 * Real.pi * eps ^ 2 * nE * vE / M)
      - 4 * Real.pi * R ^ 2 * nR * (Rdot - vR) / M = 0 := by
  field_simp [hM]
  ring

end QW4Twin3

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
