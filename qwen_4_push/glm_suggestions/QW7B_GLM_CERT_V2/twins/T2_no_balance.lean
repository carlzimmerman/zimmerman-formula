import MasterGravityCertV2

/-!
QW7B_GLM_CERT_V2 twin T2. MUTATE: the stationary member WITHOUT the balance equation.
Identity 3 of `StationaryMember` is exactly `MemberBalance`; dropping it must break the
reduction. This file MUST FAIL to compile.
-/

namespace TheoryOfGravityTwinV2B

open TheoryOfGravity

theorem stationary_no_balance {Cm : ℝ → ℝ} {eta u1 u2 : ℝ}
    (he : eta ≠ 0) (hu1 : 0 < u1)
    (hC1 : Differentiable ℝ Cm) (hC2 : Differentiable ℝ (deriv Cm)) :
    StationaryMember (MemberCharge Cm eta) Cm eta u1 u2 :=
  stationaryMember_of_balance he hu1 hC1 hC2 (fun u _ => by trivial)

end TheoryOfGravityTwinV2B

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
