import MasterGravityCertV2

/-!
QW7B_GLM_CERT_V2 twin T1. MUTATE: the symmetriser discharge at `k1 = 0`.
The discharge must NOT go through without the positivity of the magnitudes
(`QW5JF.Hred_posDef` needs `0 < k1`, `0 < k2`): at `k1 = 0` the reduced symbol
`diagonal ![1/0, 1/1]` is degenerate, not definite. This file MUST FAIL to compile.
-/

namespace TheoryOfGravityTwinV2A

open TheoryOfGravity

theorem symmetriser_zero : SymmetriserExists :=
  symmetriser_exists_of_pos 0 1 (by norm_num : (0:ℚ) < 0) one_pos

end TheoryOfGravityTwinV2A

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
