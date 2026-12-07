/- FN3c Arm O (oracle gas, the gate; fn3c_k2_O.out). Units 1e-4 dex (per unit z for slopes). decide only. Adopts nothing.
(a) |median bias| <= 0.07: third 0 -0.1424 FAILS; thirds 1, 2 (+0.0214, -0.0298) pass.
(b) flat slope -0.0000 within 0 +- 0.10: passes. (c) rise +0.5477 within 0.60 +- 0.10: passes (|diff| 0.0523).
(d') MUTATE shift vs L_band x log10 2: |-0.5065 + 0.302| = 0.2045, |-0.4874 + 0.359| = 0.1284, |-0.3526 + 0.429| = 0.0764,
all > 0.07: FAIL (it bites: all <= -0.10). So Arm O FAILS: no gas ingredient can make the cubes decide. -/
namespace FN3c
theorem a_third0_fails : 1424 > 700 := by decide
theorem a_thirds12_pass : 214 ≤ 700 ∧ 298 ≤ 700 := by decide
theorem b_passes : 0 ≤ 1000 := by decide
theorem c_passes : 6000 - 5477 ≤ 1000 := by decide
theorem d_fails : 5065 - 3020 > 700 ∧ 4874 - 3590 > 700 ∧ 4290 - 3526 > 700 := by decide
theorem d_bites : 5065 ≥ 1000 ∧ 4874 ≥ 1000 ∧ 3526 ≥ 1000 := by decide
end FN3c
