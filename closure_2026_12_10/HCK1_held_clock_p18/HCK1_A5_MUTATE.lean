/-
HCK1 A5 MUTATE twin: three false claims that must FAIL to compile.
M1: the barrier with the mu_K^2 term (Helmholtz sin on [0, pi]): sin(pi/2) <= max(sin 0, sin pi).
M2: on the tilted branch Q < 1 gives Pi <= 0 (c = gamma = 1).
M3: the uncapped bound with eps = 0: k^2/(1 + 0) <= 1/0 at k = 1.
-/
import Mathlib

open Real

namespace HCK1A5M

theorem M1_barrier_helmholtz : sin (π / 2) ≤ max (sin 0) (sin π) := by
  simp

theorem M2_tilted_Pi_nonpos : 2 * (1 : ℝ) / (1 + √(1 + 4 * 1 * 1)) ≤ 0 := by
  nlinarith [Real.sqrt_nonneg (1 + 4 * 1 * 1 : ℝ)]

theorem M3_eps_zero : (1 : ℝ) * 1 ^ 2 / (1 + 0) ≤ 1 / 0 := by
  norm_num

end HCK1A5M
