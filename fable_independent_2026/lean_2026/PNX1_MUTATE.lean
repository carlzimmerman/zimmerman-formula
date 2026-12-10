import PNX1
/-! PNX1 MUTATE twin: each statement is a mutant and must FAIL (exit 1). -/
open PNX1
-- M1: T^Q with Q(Q - 1) -> Q^2 vanishes at Q = 1 (false for mu2 / K != 0)
example (mu2 K : ℝ) (h : mu2 / K ≠ 0) : (1 : ℝ) ^ 2 * (mu2 / K) = 0 := by simp
-- M2: the xx equation with trace coupling 2 holds at gamma = 1 (false for rho != 0)
example (rho Uyy Uzz : ℝ) (h : rho ≠ 0) : eqXX 2 1 rho Uyy Uzz = 0 := by unfold eqXX; ring
-- M3: a lambda = 1/3 the action has no term for leaves alpha2 at 0 when alpha_eff = 1/10
example : alpha2Derived (1 / 10) (1 / 3) = 0 := by unfold alpha2Derived; norm_num
-- M4: a wrong trace coupling changes gamma: the static system with gamma = 2 is solvable
example : eqXY 2 = 0 := by unfold eqXY; norm_num
