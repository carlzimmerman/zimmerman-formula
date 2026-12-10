import Mathlib.Tactic
-- XKP1 false twin (MUTATE, kappa = 1/3): the tie at kappa = 1/3 is NOT 16/3 (it is 12). Must fail to build (exit 1).
theorem xkp1_false_twin : (4 / 3 : ℝ) / (1 / 3) ^ 2 = 16 / 3 := by norm_num
