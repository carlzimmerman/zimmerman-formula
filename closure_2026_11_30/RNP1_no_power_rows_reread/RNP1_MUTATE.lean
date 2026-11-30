/-
RNP1_MUTATE: false variants of RNP1.lean; every theorem below must fail to compile (exit 1).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

namespace RNP1_MUTATE

-- row 9 read as entered (a disc beyond R_3)
theorem row9_wrong : (1 : ℝ) < 0.1649 := by norm_num

-- row 10 read as above v*
theorem row10_wrong : (1 : ℝ) < 0.7296 := by norm_num

-- row 17 read as FAILS (lo above 1)
theorem row17_wrong (lo hi : ℝ) (hlo : lo ≤ hi) (hhi : hi ≤ 0.7685) : 1 < lo := by linarith

-- TW2 read as not biting
theorem row17_twin_wrong : (0.1014 : ℝ) ≤ 0.005 := by norm_num

-- row 26 read as carried (change within RSC1's line)
theorem row26_wrong (d : ℝ) (hd : 0.1358 ≤ d) : d ≤ 0.02 := by linarith

-- row 18 read as entered
theorem row18_wrong : (1e-9 : ℝ) < 5e-16 := by norm_num

end RNP1_MUTATE
