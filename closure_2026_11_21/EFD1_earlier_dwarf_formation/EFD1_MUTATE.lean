/-
EFD1 MUTATE twin (must FAIL to compile): claims the A3 giants stay in band (1.163 x 1.3123 <= 1.26).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace EFD1_MUTATE

theorem E1_giants_in_band : (1.163 : ℝ) * 1.3123 ≤ 1.26 := by norm_num

end EFD1_MUTATE
