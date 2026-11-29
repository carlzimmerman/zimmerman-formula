/-
EFD1 decisive-arithmetic certificate (2026-11-23). Lane closure_2026_11_21/EFD1_earlier_dwarf_formation.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Certifies arithmetic on printed (rounded) numbers only; no word of the lane is certified.
  E1 giants at A3 (canonical, z 0, k 2): D_gen 1.163 x rho 1.3123 > 1.26 (GIANTS OVERSUPPLIED)
  E2 giants at A2 (canonical, z 0, k 2): 1.163 x 1.1733 > 1.26
  E3 dwarfs at A3, the lowest canonical cell (9.4, z 0.3, k 2): 0.601 x 1.9508 x 1.0228 >= 0.794 (DELIVERED)
  E4 forest at A2 (HB3 canonical): D - 2 SE = 26013 - 2 x 2010 > 4 (FOREST ROW FAILS)
  E5 forest-allowed amplitude: A_allow = 3.4944 sqrt(4 / 30029) < 0.0404, i.e. 0.0404^2 x 30029 > 4 x 3.4944^2
  E6 HYF1's stored A = 0 control (H3 canonical): 0.063466 + 2 x 0.0138 < 4 (MU-B twin holds)
-/
import Mathlib

namespace EFD1

theorem E1_giants_A3 : (1.163 : ℝ) * 1.3123 > 1.26 := by norm_num
theorem E2_giants_A2 : (1.163 : ℝ) * 1.1733 > 1.26 := by norm_num
theorem E3_dwarfs_A3 : (0.601 : ℝ) * 1.9508 * 1.0228 ≥ 0.794 := by norm_num
theorem E4_forest_fails : (26013 : ℝ) - 2 * 2010 > 4 := by norm_num
theorem E5_allowed : (0.0404 : ℝ) ^ 2 * 30029 > 4 * 3.4944 ^ 2 := by norm_num
theorem E6_control_holds : (0.063466 : ℝ) + 2 * 0.0138 < 4 := by norm_num

end EFD1
