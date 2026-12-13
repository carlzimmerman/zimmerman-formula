import QW5EF_Energy

/-!
# QW5EF_TW2_control — the mutation of TW2 undone (must COMPILE)

Lane QW5_ELV1_FINISH, wave 2026-12-12. States the frozen explicit form C-a as frozen at the same
explicit point: the 0-0 entry at x = (1, 0, 0), a0 = k = R0 = 1, is +5/9. That number is computed
here by Lean, not asserted: it is the anchor the twin contradicts.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW2C

open ELV1.D3

/-- the explicit point x = (1, 0, 0) -/
noncomputable def xW : Fin 3 → ℝ := fun i => if i = (0 : Fin 3) then (1 : ℝ) else 0

theorem sq3_xW : sq3 xW = 1 := by
  simp [xW, sq3]

theorem gGal_xW : gGal 1 1 xW = 1 / 2 := by
  simp only [gGal, sq3_xW, Real.sqrt_one]
  norm_num

theorem control_galG_explicit_value : galG 1 1 1 0 0 xW = (5 / 9 : ℝ) := by
  rw [QW4EC.galG_explicit (a0 := 1) (k := 1) (R0 := 1) (by norm_num) (by norm_num) (by norm_num)
    (i := 0) (j := 0) (x := xW) (by rw [sq3_xW]; norm_num)]
  rw [gGal_xW, sq3_xW]
  norm_num [xW]

end QW5EF_TW2C
