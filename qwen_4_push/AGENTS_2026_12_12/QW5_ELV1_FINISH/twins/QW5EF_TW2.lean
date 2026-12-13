import QW5EF_Energy

/-!
# QW5EF_TW2 — TWIN 2: the galG SIGN FLIPPED (must FAIL on content)

Lane QW5_ELV1_FINISH, wave 2026-12-12. Mutation: the frozen explicit form C-a is asserted with its
right-hand side negated, at the explicit off-centre point x = (1, 0, 0) with a0 = k = R0 = i = j = 1
and the 0-0 entry. On content the entry is +5/9 (see the control), so the flipped value -5/9 is
false; `norm_num` cannot close it.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW2

open ELV1.D3

/-- the explicit point x = (1, 0, 0) -/
noncomputable def xW : Fin 3 → ℝ := fun i => if i = (0 : Fin 3) then (1 : ℝ) else 0

theorem sq3_xW : sq3 xW = 1 := by
  simp [xW, sq3]

theorem gGal_xW : gGal 1 1 xW = 1 / 2 := by
  simp only [gGal, sq3_xW, Real.sqrt_one]
  norm_num

theorem twin_galG_sign_flip : galG 1 1 1 0 0 xW = -(5 / 9 : ℝ) := by
  rw [QW4EC.galG_explicit (a0 := 1) (k := 1) (R0 := 1) (by norm_num) (by norm_num) (by norm_num)
    (i := 0) (j := 0) (x := xW) (by rw [sq3_xW]; norm_num)]
  rw [gGal_xW, sq3_xW]
  norm_num [xW]

end QW5EF_TW2
