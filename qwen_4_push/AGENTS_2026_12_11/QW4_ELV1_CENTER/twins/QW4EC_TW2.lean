import QW4EC_Form

/-! TW2 (must FAIL): C-a mutated — the anisotropic denominator (a0+g)^2 replaced by (a0+g). -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem twin_TW2_wrong_power (i j : Fin 3) {x : Fin 3 → ℝ} (hx : sq3 x ≠ 0) :
    galG 1 1 1 i j x =
      gGal 1 1 x / (1 + gGal 1 1 x) * (if i = j then (1 : ℝ) else 0) +
      (1 * gGal 1 1 x / (1 + gGal 1 1 x)) * (x i * x j / sq3 x) := by
  rw [galG_explicit one_pos (by norm_num) one_pos i j hx]
  ring

end QW4EC
