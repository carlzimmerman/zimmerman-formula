import QW4EC_Form

/-! Control for TW2 (must COMPILE): C-a as frozen, the anisotropic denominator (a0+g)^2. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem control_TW2_explicit (i j : Fin 3) {x : Fin 3 → ℝ} (hx : sq3 x ≠ 0) :
    galG 1 1 1 i j x =
      gGal 1 1 x / (1 + gGal 1 1 x) * (if i = j then (1 : ℝ) else 0) +
      (1 * gGal 1 1 x / (1 + gGal 1 1 x) ^ 2) * (x i * x j / sq3 x) :=
  galG_explicit one_pos (by norm_num) one_pos i j hx

end QW4EC
