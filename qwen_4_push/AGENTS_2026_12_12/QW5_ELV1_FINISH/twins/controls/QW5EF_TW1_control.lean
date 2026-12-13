import QW5EF_Energy

/-!
# QW5EF_TW1_control — the mutation of TW1 undone (must COMPILE)

Lane QW5_ELV1_FINISH, wave 2026-12-12. States the frozen O(|x|) centre bound C-c (iii) as frozen:
`|galG a0 k R0 i j x| <= 2 k sqrt (sq3 x) / (a0 R0^2)` at EVERY x, the centre included.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW5EF_TW1C

open ELV1.D3

theorem control_galG_bound {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) (x : Fin 3 → ℝ) :
    |galG a0 k R0 i j x| ≤ 2 * k * Real.sqrt (sq3 x) / (a0 * R0 ^ 2) :=
  QW4EC.galG_bound ha hk hR0 i j x

end QW5EF_TW1C
