import Mathlib

/-! NWT9 twin: altered statements. Every one must fail to compile. -/

namespace NWT9M
open Real

/-- M1: cold put back on the baryons' metric (no cold term in eta's equation) and the law still reads baryons only. -/
theorem m1 (g rb rc lPhi lPsi lEta lphi : ℝ) (h1 : lPsi = lPhi) (h2 : lPsi - lEta = g * (rb + rc)) (h3 : lPhi - lEta - lphi = 0) :
    lphi = g * rb := by linarith

/-- M2: the wrong sign of the auxiliary still gives model A. -/
theorem m2 (A p : ℝ) : 4 * A * (A - p) - 2 * (A - p) ^ 2 + 4 * (A - p) * p = 2 * (A - p) ^ 2 := by ring

/-- M3: a universe as written, with cold in it. -/
theorem m3 : ∃ eta : ℝ, (1 : ℝ) * 1 ^ 3 * 1 * exp (-eta) = 0 := ⟨0, by norm_num⟩

/-- M4: the repaired form is positive for every positive ξ. -/
theorem m4 (l xi H O x y : ℝ) (hl : 0 < l) (hH : 0 < H) (hx : 0 < xi) (h : x ≠ 0 ∨ y ≠ 0) :
    0 < l * x ^ 2 + 4 * H * O * x * y + 9 * xi * H ^ 2 * y ^ 2 := by
  rcases h with h | h <;> positivity

/-- M5: the clock's wave is stable for negative λ. -/
theorem m5 (l w : ℝ) (hl : l < 0) (hw : 0 < w) : 0 < l / (w * (2 + 3 * l)) := by positivity

end NWT9M
