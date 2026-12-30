import W2B_Statement
/-! W2-B deliberately false twins. This file is expected NOT to compile.
Each block is marked `-- TWIN: name`; `build.py` requires every block to produce
at least one error inside its own line range and no error outside the blocks. -/
open Real Set Filter Topology

namespace W2B

-- TWIN: twin_cone_not_superluminal
theorem twin_cone_not_superluminal :
    Qlaw 1 1 / (1 * ((1 : ℝ) ^ 2 / (1 + 1) ^ 2)) = 1 := by
  norm_num [Qlaw]

-- TWIN: twin_equal_not_superluminal
theorem twin_equal_not_superluminal :
    ∀ a0 s : ℝ, 0 < a0 → 0 < s → 1 + s / a0 ≤ 1 := by
  intro a0 s ha hs
  linarith

-- TWIN: twin_energy_law_minimum
theorem twin_energy_law_minimum (a0 D : ℝ) (ha : 0 < a0) (hD : 0 < D) (hDa : D < a0) :
    0 ≤ d2enh a0 D (Real.log (a0 / (a0 - D))) := by
  unfold d2enh
  positivity

-- TWIN: twin_match_k_two
theorem twin_match_k_two :
    ∀ (a0 k : ℝ), 0 < a0 → Equal (fun s => k * Qlaw a0 s) a0 → k = 2 := by
  intro a0 k ha h
  linarith

-- TWIN: twin_mirror_curvature_negative
theorem twin_mirror_curvature_negative (a0 D : ℝ) (ha : 0 < a0) (hD : 0 < D) :
    d2enh a0 D (Real.log (a0 / (a0 + D))) ≤ 0 := by
  unfold d2enh
  positivity

end W2B
