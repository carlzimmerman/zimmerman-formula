/- SPC1 false twin: three false claims; each must fail (exactly three errors, exit 1). -/
import Mathlib

namespace SPC1Twin

-- (a) false: eta = 2 gamma would be superluminal
theorem twin_front : (1 : ℝ) < (1 : ℝ) / 2 := by norm_num

-- (b) false: a superluminal mode (1.01) emitted by a 0.99 particle
theorem twin_cherenkov : (1.01 : ℝ) / 0.99 < 1 := by norm_num

-- (d) false: the heavy mode stays fast at k = 10 Lambda (Lambda = 1, v_p = 1)
theorem twin_trap : (1 : ℝ) ^ 2 / (10 : ℝ) ^ 3 ≥ 1 := by norm_num

end SPC1Twin
