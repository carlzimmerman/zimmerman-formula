/- HCK1 A2 MUTATE twin: every theorem here is false and must fail to compile (exit 1). -/
import Mathlib

namespace HCK1A2M

def br2 (s : ℝ) : ℝ := (1 * s - 0 * 0) + ((-1) * 1 - 0 * 0) + (0 * 0 - 0 * 0)   -- {tau - tau', s p + p'}

/-- M1: switch overshoot s = 2 has a nonnegative reduced kinetic coefficient (false: it is -a, a ghost). -/
theorem M1_overshoot_no_ghost (a : ℝ) (ha : 0 < a) : 0 ≤ (1 - 2) * a := by
  nlinarith

/-- M2: at s = 1/2 the pair is first class (false: the bracket is s - 1 = -1/2). -/
theorem M2_first_class_half : br2 (1 / 2) = 0 := by
  norm_num [br2]

/-- M3: the junction layer vanishes at Q = 2 (false: it is a). -/
theorem M3_layer_Q2 (a : ℝ) (ha : 0 < a) : a * ((2:ℝ) - 1) ^ 2 = 0 := by
  ring_nf; linarith

end HCK1A2M
