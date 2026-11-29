/-
SNK1 MUTATE twin (Q3 claims the giants are NOT oversupplied; must fail) (2026-11-23). Lane closure_2026_11_21/SNK1_crossing_energy_sink (snk1_grade.py).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Certifies algebra and three printed graded products from rounded inputs; it certifies no simulation and no word by itself.
  Q1 the sink v <- v - (1 - sqrt(1 - eps)) (v - v_c) scales the relative kinetic energy by exactly 1 - eps (0 <= eps <= 1)
  Q2 at eps = 0 the update is the identity
  Q3 canonical eps 0.5, 10.45 z 0 k 2: D 1.163 x G 2.340 > 1.26 (giants oversupplied)
  Q4 alt eps 0.5, 9.0 z 0.3 k 2: D_ext 0.4721 x G 1.6759 x rho 1.0011 < 0.794 (the one short cell)
  Q5 needed gain at 9.0 canonical z 0 k 2 (0.794 / 0.5504 > 1.44) exceeds the 10.45 ceiling 1.26 / 1.163 < 1.084
-/
import Mathlib

namespace SNK1

theorem Q1_ke (eps w : ℝ) (h0 : 0 ≤ eps) (h1 : eps ≤ 1) :
    (w - (1 - Real.sqrt (1 - eps)) * w) ^ 2 = (1 - eps) * w ^ 2 := by
  have h : Real.sqrt (1 - eps) ^ 2 = 1 - eps := Real.sq_sqrt (by linarith)
  have e : w - (1 - Real.sqrt (1 - eps)) * w = Real.sqrt (1 - eps) * w := by ring
  rw [e, mul_pow, h]

theorem Q2_identity (w : ℝ) : w - (1 - Real.sqrt (1 - 0)) * w = w := by
  simp

theorem Q3_giants : (1.163 : ℝ) * 2.340 ≤ 1.26 := by norm_num

theorem Q4_short_cell : (0.4721 : ℝ) * 1.6759 * 1.0011 < 0.794 := by norm_num

theorem Q5_window : (0.794 : ℝ) / 0.5504 > 1.44 ∧ (1.26 : ℝ) / 1.163 < 1.084 := by
  constructor <;> norm_num

end SNK1
