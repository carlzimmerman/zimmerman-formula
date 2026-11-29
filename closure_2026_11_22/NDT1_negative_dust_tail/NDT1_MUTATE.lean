/- NDT1 MUTATE twin: false versions of K2 (Q > 1 gives negative K energy) and S2 (N0 < 0 keeps omega^2 >= 0). Must FAIL. -/
import Mathlib

namespace NDT1_MUTATE

theorem K2_false (c Q : ℝ) (hc : 0 < c) (hQ : 1 < Q) : c * (Q ^ 2 - 1) / 2 < 0 := by
  nlinarith

theorem S2_false (K mu N0 s k : ℝ) (hK : 0 < K) (hmu : 0 < mu) (hN : N0 < 0) (hs0 : 0 ≤ s) (hs1 : s < 1)
    (hk : mu ^ 2 < s * (2 - s) * k ^ 2) :
    0 ≤ -K * N0 * (mu ^ 2 - s * (2 - s) * k ^ 2) / (mu ^ 2 + (1 - s) ^ 2 * k ^ 2) := by
  have hden : 0 < mu ^ 2 + (1 - s) ^ 2 * k ^ 2 := by positivity
  apply div_nonneg _ hden.le
  nlinarith

end NDT1_MUTATE
