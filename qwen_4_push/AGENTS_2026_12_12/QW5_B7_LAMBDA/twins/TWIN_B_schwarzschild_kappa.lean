import QW5B7_Lambda

/-!
# TWIN B (must FAIL to compile)

The `Lam > 0` horizon claimed to carry the Schwarzschild surface gravity `1/(4M)` — FALSE
(`kappa_h < 1/(4M)`), and the proof below is `kappa_lt_schwarzschild` handed to the opposite goal.
-/

noncomputable section
namespace QW5B7TwinB
open QW5B7L

theorem kappa_is_schwarzschild {M Lam r : ℝ} (hM : 0 < M) (_hL : 0 < Lam)
    (h1 : 2*M < r) (h2 : r ≤ 3*M) : (3*M - r)/r^2 = 1/(4*M) := by
  exact kappa_lt_schwarzschild hM h1 h2

end QW5B7TwinB

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
