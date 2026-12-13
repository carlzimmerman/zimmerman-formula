import QW5B7_Lambda

/-!
# CONTROL B (must COMPILE)

`kappa < 1/(4M)` at `Lam > 0`, and `kappa = 1/(4M)` at `Lam = 0`, `r = 2M` — the twin B mutation
undone.
-/

noncomputable section
namespace QW5B7ControlB
open QW5B7L

theorem kappa_below_schwarzschild {M r : ℝ} (hM : 0 < M) (h1 : 2*M < r) (h2 : r ≤ 3*M) :
    (3*M - r)/r^2 < 1/(4*M) :=
  kappa_lt_schwarzschild hM h1 h2

theorem kappa_at_Lam0 {M : ℝ} (hM : 0 < M) :
    |3*M - 2*M|/(2*M)^2 = 1/(4*M) :=
  kappa_schwarzschild_control hM

end QW5B7ControlB

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
