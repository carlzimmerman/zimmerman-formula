import FPC1_A11

/-!
FPC1 addendum A11, MUTATE twin L-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the temp directory by `build_a11.sh`); every
definition is the main file's.
Planted error: a join between two clock rates (tau = C(x) t with C'(x) != 0) whose clock scalar Q2 is static in t,
"proved" from the main file's own formula for Q2join.
-/

namespace FPC1A11

theorem join_static_M3 {Φ : ℝ} {Cf : ℝ → ℝ} {C' x : ℝ} (hC : HasDerivAt Cf C' x) (hC' : C' ≠ 0) (t : ℝ) :
    Q2join Φ Cf x t = Q2join Φ Cf x 0 := by
  rw [L6_Q2join_eq hC, L6_Q2join_eq hC]
  have : C' ^ 2 ≠ 0 := pow_ne_zero 2 hC'
  ring

end FPC1A11
