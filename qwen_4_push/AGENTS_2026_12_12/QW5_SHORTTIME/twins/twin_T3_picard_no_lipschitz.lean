import QW5ShortTimePicard

/-!
# Twin T3 — the Picard bundle with the LIPSCHITZ CLAUSE at `L = 0` (must FAIL on content)

Lane QW5_SHORTTIME. `picard_local` needs a Lipschitz bound with constant `L`; the frozen
`2 eps L <= 1` is the contraction condition. Dropping it (claiming `L = 0`) is false already for
the non-Lipschitz field `F y = sqrt |y|` at `y0 = 0`: `‖F 1 - F 0‖ = 1` but `0 * ‖1 - 0‖ = 0`.
-/

namespace QW5ShortTime

theorem twin_picard_no_lipschitz :
    ‖Real.sqrt |(1 : ℝ)| - Real.sqrt |(0 : ℝ)|‖ ≤ (0 : ℝ) * ‖(1 : ℝ) - 0‖ := by
  norm_num

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
