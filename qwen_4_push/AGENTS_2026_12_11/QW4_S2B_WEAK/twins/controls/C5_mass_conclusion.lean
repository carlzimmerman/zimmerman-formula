import QW4S2B_Energy

/-!
# C5 control — the mass-level conclusion of T6.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This control must COMPILE: it is the twin W5 with the mutation undone
(the conclusion stays at mass level, `Mnm -> 0` along `atTop x atTop`, with no completeness
input).
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

theorem mass_cauchy_control {En : ℕ → ℝ} {Mid : ℕ → ℕ → ℝ} {Mnm : ℕ → ℕ → ℝ} {C i : ℝ}
    (hC : 0 < C)
    (hMnn : ∀ n m, 0 ≤ Mnm n m)
    (hineq : ∀ n m, C * Mnm n m ≤ (En n + En m) / 2 - Mid n m)
    (hMid : ∀ n m, i ≤ Mid n m)
    (hE : Tendsto En atTop (𝓝 i)) :
    Tendsto (fun p : ℕ × ℕ => Mnm p.1 p.2) (atTop ×ˢ atTop) (𝓝 0) :=
  mass_cauchy hC hMnn hineq hMid hE

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
