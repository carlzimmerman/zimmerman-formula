import QW4S2B_Energy

/-!
# W5 — the frozen twin: mass Cauchy upgraded to sequence convergence with no completeness.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This twin must FAIL to compile: `M(q_n - q_m) -> 0` is a Cauchy statement
in the completed gradient space; without a completeness input it cannot produce a limit, and the
proof term offered here (the constant sequence at `q 0`) has the wrong type. The control file
keeps the mass-level conclusion of T6 and compiles.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

/-- W5 mutant: `M(q_n - q_m) -> 0` upgraded to asserted convergence of `q_n`, no completeness. -/
theorem mass_cauchy_w5 {E : Type*} [NormedAddCommGroup E] {q : ℕ → E}
    (h : Tendsto (fun p : ℕ × ℕ => ‖q p.1 - q p.2‖) (atTop ×ˢ atTop) (𝓝 0)) :
    ∃ L : E, Tendsto q atTop (𝓝 L) := by
  exact ⟨q 0, tendsto_const_nhds⟩

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
