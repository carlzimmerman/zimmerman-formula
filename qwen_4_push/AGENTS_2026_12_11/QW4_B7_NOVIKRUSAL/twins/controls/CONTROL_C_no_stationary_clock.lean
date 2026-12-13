import QW4B7_NovikovKruskal

/-!
# Control C (must COMPILE)

Twin C with the mutation undone: NO clock has the record's unit static rate everywhere, hence none at the
bifurcation sphere (`QW4B7.no_unit_rate_clock`, the exact obstruction `xi(T)|_B = 0`).
-/

noncomputable section
namespace QW4B7CtrlC

theorem no_stationary_clock :
    ¬ ∃ T : ℝ → ℝ → ℝ, ∀ U V, QW4B7.xiT 1 T U V = 1 := by
  rintro ⟨T, hT⟩
  exact QW4B7.no_unit_rate_clock 1 T hT

end QW4B7CtrlC

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
