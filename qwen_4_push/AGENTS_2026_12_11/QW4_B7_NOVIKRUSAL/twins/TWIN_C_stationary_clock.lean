import QW4B7_NovikovKruskal

/-!
# TWIN C (must FAIL to compile)

A clock with the record's unit static rate `xi(T) = 1` everywhere, hence at the bifurcation sphere — the
claim that a regular clock can be stationary across the bifurcation. `QW4B7.no_unit_rate_clock` proves the
negation for EVERY clock; the proof below hands that theorem to the opposite goal, so the failure is on
content.
-/

noncomputable section
namespace QW4B7TwinC

theorem stationary_clock_exists :
    ∃ T : ℝ → ℝ → ℝ, ∀ U V, QW4B7.xiT 1 T U V = 1 := by
  exact QW4B7.no_unit_rate_clock 1

end QW4B7TwinC

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
