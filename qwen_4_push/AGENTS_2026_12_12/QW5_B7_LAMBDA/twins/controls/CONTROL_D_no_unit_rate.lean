import QW5B7_Lambda

/-!
# CONTROL D (must COMPILE)

No clock has the unit static rate at the bifurcation sphere, for every `kappa` — including a `kappa`
different from the black-hole one. The twin D mutation undone.
-/

noncomputable section
namespace QW5B7ControlD
open QW5B7L

theorem no_unit_rate_clock_any (kappa : ℝ) (T : ℝ → ℝ → ℝ) :
    ¬ ∀ U V, xiT kappa T U V = 1 :=
  no_unit_rate_clock kappa T

theorem no_unit_rate_clock_two_kappas (T : ℝ → ℝ → ℝ) :
    (¬ ∀ U V, xiT (1/4) T U V = 1) ∧ (¬ ∀ U V, xiT (1/20) T U V = 1) :=
  ⟨no_unit_rate_clock (1/4) T, no_unit_rate_clock (1/20) T⟩

end QW5B7ControlD

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
