/- TCL1 altered statements: each must be refused or is proved false here -/
import Mathlib
namespace TCL1M
def Rule (D0 D E : ℝ) : Prop := 0 ≤ E ∧ (E = 0 → D ≤ D0) ∧ (0 < E → D = max D0 (E / (1 + E)))
/-- altered: the ceiling without the condition D0 < 1 is false (a limit of 2 lets a flux of 2 through) -/
theorem no_limit_needed_false : ¬ ∀ D0 D E : ℝ, Rule D0 D E → D < 1 := by
  intro h
  have h1 := h 2 2 0 ⟨le_rfl, fun _ => le_rfl, fun h => absurd h (lt_irrefl _)⟩
  norm_num at h1
/-- altered: a ceiling at one half is false (push 3 has flux 3/4) -/
theorem half_ceiling_false : ¬ ∀ D E : ℝ, Rule 0 D E → D < 1 / 2 := by
  intro h
  have h1 := h (3 / 4) 3 ⟨by norm_num, by norm_num, fun _ => by rw [max_eq_right (by norm_num)]; norm_num⟩
  norm_num at h1
/-- altered: with a stiffness the ceiling is false: the charge is flux plus mu^2 times depth, and that passes one -/
theorem stiff_ceiling_false : ¬ ∀ D E m : ℝ, Rule 0 D E → 0 ≤ m → D + m < 1 := by
  intro h
  have h1 := h 0 0 1 ⟨le_rfl, fun _ => le_rfl, fun h => absurd h (lt_irrefl _)⟩ (by norm_num)
  norm_num at h1
end TCL1M
#print axioms TCL1M.no_limit_needed_false
#print axioms TCL1M.half_ceiling_false
#print axioms TCL1M.stiff_ceiling_false
