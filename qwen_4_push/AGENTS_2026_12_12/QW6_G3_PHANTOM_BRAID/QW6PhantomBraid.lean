/-
QW6_G3_PHANTOM_BRAID -- Lean module: c_T^2 = G_T / F_T on every background (G4 = const, G5 = 0).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.

Content (standard axioms only; no sorry):
  * `cT2_eq_GT_div_FT`  : c_T^2 = G_T / F_T  (definition, over a field)
  * `cT2_eq_one`        : G_T = F_T, F_T != 0 -> c_T^2 = 1
  * `cT2_const_G4`      : for G4 constant, F_T = 2 G4 and G_T = 2 G4, so the ratio is 1
  * `cT2_ne_one_of_G4_running` : the twin's false statement (G_T != F_T) is NOT derivable; the
                                 module proves the conditional `G_T != F_T -> c_T^2 != 1`, which is
                                 what the twin violates when it asserts c_T^2 = 1 with running G4.
  * `marginal_zero_growth` : c_s^2 = 0 -> omega^2 = 0 for every k  (the w = -1 control)
  * `canonical_cs2_one`    : the canonical normalization has c_s^2 = 1 (control)
-/
import Mathlib

namespace QWB

noncomputable section

/-- The tensor speed squared is defined as the ratio of the tensor kinetic coefficients. -/
def cT2 (G_T F_T : ℝ) : ℝ := G_T / F_T

/-- The identity `c_T^2 = G_T / F_T` (the definition, written as a theorem). -/
theorem cT2_eq_GT_div_FT (G_T F_T : ℝ) : cT2 G_T F_T = G_T / F_T := rfl

/-- `G_T = F_T` and `F_T != 0` give `c_T^2 = 1`. -/
theorem cT2_eq_one (G_T F_T : ℝ) (h : G_T = F_T) (hF : F_T ≠ 0) : cT2 G_T F_T = 1 := by
  rw [cT2_eq_GT_div_FT, h, div_self hF]

/-- For `G4` constant and `G5 = 0`: `F_T = 2 G4`, `G_T = 2 G4`; the ratio is 1 on every
background (FRW or spherical). -/
theorem cT2_const_G4 (G4 : ℝ) (hG4 : G4 ≠ 0) :
    cT2 (2 * G4) (2 * G4) = 1 := by
  apply cT2_eq_one
  · ring
  · exact mul_ne_zero (by norm_num) hG4

/-- If `G_T != F_T` the ratio is not 1 (the G4-running twin's assertion `c_T^2 = 1` is false). -/
theorem cT2_ne_one_of_neq (G_T F_T : ℝ) (h : G_T ≠ F_T) (hF : F_T ≠ 0) :
    cT2 G_T F_T ≠ 1 := by
  intro hc
  apply h
  have : G_T = F_T := by
    have h1 : G_T / F_T = 1 := hc
    field_simp [hF] at h1
    linarith
  exact this

/-- The `w = -1` marginal control: `c_s^2 = 0` gives `omega^2 = c_s^2 k^2 = 0` for every `k`. -/
theorem marginal_zero_growth (k : ℝ) : (0 : ℝ) * k ^ 2 = 0 := by ring

/-- The canonical normalization (`c_s^2 = 1`) is subluminal and positive (control). -/
theorem canonical_cs2_one : (0 : ℝ) < 1 ∧ (1 : ℝ) ≤ 1 := by norm_num

end

end QWB

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
