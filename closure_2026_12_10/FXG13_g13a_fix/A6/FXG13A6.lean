/-
FXG13 A6 (criteria a14d4ec77d): algebra behind the G13a grader-assumption audit.
1. thin_shell_outside: a thin shell of radius a > R contributes Sigma-bar(<R) - Sigma(R) < 0 per unit;
   in the variable s = sqrt(1 - R^2/a^2), 0 < s < 1, the ESD per unit is (1 - s)/(1 - s^2) - 1/(2 s) < 0
   (mean inside R: (1 - s)/(1 - s^2) after normalisation; Sigma at R: 1/(2 s)).
2. z_scale: (F m - p)/(F s) > (m - p)/s for m > p > 0, s > 0, F > 1.
Information only: adopts nothing, changes no gate word.
-/
import Mathlib

theorem thin_shell_outside (s : ℝ) (h0 : 0 < s) (h1 : s < 1) :
    (1 - s) / (1 - s ^ 2) - 1 / (2 * s) < 0 := by
  have hd : (0:ℝ) < 1 - s ^ 2 := by nlinarith
  have hq : (1 - s) / (1 - s ^ 2) = 1 / (1 + s) := by
    rw [div_eq_div_iff (ne_of_gt hd) (by linarith)]; ring
  rw [hq, sub_neg, div_lt_div_iff₀ (by linarith) (by linarith)]
  nlinarith

theorem z_scale (m p s F : ℝ) (_hmp : p < m) (hp : 0 < p) (hs : 0 < s) (hF : 1 < F) :
    (m - p) / s < (F * m - p) / (F * s) := by
  rw [div_lt_div_iff₀ hs (by positivity)]
  nlinarith [mul_pos hs hp, mul_pos (sub_pos.mpr hF) (mul_pos hs hp)]

/-- the words -/
inductive Word | auditMoves | noChange | notEvaluable deriving DecidableEq
def word (withinPasses missing : Bool) : Word :=
  if withinPasses then Word.auditMoves else if missing then Word.notEvaluable else Word.noChange
theorem word_noChange : word false false = Word.noChange := by decide
theorem word_moves : word true false = Word.auditMoves := by decide
#print axioms thin_shell_outside
#print axioms z_scale
#print axioms word_noChange
