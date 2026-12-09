-- QFLOOR MUTANT: claims the clipped-charge law value equals the exact law value, and the other word.
-- Must exit 1.
import Mathlib.Tactic.NormNum

def lawval : ℚ := (1 + 1 * 1) / (1 - 1/10)^2
def clipneg : ℚ := 1 / (1 - 1/10)

theorem qfloor_clip_eq_law : clipneg = lawval := by norm_num [clipneg, lawval]

def word (n : Nat) : Nat := if n = 0 then 1 else 0
theorem qfloor_word : word 0 = 0 := by decide
