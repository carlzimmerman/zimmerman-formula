-- SEF2 MUTANT: every theorem claims the other word; must fail.
def word (n : Nat) : Nat := if 0 < n then 1 else 0
theorem sef2_stageA : word 1 = 0 := by decide
theorem sef2_canonical : word 660 = 0 := by decide
theorem sef2_alt : word 660 = 0 := by decide
