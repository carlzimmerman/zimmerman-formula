-- SEF1 MUTANT: every theorem claims the other word; must fail.
def word (n0 n1 n2 : Nat) : Nat := if 0 < n0 + n1 + n2 then 1 else 0
def win (n : Nat) : Nat := if 0 < n then 1 else 0
theorem sef1_stageA : word 1 0 0 = 0 := by decide
theorem sef1_canonical : win 660 = 0 := by decide
theorem sef1_alt : win 660 = 0 := by decide
