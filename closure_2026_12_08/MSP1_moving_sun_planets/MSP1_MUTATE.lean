-- MSP1 MUTANT: every theorem claims another word; must fail.
def word (n t : Nat) : Nat := if n = t then 2 else if 0 < n then 1 else 0
theorem msp1_canonical : word 637 660 = 2 := by decide
theorem msp1_alt : word 590 660 = 2 := by decide
