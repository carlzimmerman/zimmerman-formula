-- MSB1 MUTANT: every theorem claims another word; must fail.
def word (n t : Nat) : Nat := if n = t then 2 else if 0 < n then 1 else 0
theorem msb1_canonical : word 92 660 = 2 := by decide
theorem msb1_alt : word 92 660 = 2 := by decide
