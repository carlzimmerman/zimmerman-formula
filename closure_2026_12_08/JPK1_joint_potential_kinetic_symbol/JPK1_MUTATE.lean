-- JPK1 MUTANT: every theorem claims the other word; must fail.
def word (n : Nat) : Nat := if 0 < n then 1 else 0
def ph (lH lU : Int) : Nat := if lH ≤ lU then 1 else 0
theorem jpk1_canonical : word 0 = 1 := by decide
-- post hoc, no word: S1 dropped (A3 holds only up to a non-constant delta_alpha m F^2 part)
theorem jpk1_posthoc_canonical : ph (-87500) (-50000) = 0 := by decide
theorem jpk1_alt : word 0 = 1 := by decide
-- post hoc, no word: S1 dropped (A3 holds only up to a non-constant delta_alpha m F^2 part)
theorem jpk1_posthoc_alt : ph (-87500) (-50000) = 0 := by decide
