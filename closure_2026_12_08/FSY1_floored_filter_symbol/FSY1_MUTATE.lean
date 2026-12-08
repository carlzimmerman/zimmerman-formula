-- FSY1 MUTANT: every theorem claims the other word; must fail.
def word (lH lP : Int) : Nat := if lH ≤ lP then 1 else 0
theorem fsy1_canonical : word (-41429) (-27143) = 0 := by decide
theorem fsy1_alt : word (-41429) (-27143) = 0 := by decide
-- post hoc, no word: nonlinear phantom, eta_P an upper bound
theorem fsy1_posthoc_canonical : word (-41429) (-52857) = 1 := by decide
-- post hoc, no word: nonlinear phantom, eta_P an upper bound
theorem fsy1_posthoc_alt : word (-41429) (-54286) = 1 := by decide
