/- MUT2 MUTATE: a member planted at PASS 15 / 0 / 2 / 0 must contradict the lane's best card.
   This file must fail to compile (exit 1). -/
def P  : Nat := 15
def F  : Nat := 0
def ND : Nat := 2
def NG : Nat := 0
theorem planted_pass_matches_the_best : P = 12 := by decide
theorem planted_no_fails : F = 3 := by decide
