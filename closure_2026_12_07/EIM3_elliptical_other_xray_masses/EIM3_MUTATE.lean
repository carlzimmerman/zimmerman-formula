-- EIM3 MUTATE: a planted false count must fail (exit 1).
def line : Int := 100
def inside (d : Int) : Bool := decide (-line ≤ d ∧ d ≤ line)
def seven : List Int := [-4, -5, 3, 160, 52, -245, 126]
theorem seven_reproduced_false : (seven.filter inside).length = 5 := by decide
