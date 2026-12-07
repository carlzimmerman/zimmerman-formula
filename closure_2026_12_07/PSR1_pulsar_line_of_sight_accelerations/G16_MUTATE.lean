-- G16 MUTATE: a planted false count (five FAILS over seventeen rows) must fail (exit 1).
def seventeen : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, -1, 1, 0, -1]
def count (w : Int) (l : List Int) : Nat := (l.filter (fun x => decide (x = w))).length
theorem seventeen_fails_false : count (-1) seventeen = 5 := by decide
