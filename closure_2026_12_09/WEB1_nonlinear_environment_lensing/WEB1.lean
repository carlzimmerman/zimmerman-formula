-- WEB1: from the printed numbers (web1_grade.out) to the words, per reading and footing (primary e).
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Words: 1 CLOSES, 2 MOVES, 3 DOES NOT MOVE, 0 NOT EVALUABLE. Moves in 1e-6 dex; line 20000 (0.02 dex).
def big (n : Int) : Bool := decide (20000 ≤ n.natAbs)
def anyB : List Bool → Bool | [] => false | b :: t => b || anyB t
def word (ctl before after : Bool) (m : List Int) : Nat :=
  if !ctl then 0 else if (!before && after) then 1 else if anyB (m.map big) then 2 else 3
def ctl1 : Bool := false
def m1_canonical : List Int := [-3172, -2076, -974, -269, 2]
def m1_alt : List Int := [-3304, -2247, -1073, -300, 2]
theorem words : word ctl1 false false m1_canonical = 0 ∧ word ctl1 false false m1_alt = 0 := by decide
