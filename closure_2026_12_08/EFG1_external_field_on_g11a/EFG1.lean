-- EFG1: from the printed numbers (efg1.out, Reading 1, CENTRAL) to the words, per footing.
-- Certifies the bookkeeping only, not the numbers, the physics, the data or the code.
-- Words: 1 TURNS, 2 CUTS THE OUTER ONLY, 3 RAISES THE INNER ONLY, 4 DOES NOT HELP, 0 NOT EVALUABLE.
-- Band offsets in sigma x 1000 at g_ext/a0 = 0.005, 0.01, 0.02, 0.03, 0.05; inside the line: |n| <= 2000.
def inside (n : Int) : Bool := n.natAbs ≤ 2000
def anyB : List Bool → Bool | [] => false | b :: t => b || anyB t
def zipIn : List Int → List Int → List Bool | a :: s, b :: t => (inside a && inside b) :: zipIn s t | _, _ => []
def word (ctl : Bool) (g1 g3 : List Int) : Nat :=
  if !ctl then 0 else if anyB (zipIn g1 g3) then 1 else if anyB (g3.map inside) then 2
  else if anyB (g1.map inside) then 3 else 4
def controls : Bool := true
def g1_canonical : List Int := [6160, 6160, 6161, 6161, 6165]
def g3_canonical : List Int := [-8588, -8588, -8588, -8587, -8585]
def g1_alt : List Int := [6039, 6039, 6039, 6040, 6047]
def g3_alt : List Int := [-8643, -8643, -8643, -8642, -8639]
theorem words : word controls g1_canonical g3_canonical = 4 ∧ word controls g1_alt g3_alt = 4 := by decide
