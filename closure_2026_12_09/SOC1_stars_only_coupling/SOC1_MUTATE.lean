-- SOC1 bookkeeping, written by soc1_lean.py from soc1.json. Word codes 0 BEATS FORM B, 1 MOVES, 2 TIES.
def word (fstarIdx : Nat) (liftCenti : Int) (closes keeps holdout : Bool) : Nat :=
  if fstarIdx < 20 && liftCenti >= 10 && closes && keeps && holdout then 0
  else if fstarIdx < 20 && liftCenti >= 10 then 1 else 2
def g10aCanonical : List Bool := [true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true]
theorem grid_size_canonical : g10aCanonical.length = 21 := by decide
theorem g10a_passing_canonical : (g10aCanonical.filter id).length = 20 := by decide
-- f_g* = 0.0 (grid index 0); HUD lift +0.339 dex (floored to 33 centidex); G10c closes False; GD True; hold-out False
theorem word_canonical : word 0 33 false true false = 1 := by decide
def g10aAlt : List Bool := [true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true]
theorem grid_size_alt : g10aAlt.length = 21 := by decide
theorem g10a_passing_alt : (g10aAlt.filter id).length = 21 := by decide
-- f_g* = 0.0 (grid index 0); HUD lift +0.348 dex (floored to 34 centidex); G10c closes False; GD True; hold-out False
theorem word_alt : word 0 34 false true false = 1 := by decide
