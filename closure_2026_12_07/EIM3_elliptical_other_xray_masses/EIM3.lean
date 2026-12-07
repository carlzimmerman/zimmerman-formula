-- EIM3: count and word logic on the integer table (Delta x 1000 at 8 Re, primary source; from eim3.json int_table).
-- Order of `seven`: NGC 720, 1407, 4125, 4261, 4472, 4649, 6482. Carriers: NGC 720, 4472, 1407.
def line : Int := 100
def inside (d : Int) : Bool := decide (-line ≤ d ∧ d ≤ line)
def carriers : List Int := [-4, 52, -5]
def seven : List Int := [-4, -5, 3, 160, 52, -245, 126]

-- lane word REPRODUCED: at least two carriers covered (all three are) and every covered one inside the line
theorem carriers_covered : carriers.length = 3 := by decide
theorem carriers_all_reproduced : carriers.all inside = true := by decide
-- all seven: 4 REPRODUCED, 2 HIGHER, 1 LOWER
theorem seven_reproduced : (seven.filter inside).length = 4 := by decide
theorem seven_higher : (seven.filter (fun d => decide (d > line))).length = 2 := by decide
theorem seven_lower : (seven.filter (fun d => decide (d < -line))).length = 1 := by decide
