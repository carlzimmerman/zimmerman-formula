-- PSR1: gate and word logic on the integer table (primary compilation, from psr1_gate.json and psr1_grade_real.json).
-- 16 cells per footing: four halo-free census rows (low, middle lower, middle upper, high) x four halo masses.
-- S x 1000 rounded down; D x 1000 rounded up (toward the law), so each rounding is against the word read.
def sLine : Int := 2000
def dLine : Int := 4000
def sCan : List Int := [4181, 4146, 4118, 4088, 3216, 3200, 3189, 3179, 3868, 3845, 3828, 3810, 3460, 3451, 3446, 3443]
def sAlt : List Int := [4823, 4783, 4749, 4712, 3654, 3628, 3608, 3587, 4431, 4399, 4372, 4344, 3901, 3880, 3864, 3848]
def dCan : List Int := [-80765, -85486, -89586, -94268, -64972, -70116, -74573, -79651, -85896, -90948, -95315, -100283, -76831, -82135, -86716, -91920]
def dAlt : List Int := [-79747, -84468, -88568, -93250, -57352, -62497, -66953, -72031, -81596, -86648, -91015, -95983, -68697, -74002, -78582, -83786]

-- gate: EVALUABLE iff S >= 2 on every row and mass
theorem cells_can : sCan.length = 16 ∧ dCan.length = 16 := by decide
theorem cells_alt : sAlt.length = 16 ∧ dAlt.length = 16 := by decide
theorem evaluable_can : sCan.all (fun s => decide (s ≥ sLine)) = true := by decide
theorem evaluable_alt : sAlt.all (fun s => decide (s ≥ sLine)) = true := by decide
-- word: HALO PREFERRED iff D <= -4 on every row and mass; then LAW PREFERRED and NOT DISTINGUISHED are excluded
theorem halo_preferred_can : dCan.all (fun d => decide (d ≤ -dLine)) = true := by decide
theorem halo_preferred_alt : dAlt.all (fun d => decide (d ≤ -dLine)) = true := by decide
theorem not_law_preferred_can : dCan.all (fun d => decide (d ≥ dLine)) = false := by decide
theorem not_law_preferred_alt : dAlt.all (fun d => decide (d ≥ dLine)) = false := by decide
