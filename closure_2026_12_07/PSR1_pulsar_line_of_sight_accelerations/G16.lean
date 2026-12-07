-- G16: the row added to form B's gate table by the owner's decision 2026-12-07l, and the counts with it.
-- Word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED. Order G0, G1, ..., G15, then G16.
-- The sixteen words by decision are those of closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md
-- (G8 PASSES by that decision; the light-cone FAILS is printed beside it).
def sixteen : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, -1, 1, 0]

-- G16's word from PSR1's integer table (D x 1000 rounded toward the law; S x 1000 rounded down), primary compilation
def sLine : Int := 2000
def dLine : Int := 4000
def sCan : List Int := [4181, 4146, 4118, 4088, 3216, 3200, 3189, 3179, 3868, 3845, 3828, 3810, 3460, 3451, 3446, 3443]
def sAlt : List Int := [4823, 4783, 4749, 4712, 3654, 3628, 3608, 3587, 4431, 4399, 4372, 4344, 3901, 3880, 3864, 3848]
def dCan : List Int := [-80765, -85486, -89586, -94268, -64972, -70116, -74573, -79651, -85896, -90948, -95315, -100283, -76831, -82135, -86716, -91920]
def dAlt : List Int := [-79747, -84468, -88568, -93250, -57352, -62497, -66953, -72031, -81596, -86648, -91015, -95983, -68697, -74002, -78582, -83786]

-- FAILS iff the footing is evaluable and the frozen word is HALO PREFERRED (D <= -4 on every row and mass)
def g16 (s d : List Int) : Int :=
  if s.all (fun x => decide (x ≥ sLine)) then
    (if d.all (fun x => decide (x ≤ -dLine)) then -1 else 1)
  else 0

theorem g16_canonical_fails : g16 sCan dCan = -1 := by decide
theorem g16_alt_fails : g16 sAlt dAlt = -1 := by decide

def count (w : Int) (l : List Int) : Nat := (l.filter (fun x => decide (x = w))).length

-- the sixteen gates by decision: 10 / 5 / 1
theorem sixteen_rows : sixteen.length = 16 := by decide
theorem sixteen_counts : count 1 sixteen = 10 ∧ count (-1) sixteen = 5 ∧ count 0 sixteen = 1 := by decide
-- seventeen rows with G16, either footing: 10 / 6 / 1
theorem seventeen_counts_canonical :
    count 1 (sixteen ++ [g16 sCan dCan]) = 10 ∧ count (-1) (sixteen ++ [g16 sCan dCan]) = 6 ∧ count 0 (sixteen ++ [g16 sCan dCan]) = 1 := by decide
theorem seventeen_counts_alt :
    count 1 (sixteen ++ [g16 sAlt dAlt]) = 10 ∧ count (-1) (sixteen ++ [g16 sAlt dAlt]) = 6 ∧ count 0 (sixteen ++ [g16 sAlt dAlt]) = 1 := by decide
