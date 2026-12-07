-- G16 by the owner's decision 2026-12-07n: NOT DECIDED for form B, the exact-field reading alone FAILS, and the counts.
-- Word codes: 1 = PASSES, -1 = FAILS, 0 = NOT DECIDED. Order G0, G1, ..., G15, then G16.
-- Lists are copied from G16.lean, RKZ2.lean and RKZ3.lean; nothing is recomputed.
def sixteen : List Int := [-1, 1, -1, 1, 1, 1, 1, 1, 1, 1, -1, -1, 1, -1, 1, 0]

-- the exact-field reading alone: PSR1's frozen grade (D x 1000, S x 1000), as in G16.lean
def sLine : Int := 2000
def dLine : Int := 4000
def sCan : List Int := [4181, 4146, 4118, 4088, 3216, 3200, 3189, 3179, 3868, 3845, 3828, 3810, 3460, 3451, 3446, 3443]
def sAlt : List Int := [4823, 4783, 4749, 4712, 3654, 3628, 3608, 3587, 4431, 4399, 4372, 4344, 3901, 3880, 3864, 3848]
def dCan : List Int := [-80765, -85486, -89586, -94268, -64972, -70116, -74573, -79651, -85896, -90948, -95315, -100283, -76831, -82135, -86716, -91920]
def dAlt : List Int := [-79747, -84468, -88568, -93250, -57352, -62497, -66953, -72031, -81596, -86648, -91015, -95983, -68697, -74002, -78582, -83786]
def exactField (s d : List Int) : Int :=
  if s.all (fun x => decide (x ≥ sLine)) then
    (if d.all (fun x => decide (x ≤ -dLine)) then -1 else 1)
  else 0
theorem exact_field_alone_fails : exactField sCan dCan = -1 ∧ exactField sAlt dAlt = -1 := by decide

-- form B: decision 2026-11-24b's kill-only rule on the bracket. Distances in sigma x 100.
-- star motions: published K_z against the whole bracket, RKZ2 [canonical, alt] and RKZ3 [P can, P alt, Pa can, Pa alt]
def bracketRKZ2 : List Int := [0, 0]
def bracketRKZ3 : List Int := [60, 0, 122, 54]
-- pulsars (post-result information, not a frozen grade): sigma from the round reading RM-v, 16 cases, and the
-- largest S between RM-v and the predicted halo
def fromRMv : List Int := [130, 77, 203, 167, 141, 88, 212, 174, 161, 85, 239, 182, 174, 98, 250, 192]
def sHalo : List Int := [134, 155, 137, 158, 142, 155, 143, 160, 138, 164, 137, 162, 144, 157, 145, 161]
def line3 : Int := 300
def line2 : Int := 200
-- kill-only: FAILS if any distance from the bracket reaches 3 sigma, else NOT DECIDED; the rule has no PASSES
def g16FormB : Int := if (bracketRKZ2 ++ bracketRKZ3 ++ fromRMv).all (fun d => decide (d < line3)) then 0 else -1
theorem g16_formB_not_decided : g16FormB = 0 := by decide
theorem pulsars_cannot_split_round_from_halo : sHalo.all (fun s => decide (s < line2)) = true := by decide

def count (w : Int) (l : List Int) : Nat := (l.filter (fun x => decide (x = w))).length
theorem sixteen_counts : count 1 sixteen = 10 ∧ count (-1) sixteen = 5 ∧ count 0 sixteen = 1 := by decide
-- seventeen rows with G16 by decision 12-07n: 10 / 5 / 2
theorem seventeen_counts :
    count 1 (sixteen ++ [g16FormB]) = 10 ∧ count (-1) (sixteen ++ [g16FormB]) = 5 ∧ count 0 (sixteen ++ [g16FormB]) = 2 := by decide

-- PLANTED FALSE: the superseded count of six FAILS. Must not compile.
theorem planted_six_fails : count (-1) (sixteen ++ [g16FormB]) = 6 := by decide
