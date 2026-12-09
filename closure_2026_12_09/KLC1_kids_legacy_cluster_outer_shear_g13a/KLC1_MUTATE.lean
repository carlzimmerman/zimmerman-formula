/- KLC1_MUTATE: one planted-false statement (canonical primary word flipped); must fail.
 KLC1 (G13a form B on PRX1's D13-B, KiDS-Legacy): the word arithmetic of klc1.json. Certifies the bookkeeping only
(line |Z| <= 2 in both h cells, word per footing, FRAGILE logic, controls as booleans), not the numbers, data or code.
Z in 1e-6 (h 0.672, h 0.686). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/
namespace KLC1

def line : Int := 2000000
def cellPass (z : Int) : Bool := decide (z ≤ line ∧ -line ≤ z)
def pass (p : Int × Int) : Bool := cellPass p.1 && cellPass p.2
-- word codes: 1 PASSES, -1 FAILS
def word (p : Int × Int) : Int := if pass p then 1 else -1

def canP : Int × Int := (3663211, 3378845)
def canF0615 : Int × Int := (3377053, 3160829)
def canLEAK0 : Int × Int := (3657659, 3374361)
def canRANDOFF : Int × Int := (3925993, 3520020)
def canPZ03 : Int × Int := (3210599, 3002380)
def canMLO : Int × Int := (3846364, 3518405)
def canMHI : Int × Int := (3480059, 3239286)
def altP : Int × Int := (3662232, 3377606)
def altF0615 : Int × Int := (3376150, 3159669)
def altLEAK0 : Int × Int := (3656681, 3373123)
def altRANDOFF : Int × Int := (3924943, 3518728)
def altPZ03 : Int × Int := (3209485, 3001687)
def altMLO : Int × Int := (3845336, 3517114)
def altMHI : Int × Int := (3479129, 3238098)

def controls : List Bool := [true, true, true, true, true, true]  -- K0, K1a_noisefree, K1b_noisy, K2_cross_null, MUTATE, redirect

theorem can_primary_word : word canP = 1 := by decide  -- MUTANT: canonical word flipped
theorem can_variants_keep : word canF0615 = word canP ∧ word canLEAK0 = word canP ∧ word canRANDOFF = word canP ∧ word canPZ03 = word canP ∧ word canMLO = word canP ∧ word canMHI = word canP := by decide
theorem alt_primary_word : word altP = -1 := by decide
theorem alt_variants_keep : word altF0615 = word altP ∧ word altLEAK0 = word altP ∧ word altRANDOFF = word altP ∧ word altPZ03 = word altP ∧ word altMLO = word altP ∧ word altMHI = word altP := by decide
theorem controls_state : controls.all id = true := by decide

end KLC1
