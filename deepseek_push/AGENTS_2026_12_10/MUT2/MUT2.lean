/- MUT2 certificate: the best VALID tally per footing, the word arithmetic, and the binding rows.
   The integers are those printed by mut2_final_select.py / mut2_report.py; this file certifies the
   arithmetic only.  kappa = 1/2 and 5.41 FITTED. -/
def P  : Nat := 12      -- PASSES  (the best valid card, both footings)
def F  : Nat := 3       -- FAILS   (G0b, G10c, G11a)
def ND : Nat := 2       -- NOT DECIDED (G15, G16)
def NG : Nat := 0       -- NOT GRADED
def ROWS : Nat := 17

theorem tally_sums : P + F + ND + NG = ROWS := by decide

/-- the lane's BEATS word: PASSES >= 11, FAILS <= 5, NOT GRADED = 0 -/
theorem beats_form_B : P >= 11 ∧ F <= 5 ∧ NG = 0 := by decide

/-- PASS is 15 / 0 / 2 / 0 and is not reached -/
theorem no_pass : ¬ (P = 15 ∧ F = 0 ∧ NG = 0) := by decide

theorem two_not_decided : ND = 2 := by decide

def fails : List String := ["G0", "G10", "G11"]
theorem three_fails : fails.length = F := by decide
theorem binding_rows : fails = ["G0", "G10", "G11"] := by rfl
