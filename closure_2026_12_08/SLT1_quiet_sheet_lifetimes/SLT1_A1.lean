-- SLT1 A1 (written by slt1_a1_grade.py). Core row = (margin (m/s)^2, unstable, lifetime yr, ceil(3 t_g) yr capped 1e12).
-- Diffuse row = (sheet margin (m/s)^2, geometry 0/1/2, unstable as sheet, age measured, age yr, 3 t_g yr capped 1e12).
-- EOS row = n_H2 x 1000 for (lower spinodal, upper spinodal, n2) of the 10 K sheet; and (n1, lower, upper, n2) for uniform p 0.5.
-- kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing.
def coreContra (p : Int × Nat × Nat × Nat) : Bool := decide (p.1 < 0) && decide (p.2.1 = 1) && decide (p.2.2.2 < p.2.2.1)
def diffContra (p : Int × Nat × Nat × Nat × Nat × Nat) : Bool :=
  decide (p.1 < 0) && decide (p.2.1 = 2) && decide (p.2.2.1 = 1) && decide (p.2.2.2.1 = 1) && decide (p.2.2.2.2.2 < p.2.2.2.2.1)
def coresCanonical : List (Int × Nat × Nat × Nat) := [(22641, 0, 450000, 1000000000000), (38156, 0, 400000, 1000000000000), (10571, 0, 1000000, 1000000000000)]
def diffCanonical : List (Int × Nat × Nat × Nat × Nat × Nat) := [(1355, 1, 0, 1, 3200000, 1000000000000), (-9180, 1, 1, 1, 3162277, 306167), (2807727, 2, 0, 0, 0, 1000000000000)]
def eosSheetCanonical : Nat × Nat × Nat := (158, 17546884, 56500877)
def eosCoreCanonical : Nat × Nat × Nat × Nat := (767567, 1969397, 15880591, 28940549)
def coresAlt : List (Int × Nat × Nat × Nat) := [(18511, 0, 450000, 1000000000000), (37527, 0, 400000, 1000000000000), (4641, 0, 1000000, 1000000000000)]
def diffAlt : List (Int × Nat × Nat × Nat × Nat × Nat) := [(-14732, 1, 1, 1, 3200000, 241683), (-22133, 1, 1, 1, 3162277, 197173), (2761468, 2, 0, 0, 0, 1000000000000)]
def eosSheetAlt : Nat × Nat × Nat := (136, 20584169, 68708715)
def eosCoreAlt : Nat × Nat × Nat × Nat := (485974, 1597104, 20666487, 41823839)
theorem cores_no_contra_canonical : coresCanonical.all (fun p => !coreContra p) = true := by decide
theorem diff_no_contra_canonical : diffCanonical.all (fun p => !diffContra p) = true := by decide
theorem eos_sheet_order_canonical : eosSheetCanonical.1 < eosSheetCanonical.2.1 ∧ eosSheetCanonical.2.1 < eosSheetCanonical.2.2 := by decide
theorem eos_core_order_canonical : eosCoreCanonical.1 < eosCoreCanonical.2.1 ∧ eosCoreCanonical.2.1 < eosCoreCanonical.2.2.1 ∧ eosCoreCanonical.2.2.1 < eosCoreCanonical.2.2.2 := by decide
theorem cores_no_contra_alt : coresAlt.all (fun p => !coreContra p) = true := by decide
theorem diff_no_contra_alt : diffAlt.all (fun p => !diffContra p) = true := by decide
theorem eos_sheet_order_alt : eosSheetAlt.1 < eosSheetAlt.2.1 ∧ eosSheetAlt.2.1 < eosSheetAlt.2.2 := by decide
theorem eos_core_order_alt : eosCoreAlt.1 < eosCoreAlt.2.1 ∧ eosCoreAlt.2.1 < eosCoreAlt.2.2.1 ∧ eosCoreAlt.2.2.1 < eosCoreAlt.2.2.2 := by decide
