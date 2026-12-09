-- DPS1: kill-only words from the integer table (p x 1e6; line 2700 = p 0.0027). Written by dps1_make_lean.py
-- from dps1_grade.json. Certifies the step from the quoted p values to the words only. kappa = 1/2 FITTED. Adopts nothing.
def pLine : Int := 2700
def RMv_canonical : List Int := [1, 1, 1, 1]
def RMphi_canonical : List Int := [1, 1, 1, 1]
def EF_canonical : List Int := [1, 1, 1, 1]
def H_canonical : List Int := [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
def orbEF_canonical : List Int := [225223, 232339, 191947, 191558]
def RMv_alt : List Int := [1, 1, 1, 1]
def RMphi_alt : List Int := [1, 1, 1, 1]
def EF_alt : List Int := [1, 1, 1, 1]
def H_alt : List Int := [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
def orbEF_alt : List Int := [210561, 219260, 179131, 179717]
def excl (xs : List Int) : Bool := xs.all (fun p => decide (p < pLine))
theorem bracket_excluded_canonical : (excl RMv_canonical && excl RMphi_canonical && excl EF_canonical) = true := by decide
theorem halo_excluded_canonical : excl H_canonical = true := by decide   -- with the bracket: FAILS, SHARED FAIL
theorem orbital_subset_EF_not_excluded_canonical : orbEF_canonical.all (fun p => decide (p ≥ pLine)) = true := by decide
theorem bracket_excluded_alt : (excl RMv_alt && excl RMphi_alt && excl EF_alt) = true := by decide
theorem halo_excluded_alt : excl H_alt = true := by decide   -- with the bracket: FAILS, SHARED FAIL
theorem orbital_subset_EF_not_excluded_alt : orbEF_alt.all (fun p => decide (p ≥ pLine)) = true := by decide
-- planted false: the exact field NOT excluded on the canonical word set
theorem planted_false : EF_canonical.all (fun p => decide (p ≥ pLine)) = true := by decide
