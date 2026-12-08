-- SLT1: margin rows and structure rows (written by slt1_grade.py from slt1.json / slt1_grade.json).
-- Margin = round(c_s^2 + sigma_NT^2 - c*^2) in (m/s)^2 at the frozen sheet density, n 0.7, T* 4.22e-26.
-- Structure row = (sheet 0/1/2, unstable regime, B not protecting, lifetime measured, lifetime yr, ceil(3 t_g) yr, margin).
-- Contradiction needs sheet = 2 (established), regime, B, measured, lifetime > 3 t_g. Footings never pooled.
-- kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing.
def contradicts (p : Nat × Nat × Nat × Nat × Nat × Nat × Int) : Bool :=
  decide (p.1 = 2) && decide (p.2.1 = 1) && decide (p.2.2.1 = 1) && decide (p.2.2.2.1 = 1) && decide (p.2.2.2.2.2.1 < p.2.2.2.2.1)
def marginCanonical_00 : Int := -16298
def marginCanonical_01 : Int := -6298
def marginCanonical_02 : Int := 23702
def marginCanonical_05 : Int := 233702
def rowsCanonical : List (Nat × Nat × Nat × Nat × Nat × Nat × Int) := [(1, 0, 1, 0, 2700000, 90035, -106150), (1, 0, 1, 0, 0, 98635, -88447), (0, 0, 1, 0, 300000, 1000000000000, 16534), (0, 0, 1, 0, 1500000, 1000000000000, 34578), (1, 0, 0, 0, 0, 90035, -106150), (0, 0, 1, 0, 0, 1000000000000, 41697), (0, 0, 1, 1, 450000, 1000000000000, 13738), (0, 0, 1, 1, 750000, 1000000000000, 29453), (0, 1, 1, 1, 1400000, 311418, -8873)]
def marginAlt_00 : Int := -24006
def marginAlt_01 : Int := -14006
def marginAlt_02 : Int := 15994
def marginAlt_05 : Int := 225994
def rowsAlt : List (Nat × Nat × Nat × Nat × Nat × Nat × Int) := [(1, 0, 1, 0, 2700000, 82232, -127253), (1, 0, 1, 0, 0, 88627, -109549), (0, 0, 1, 0, 300000, 1000000000000, 8442), (0, 0, 1, 0, 1500000, 1000000000000, 32491), (1, 0, 0, 0, 0, 82232, -127253), (0, 0, 1, 0, 0, 1000000000000, 41672), (0, 0, 1, 1, 450000, 1000000000000, 9017), (0, 0, 1, 1, 750000, 1000000000000, 27075), (0, 1, 1, 1, 1400000, 225217, -16964)]
theorem signCanonical_00 : marginCanonical_00 < 0 := by decide
theorem signCanonical_01 : marginCanonical_01 < 0 := by decide
theorem signCanonical_02 : marginCanonical_02 > 0 := by decide
theorem signCanonical_05 : marginCanonical_05 > 0 := by decide
theorem none_contradicts_canonical : rowsCanonical.all (fun p => !contradicts p) = true := by decide
theorem signAlt_00 : marginAlt_00 < 0 := by decide
theorem signAlt_01 : marginAlt_01 < 0 := by decide
theorem signAlt_02 : marginAlt_02 > 0 := by decide
theorem signAlt_05 : marginAlt_05 > 0 := by decide
theorem none_contradicts_alt : rowsAlt.all (fun p => !contradicts p) = true := by decide
