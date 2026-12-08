/- TTA1: word logic on the printed numbers (tta1_stage1.out / tta1_stage2.out) as integer instances.
A in units of 1e-6. Lines: 0.035 = 35000 (SPLIT VISIBLE), switch s in 1e-3. Adopts nothing. kappa = 1/2 FITTED. -/
namespace TTA1
-- canonical: open class max |A_U - A_B| = 0.000495; word NOT EVALUABLE
def openSplit_can : Nat := 495
theorem open_word_can : decide (openSplit_can ≥ 35000) = false := by decide
-- halo class max |A_U - A_B| = 0.002868; word NOT EVALUABLE
def haloSplit_can : Nat := 2868
theorem halo_word_can : decide (haloSplit_can ≥ 35000) = false := by decide
-- sign: A_U - A_N at r_t 10 pc = -0.000252; word NOT EVALUABLE
theorem sign_can : decide ((-252 : Int) > 0) = false := by decide
-- stage 2 open class chi2 N/U/B = 65.026/65.103/65.014; word NOT EVALUABLE (NEITHER DESCRIBES THE DATA)
theorem neither_can : decide (65026 > 9488 ∧ 65103 > 9488 ∧ 65014 > 9488) = true := by decide
-- alt: open class max |A_U - A_B| = 0.000638; word NOT EVALUABLE
def openSplit_alt : Nat := 638
theorem open_word_alt : decide (openSplit_alt ≥ 35000) = false := by decide
-- halo class max |A_U - A_B| = 0.003787; word NOT EVALUABLE
def haloSplit_alt : Nat := 3787
theorem halo_word_alt : decide (haloSplit_alt ≥ 35000) = false := by decide
-- sign: A_U - A_N at r_t 10 pc = -0.000350; word NOT EVALUABLE
theorem sign_alt : decide ((-350 : Int) > 0) = false := by decide
-- stage 2 open class chi2 N/U/B = 65.034/65.141/65.022; word NOT EVALUABLE (NEITHER DESCRIBES THE DATA)
theorem neither_alt : decide (65034 > 9488 ∧ 65141 > 9488 ∧ 65022 > 9488) = true := by decide
end TTA1
