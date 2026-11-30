/-
REB1_MUTATE: false variants of REB1.lean's statements (the Lean twin). Each theorem must fail to compile: an error
inside each. kappa = 1/2 FITTED; adopts nothing.
-/
import Mathlib

namespace REB1_MUTATE

-- the membership variants nested the wrong way (F ⊆ S)
theorem memb_nested_wrong (a b : Bool) : (a || b) = true → (a && b) = true := by
  intro h; simp_all

-- s_boost above s_model although the form's baryon mass is below the stars' (x < 1)
theorem s_monotone_wrong (s0 x : ℝ) (hs : 0 < s0) (hx0 : 0 < x) (hx : x < 1) : s0 ≤ s0 * x ^ ((1 : ℝ) / 3) := by
  have h1 : (1 : ℝ) ≤ x ^ ((1 : ℝ) / 3) := Real.one_le_rpow (by linarith) (by norm_num)
  nlinarith

-- EUC21's membership-P B30 prediction read as having power (it does not)
theorem margins_partC_wrong (s : ℝ) (hs1 : 1.4710 ≤ s) (hs2 : s ≤ 1.4711) : 3 * s ≤ 2.4773 := by
  linarith

-- ESZ1's membership-P B100 read as EXCLUDED (it is ALLOWED)
theorem margins_allowed_wrong (m s : ℝ) (hm1 : 3.8250 ≤ m) (hs1 : 1.4710 ≤ s) : m + 2 * s < 4.7236 := by
  linarith

-- EXR2's adopted alt Z = 0 prediction read as below measured + 2 sigma
theorem margins_xray_wrong (m s : ℝ) (h3 : 2.4840 ≤ m) (h4 : 2.2300 ≤ s) : 20.69 ≤ m + 2 * s := by
  linarith

-- RGE1's G8 lower factor claimed above the B100 ratio
theorem margins_g8_wrong : (0.817 : ℝ) < 1 - 2 * (0.083 : ℝ) → False := by
  norm_num

end REB1_MUTATE
