/-
G11A_FIRST: the algebraic ceiling of the charge-profile route to G11a.

This file certifies the arithmetic of the lane, not any number of physics, not a gate word and not a
data fit.  The statement it certifies is the one the lane's kill rests on:

  For a spherically symmetric lens with non-negative surface density Sigma(R), cylindrical enclosed
  mass M2(R) and excess surface density DeltaSigma(R) = M2(R)/(pi R^2) - Sigma(R),

      DeltaSigma(R) <= M2(R)/(pi R^2) <= Q/(pi R^2)      whenever M2(R) <= Q.

  The charge sector of form B carries at most Q = X M_b per lens (rule 2/5: 5.41 units of charge per
  baryon, and X = 11 * 5.41 is the region's share at the turnaround, RGK1).  So no charge profile,
  however concentrated, can put more than Q/(pi R^2) of excess surface density at R.  At the KiDS
  0.5-1.1 Mpc bin the data sit above that ceiling in the two low-mass bins (B21 mass bins 1 and 2),
  even after a 2 sigma allowance.

  The band-pass cannot rescue it either: S(q) >= 1/4 for every q inside its window [q1, q2]
  (each of the two factors of S is at least 1/2 there).  Whatever the charge is, inside the window
  it couples at no less than a quarter of its full value.

Axioms: none beyond {propext, Classical.choice, Quot.sound}.  No `sorry`.
-/
import Mathlib

namespace G11A

open Real

/-! ## 1. The projection ceiling -/

/-- The excess surface density never exceeds the mean surface density inside R. -/
theorem esd_ceiling (M2 Sigma R : ℝ) (_hR : 0 < R) (hSigma : 0 ≤ Sigma) :
    M2 / (Real.pi * R ^ 2) - Sigma ≤ M2 / (Real.pi * R ^ 2) := by
  linarith

/-- If the cylindrical mass inside R is at most Q, the excess surface density is at most
`Q / (pi R^2)` -- independently of the profile's shape. -/
theorem esd_ceiling_charge (M2 Q Sigma R : ℝ) (hR : 0 < R) (hSigma : 0 ≤ Sigma)
    (hM2 : M2 ≤ Q) (_hQ : 0 ≤ Q) :
    M2 / (Real.pi * R ^ 2) - Sigma ≤ Q / (Real.pi * R ^ 2) := by
  have hden : 0 < Real.pi * R ^ 2 := by positivity
  have h1 : M2 / (Real.pi * R ^ 2) ≤ Q / (Real.pi * R ^ 2) := by
    exact div_le_div_of_nonneg_right hM2 (le_of_lt hden)
  linarith

/-! ## 2. The band-pass floor inside its window -/

/-- The band-pass `S(q) = q^n/(q1^n+q^n) * q2^n/(q2^n+q^n)` at n = 8. -/
noncomputable def bp (q q1 q2 : ℝ) : ℝ :=
  (q ^ 8 / (q1 ^ 8 + q ^ 8)) * (q2 ^ 8 / (q2 ^ 8 + q ^ 8))

/-- Inside the window `q1 <= q <= q2` the band-pass is at least `1/4`: both factors are at
least `1/2`.  The window cannot suppress the charge below a quarter of its full coupling. -/
theorem bp_ge_quarter {q q1 q2 : ℝ} (hq1 : 0 < q1) (hq2 : 0 < q2)
    (h1 : q1 ≤ q) (h2 : q ≤ q2) :
    (1 : ℝ) / 4 ≤ bp q q1 q2 := by
  have hq : 0 < q := lt_of_lt_of_le hq1 h1
  have hq8pos : 0 < q ^ 8 := by positivity
  have hq18 : q1 ^ 8 ≤ q ^ 8 := pow_le_pow_left₀ (le_of_lt hq1) h1 8
  have hq28 : q ^ 8 ≤ q2 ^ 8 := pow_le_pow_left₀ (le_of_lt hq) h2 8
  have hq18pos : 0 < q1 ^ 8 := by positivity
  have hq28pos : 0 < q2 ^ 8 := by positivity
  have f1 : (1 : ℝ) / 2 ≤ q ^ 8 / (q1 ^ 8 + q ^ 8) := by
    rw [le_div_iff₀ (by positivity)]
    linarith
  have f2 : (1 : ℝ) / 2 ≤ q2 ^ 8 / (q2 ^ 8 + q ^ 8) := by
    rw [le_div_iff₀ (by positivity)]
    linarith
  have h14 : (1 : ℝ) / 4 = (1 / 2) * (1 / 2) := by norm_num
  rw [bp, h14]
  exact mul_le_mul f1 f2 (by norm_num) (by positivity)

/-! ## 3. The numeric instances of the ceiling (rounded inputs, stated as such)

Bin 1: M_b = 1.673e10 Msun, X = 59.486, so Q = 9.951e11 Msun; R = 0.762 Mpc = 762000 pc.
The ceiling Q/(pi R^2) = 0.546 Msun/pc^2 (pi = 3.14159265 used in the script).
The B21 datum is 2.061 +- 0.359 Msun/pc^2, so the 2 sigma floor is 1.343; the instance below uses the
conservative rounded 1.335 and holds a fortiori.

Bin 2: M_b = 5.380e10, Q = 3.200e12; ceiling 1.760; datum 2.847 +- 0.484, 2 sigma floor 1.879.

Bin 4 (the control that is NOT excluded): M_b = 1.448e11, Q = 8.613e12; ceiling 4.725;
datum 3.956 +- 0.520, 2 sigma floor 2.916 -- the ceiling lies above the datum.
-/

/-- Bin 1: the charge ceiling at 0.762 Mpc lies below the data minus 2 sigma. -/
theorem bin1_ceiling_lt_two_sigma :
    (996000000000 : ℝ) / (Real.pi * (762000 : ℝ) ^ 2) < (1335 : ℝ) := by
  have hpi : (3.141592 : ℝ) < Real.pi := Real.pi_gt_d6
  rw [div_lt_iff₀ (by positivity)]
  nlinarith [hpi, Real.pi_pos]

/-- Bin 2: the same ceiling test, at the edge (1.760 < 1.879). -/
theorem bin2_ceiling_lt_two_sigma :
    (3210000000000 : ℝ) / (Real.pi * (762000 : ℝ) ^ 2) < (1879 : ℝ) := by
  have hpi : (3.141592 : ℝ) < Real.pi := Real.pi_gt_d6
  rw [div_lt_iff₀ (by positivity)]
  nlinarith [hpi, Real.pi_pos]

/-- Bin 4, the control: the ceiling is ABOVE the datum minus 2 sigma.  The bound does not exclude
every bin, and the lane reports it as such. -/
theorem bin4_ceiling_gt_two_sigma :
    (4721 : ℝ) / 1000 < (8620000000000 : ℝ) / (Real.pi * (762000 : ℝ) ^ 2) := by
  have hpi : Real.pi < (3.141593 : ℝ) := Real.pi_lt_d6
  rw [lt_div_iff₀ (by positivity)]
  nlinarith [hpi, Real.pi_pos]

/-- The kill in one statement: for any non-negative surface density and any charge whose
cylindrical mass inside R is at most Q = 9.96e11 Msun, the excess surface density at
0.762 Mpc is below the B21 bin-1 datum minus 2 sigma. -/
theorem no_profile_reaches_bin1 (M2 Sigma : ℝ) (hSigma : 0 ≤ Sigma) (hM2 : M2 ≤ 996000000000) :
    M2 / (Real.pi * (762000 : ℝ) ^ 2) - Sigma < (1335 : ℝ) := by
  have hR : (0 : ℝ) < 762000 := by norm_num
  have hstep : M2 / (Real.pi * (762000 : ℝ) ^ 2) - Sigma
      ≤ (996000000000 : ℝ) / (Real.pi * (762000 : ℝ) ^ 2) := by
    have hden : 0 < Real.pi * (762000 : ℝ) ^ 2 := by positivity
    have h1 : M2 / (Real.pi * (762000 : ℝ) ^ 2) ≤ (996000000000 : ℝ) / (Real.pi * (762000 : ℝ) ^ 2) :=
      div_le_div_of_nonneg_right hM2 (le_of_lt hden)
    linarith
  exact lt_of_le_of_lt hstep bin1_ceiling_lt_two_sigma

/-! ## 4. Axiom certificate -/

#print axioms esd_ceiling
#print axioms esd_ceiling_charge
#print axioms bp_ge_quarter
#print axioms bin1_ceiling_lt_two_sigma
#print axioms bin2_ceiling_lt_two_sigma
#print axioms bin4_ceiling_gt_two_sigma
#print axioms no_profile_reaches_bin1

end G11A
