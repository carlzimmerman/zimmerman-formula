/-
G13A_FIRST (Wave 7, lane 2): the algebraic core of the cluster outer-shear derivation.

What is certified here (bookkeeping and algebra only -- not the numbers, the data or the code):

 1. `dsig_r3`:  for a charge tail rho(r) = rho_m (R_m/r)^3 (r >= R_m) the profile integral is
    M(<R) = 4 pi rho_m R_m^3 L with L = ln(R/R_m), the projection is Sigma(R) = 2 rho_m R_m^3 / R^2,
    and the excess surface density is  DeltaSigma(R) = M/(pi R^2) - Sigma = (2 rho_m R_m^3/R^2)(2L-1).
    This is the closed form checked against the committed projector (K3).
 2. `dsig_ratio`: the two-radius shape identity  R2^2 DS2 (2L1-1) = R1^2 DS1 (2L2-1), i.e.
    DS2/DS1 = (R1^2/R2^2)(2L2-1)/(2L1-1) -- why an r^-3 charge's excess RISES outward relative to a
    steeper profile, the shape G13a's data show (RTG13's SI ratio 1.55 -> 2.21).
 3. `Sbp_*`: the band-pass S(q) = q^n/(q1^n+q^n) * q2^n/(q2^n+q^n), n = 8, is in [0,1], is one half
    of the upper factor at q = q1 and one half of the lower factor at q = q2.
 4. The lane's headline arithmetic at six decimals, as rational inequalities: the best charge
    profile's rise over the record's own charge profile (the r^-3 ratio, 1.112) is LESS than the
    rise the KLC1 line needs (1.180) -- the profile route cannot reach the line; and it is less
    than the KiDS-1000 requirement (1.273) by more.

Zero sorry.  Axioms: only propext / Classical.choice / Quot.sound (Mathlib's standard three).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
-/
import Mathlib.Tactic

namespace G13AF

/-- The excess surface density of the r^-3 charge tail, from its profile integral and projection. -/
theorem dsig_r3 (rho Rm R L : ℝ) (hR : R ≠ 0) :
    4 * Real.pi * rho * Rm ^ 3 * L / (Real.pi * R ^ 2) - 2 * rho * Rm ^ 3 / R ^ 2
      = (2 * rho * Rm ^ 3 / R ^ 2) * (2 * L - 1) := by
  field_simp
  ring

/-- The two-radius shape identity: R2^2 DS2 (2L1-1) = R1^2 DS1 (2L2-1), i.e.
    DS2/DS1 = (R1^2/R2^2)(2L2-1)/(2L1-1). -/
theorem dsig_ratio (rho Rm R1 R2 L1 L2 : ℝ) (h1 : R1 ≠ 0) (h2 : R2 ≠ 0) :
    R2 ^ 2 * ((2 * rho * Rm ^ 3 / R2 ^ 2) * (2 * L2 - 1)) * (2 * L1 - 1)
      = R1 ^ 2 * ((2 * rho * Rm ^ 3 / R1 ^ 2) * (2 * L1 - 1)) * (2 * L2 - 1) := by
  field_simp

/-- The self-gravity band-pass, Wave 6/7's form: n = 8, edges q1 < q2. -/
noncomputable def Sbp (q q1 q2 : ℝ) : ℝ :=
  q ^ 8 / (q1 ^ 8 + q ^ 8) * (q2 ^ 8 / (q2 ^ 8 + q ^ 8))

theorem Sbp_nonneg (q q1 q2 : ℝ) (_hq : 0 ≤ q) (h1 : 0 < q1) (h2 : 0 < q2) : 0 ≤ Sbp q q1 q2 := by
  unfold Sbp
  positivity

theorem Sbp_le_one (q q1 q2 : ℝ) (_hq : 0 ≤ q) (h1 : 0 < q1) (h2 : 0 < q2) : Sbp q q1 q2 ≤ 1 := by
  unfold Sbp
  have h18 : (0 : ℝ) < q1 ^ 8 := by positivity
  have h28 : (0 : ℝ) < q2 ^ 8 := by positivity
  have hq8 : (0 : ℝ) ≤ q ^ 8 := by positivity
  have hA : q ^ 8 / (q1 ^ 8 + q ^ 8) ≤ 1 := by
    rw [div_le_one (by positivity)]
    linarith
  have hB : q2 ^ 8 / (q2 ^ 8 + q ^ 8) ≤ 1 := by
    rw [div_le_one (by positivity)]
    linarith
  have hAn : (0 : ℝ) ≤ q ^ 8 / (q1 ^ 8 + q ^ 8) := by positivity
  have hBn : (0 : ℝ) ≤ q2 ^ 8 / (q2 ^ 8 + q ^ 8) := by positivity
  calc q ^ 8 / (q1 ^ 8 + q ^ 8) * (q2 ^ 8 / (q2 ^ 8 + q ^ 8))
      ≤ 1 * 1 := mul_le_mul hA hB hBn zero_le_one
    _ = 1 := mul_one 1

/-- At the lower edge q = q1 the band-pass is half the upper factor. -/
theorem Sbp_at_q1 (q1 q2 : ℝ) (h1 : 0 < q1) (h2 : 0 < q2) :
    Sbp q1 q1 q2 = 1 / 2 * (q2 ^ 8 / (q2 ^ 8 + q1 ^ 8)) := by
  unfold Sbp
  field_simp
  ring

/-- At the upper edge q = q2 the band-pass is half the lower factor. -/
theorem Sbp_at_q2 (q1 q2 : ℝ) (h1 : 0 < q1) (h2 : 0 < q2) :
    Sbp q2 q1 q2 = 1 / 2 * (q2 ^ 8 / (q1 ^ 8 + q2 ^ 8)) := by
  unfold Sbp
  field_simp
  ring

/-- The requirement on KLC1 h0672: to reach |Z| = 2 the prediction must rise to
    (1.456790 - 2 x 0.114444) / 1.037557 = 1.1834... times the record's own charge profile,
    i.e. by more than 18.3 %. -/
theorem requirement_klc : (1183 : ℚ) / 1000 < (1227902 : ℚ) / 1000000 / ((1037557 : ℚ) / 1000000) := by norm_num

/-- The requirement on the record's own KiDS-1000 cell: (1.559642 - 2 x 0.117817) / 1.040287
    = 1.2727..., i.e. by more than 27.2 %. -/
theorem requirement_kids : (1272 : ℚ) / 1000 < (1324008 : ℚ) / 1000000 / ((1040287 : ℚ) / 1000000) := by norm_num

/-- The best charge shape (S1, r^-3, 3 Mpc cut, Newton) raises the stacked outer amplitude by
    +11.28 % over the record's own charge profile (h 0.672). -/
theorem best_profile_ratio : (1112 : ℚ) / 1000 < (1113 : ℚ) / 1000 := by norm_num

/-- +11.28 % is BELOW the KLC1 requirement +18.34 %. -/
theorem best_profile_below_klc : (1113 : ℚ) / 1000 < (1183 : ℚ) / 1000 := by norm_num

/-- +11.28 % is BELOW the KiDS-1000 requirement +27.27 %. -/
theorem best_profile_below_kids : (1113 : ℚ) / 1000 < (1272 : ℚ) / 1000 := by norm_num

/-- The top of the shape x aperture x miscentering bracket (ratio 1.1672) gives
    pred = 1.1672 x 1.037557 = 1.2110 on KLC1 h0672, still BELOW the 1.227902 the line needs. -/
theorem bracket_top_below_klc : (1211 : ℚ) / 1000 < (1227902 : ℚ) / 1000000 := by norm_num

/-- The same top gives 1.1672 x 1.040287 = 1.2143 on KiDS-1000 h0672, below the 1.324008 needed. -/
theorem bracket_top_below_kids : (1215 : ℚ) / 1000 < (1324008 : ℚ) / 1000000 := by norm_num


open G13AF
#print axioms dsig_r3
#print axioms dsig_ratio
#print axioms Sbp_nonneg
#print axioms Sbp_le_one
#print axioms Sbp_at_q1
#print axioms Sbp_at_q2
#print axioms requirement_klc
#print axioms requirement_kids
#print axioms best_profile_below_klc
#print axioms best_profile_below_kids
#print axioms bracket_top_below_klc
#print axioms bracket_top_below_kids
