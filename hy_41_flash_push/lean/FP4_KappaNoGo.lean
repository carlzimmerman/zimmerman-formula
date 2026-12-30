-- FP4_KappaNoGo.lean : kappa = 1/2 from the horizon-length principle, plus the
-- certified no-go showing that the horizon it names is NOT a Schwarzschild-de Sitter
-- horizon of any nonnegative mass (so P3 is a genuine NEW law, not a GR theorem).
import FP1_Principles
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

namespace FirstPrinciples

/-- MAIN THEOREM 7 (kappa from a length, no target constant in P3):
    `HorizonLengthPrinciple` implies `kappa = 1/2` exactly. -/
theorem kappa_of_horizon_length {c G rhoLambda r_s a0 : ℝ}
    (h : HorizonLengthPrinciple c G rhoLambda r_s a0) :
    kappaOf c G rhoLambda a0 = 1 / 2 := by
  rcases h with ⟨hc, hG, hrho, hrs, ha0, hcurv⟩
  have hGrho : 0 < G * rhoLambda := mul_pos hG hrho
  have hsqr : 0 < Real.sqrt (G * rhoLambda) := Real.sqrt_pos.2 hGrho
  have hc2 : c ^ 2 ≠ 0 := by positivity
  have hGrho_ne : G * rhoLambda ≠ 0 := ne_of_gt hGrho
  have hrs_ne : r_s ≠ 0 := ne_of_gt hrs
  have hrs2_eq : r_s ^ 2 = c ^ 2 / (G * rhoLambda) := by
    field_simp [hrs_ne, hc2] at hcurv
    field_simp [hGrho_ne]
    linarith
  have hrseq : r_s = c / Real.sqrt (G * rhoLambda) := by
    have hqpos : 0 < c / Real.sqrt (G * rhoLambda) := div_pos hc hsqr
    have hq2 : (c / Real.sqrt (G * rhoLambda)) ^ 2 = c ^ 2 / (G * rhoLambda) := by
      field_simp [ne_of_gt hsqr]
      rw [Real.sq_sqrt (le_of_lt hGrho)]
    have hsq : r_s ^ 2 = (c / Real.sqrt (G * rhoLambda)) ^ 2 := by linarith
    nlinarith [sq_nonneg (r_s - c / Real.sqrt (G * rhoLambda)),
               sq_nonneg (r_s + c / Real.sqrt (G * rhoLambda))]
  have ha0_final : a0 = c * Real.sqrt (G * rhoLambda) / 2 := by
    rw [ha0, hrseq]
    field_simp [ne_of_gt hsqr]
  unfold kappaOf
  rw [ha0_final]
  field_simp [ne_of_gt hc, ne_of_gt hsqr]

/-- The cosmological constant implied by the vacuum density: `Lambda = 8 pi G rho / c^2`. -/
noncomputable def lambdaOf (c G rhoLambda : ℝ) : ℝ :=
  8 * Real.pi * G * rhoLambda / c ^ 2

/-- MAIN THEOREM 8 (SdS no-go, exact): with `Lambda = 8 pi G rhoLambda / c^2`,
    the dimensionless radius `x = r_s sqrt(Lambda)` of P3's horizon equals
    `sqrt (8 pi) > sqrt 3`, whereas the Kottler (Schwarzschild-de Sitter) equation
    `x^3/3 - x + 2 M sqrt(Lambda) = 0` with `M >= 0` forces `x <= sqrt 3`.
    Hence no SdS black-hole horizon of nonnegative mass can sit at the radius
    fixed by P3: P3 is an independent postulate, not a consequence of GR. -/
theorem sds_no_horizon_at_r_s {c G rhoLambda r_s a0 M : ℝ}
    (h : HorizonLengthPrinciple c G rhoLambda r_s a0) (hM : 0 ≤ M) :
    let Lambda := lambdaOf c G rhoLambda
    let x := r_s * Real.sqrt Lambda
    x ^ 3 / 3 - x + 2 * M * Real.sqrt Lambda ≠ 0 := by
  rcases h with ⟨hc, hG, hrho, hrs, ha0, hcurv⟩
  dsimp only
  set Lambda := lambdaOf c G rhoLambda
  set x := r_s * Real.sqrt Lambda
  have hGrho : 0 < G * rhoLambda := mul_pos hG hrho
  have hc2 : c ^ 2 ≠ 0 := by positivity
  have hLam_def : Lambda = 8 * Real.pi * G * rhoLambda / c ^ 2 := by
    dsimp [Lambda, lambdaOf]
  have hLam_pos : 0 < Lambda := by
    rw [hLam_def]
    positivity
  have hsqrtLam : 0 < Real.sqrt Lambda := Real.sqrt_pos.2 hLam_pos
  have hx2 : x ^ 2 = 8 * Real.pi := by
    have hcurv' : 1 / r_s ^ 2 = G * rhoLambda / c ^ 2 := hcurv
    have hrs_ne : r_s ≠ 0 := ne_of_gt hrs
    have hrs2 : r_s ^ 2 = c ^ 2 / (G * rhoLambda) := by
      field_simp [hrs_ne, hc2] at hcurv'
      field_simp [ne_of_gt hGrho]
      linarith
    have hLam_sqrt2 : (Real.sqrt Lambda) ^ 2 = Lambda := Real.sq_sqrt (le_of_lt hLam_pos)
    dsimp [x]
    rw [mul_pow, hLam_sqrt2, hLam_def]
    field_simp [hc2, ne_of_gt hGrho, hrs_ne] at hrs2 ⊢
    nlinarith [Real.pi_pos]
  have hx_gt : Real.sqrt 3 < x := by
    have hxpos : 0 < x := mul_pos hrs hsqrtLam
    have hpi_gt : 3 < Real.pi := Real.pi_gt_three
    have hsq_gt : 3 < x ^ 2 := by nlinarith
    have hsqrt3_sq : (Real.sqrt 3) ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    nlinarith [sq_nonneg (x - Real.sqrt 3), sq_nonneg (x + Real.sqrt 3),
               Real.sqrt_nonneg 3]
  intro hkottler
  have hxpos : 0 < x := mul_pos hrs hsqrtLam
  have hbarrier : 0 < x ^ 3 / 3 - x := by
    have hx2_gt : 3 < x ^ 2 := by
      rw [hx2]
      nlinarith [Real.pi_gt_three]
    have hident : x ^ 3 / 3 - x = x * (x ^ 2 - 3) / 3 := by ring
    rw [hident]
    exact div_pos (mul_pos hxpos (by linarith)) (by norm_num)
  have hMterm : 0 ≤ 2 * M * Real.sqrt Lambda := by positivity
  nlinarith

end FirstPrinciples

#print axioms FirstPrinciples.kappa_of_horizon_length
#print axioms FirstPrinciples.sds_no_horizon_at_r_s
