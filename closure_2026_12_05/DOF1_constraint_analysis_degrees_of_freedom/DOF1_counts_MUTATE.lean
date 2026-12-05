/-
DOF1: counting arithmetic and sign lemmas of the form B constraint analysis (criteria cc33dcff9c).
Lean certifies only the arithmetic and the algebraic sign steps; the constraint lists, ranks and matrices are the
sympy outputs (dof1_linear.out, dof1_r3.out, dof1_formc.out) and enter here as hypotheses or as numbers.
Information only; adopts nothing.  kappa = 1/2 and 5.41 FITTED.
-/
import Mathlib

namespace DOF1_MUTATE

/-- Degrees of freedom from a Dirac count on a real cos/sin-doubled Fourier mode:
phase space 2n (n doubled fields), m independent constraints of which fc first class; result halved for the doubling. -/
def dof (n m fc : ℕ) : ℚ := ((2 * n : ℚ) - m - fc) / 2 / 2

/-- KA1 GR: 10 fields (doubled 20), 16 constraints, 16 first class -> 2. -/
theorem ka1_gr : dof 20 16 16 = 2 := by norm_num [dof]

/-- KA2 GR + scalar: 22, 16, 16 -> 3. -/
theorem ka2_gr_scalar : dof 22 16 16 = 3 := by norm_num [dof]

/-- KA3 khronometric: 20 doubled fields, 16 constraints, 12 first class -> 3. -/
theorem ka3_khronometric : dof 20 16 12 = 3 := by norm_num [dof]

/-- KA4 projectable (no lapse perturbation): 18, 12, 12 -> 3. -/
theorem ka4_projectable : dof 18 12 12 = 3 := by norm_num [dof]

/-- Form B, cases (a)-(c) on Minkowski, both writings and both sides of the switch: 15 fields (doubled 30),
36 constraints, 12 first class (24 second class) -> 3. -/
theorem formB_count : dof 30 36 12 = 2 := by norm_num [dof]

/-- TW1 (eta (d_t P)^2): 30, 28, 12 -> 5. -/
theorem tw1_eta : dof 30 28 12 = 5 := by norm_num [dof]

/-- TW3, lambda dropped, form U: 14 fields (doubled 28), 28 constraints, 12 FC -> 4. -/
theorem tw3_formU : dof 28 28 12 = 3 := by norm_num [dof]

/-- TW3, lambda dropped, form S at F'' = 0: 28, 32, 12 -> 3 (count holds, constraint list changes: 36 -> 32). -/
theorem tw3_formS_soft : dof 28 32 12 = 3 := by norm_num [dof]

/-- TW3, lambda dropped, form S at F'' > 0: 28, 28, 12 -> 4. -/
theorem tw3_formS_stiff : dof 28 28 12 = 4 := by norm_num [dof]

/-- The multiplier (Schur) symbol of the (N, P) block: S = a + kappa^2 q + w q' with a = mu^2/(K N0^3) >= 0,
q = k.M^-1.k > 0 for k != 0, q' >= 0 (M positive definite), w = (K W')^2 >= 0, and kappa = 1 + gamma F' >= 1 (F' >= 0
for the blend).  Then S > 0: the second-class block is invertible at every k != 0. -/
theorem schur_pos (a q q' w γ Fp : ℝ) (ha : 0 ≤ a) (hq : 0 < q) (hq' : 0 ≤ q') (hw : 0 ≤ w) (hγ : 0 ≤ γ)
    (hF : 0 ≤ Fp) : 0 < a + (1 + γ * Fp) ^ 2 * q + w * q' := by
  have h1 : 1 ≤ 1 + γ * Fp := by nlinarith [mul_nonneg hγ hF]
  have h2 : 0 < (1 + γ * Fp) ^ 2 * q := by positivity
  nlinarith [mul_nonneg hw hq']

/-- Dust sector (decoupled): omega^2 = Qbar mu^2 (Qbar - 1) k^2 / (Qbar^2 mu^2 + k^2) is negative for 0 < Qbar < 1
(negative charge): a gradient instability. -/
theorem dust_unstable_below_one (Q μ k : ℝ) (hQ0 : 0 < Q) (hQ1 : Q < 1) (hμ : 0 < μ) (hk : 0 < k) :
    Q * μ ^ 2 * (Q - 1) * k ^ 2 / (Q ^ 2 * μ ^ 2 + k ^ 2) < 0 := by
  apply div_neg_of_neg_of_pos
  · have : Q * μ ^ 2 * k ^ 2 > 0 := by positivity
    nlinarith
  · positivity

/-- TW2 (mu^2 -> -mu^2): the dust kinetic coefficient -mu^2/K + k^2/(K Qbar^2) is negative for k < mu Qbar (ghost). -/
theorem tw2_ghost (K μ k Q : ℝ) (hK : 0 < K) (hQ : 0 < Q) (hk : 0 ≤ k) (hlt : μ * Q < k) :
    -μ ^ 2 / K + k ^ 2 / (K * Q ^ 2) < 0 := by
  have hQ2 : 0 < Q ^ 2 := by positivity
  have hkq : k ^ 2 < μ ^ 2 * Q ^ 2 := by nlinarith
  have : k ^ 2 / (K * Q ^ 2) < μ ^ 2 / K := by
    rw [div_lt_div_iff₀ (by positivity) hK]
    nlinarith
  have hn : -μ ^ 2 / K = -(μ ^ 2 / K) := neg_div K (μ ^ 2)
  linarith

/-- Form C v0, FRW threshold with a_b = a0/100: rho*/rho_crit = (2/3)((1+X)/10)^2 at X = 541/100. -/
theorem formC_rhostar : (2 / 3 : ℚ) * ((1 + 541 / 100) / 10) ^ 2 = 410881 / 1000000 := by norm_num

/-- Form C v0: the coefficient 1/K - rho U''(0) of |dA|^2 is negative exactly when K rho U''(0) > 1. -/
theorem formC_sign (K r : ℝ) (hK : 0 < K) : 1 / K - r < 0 ↔ 1 < K * r := by
  constructor
  · intro h
    have : 1 / K < r := by linarith
    rwa [div_lt_iff₀ hK, mul_comm] at this
  · intro h
    have : 1 / K < r := by rwa [div_lt_iff₀ hK, mul_comm]
    linarith

end DOF1_MUTATE
