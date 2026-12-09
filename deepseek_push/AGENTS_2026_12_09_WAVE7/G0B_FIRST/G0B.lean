/-
G0B_FIRST: the one-object U(1) modulus --- the conservation identity, the third-caustic
boundary condition, and the flat direction that leaves the charge unfixed.

This file certifies the ALGEBRA of the lane.  It does not certify any number, any label, or any
data comparison.  Every theorem is a real statement about the model of
`deepseek_push/AGENTS_2026_12_09_WAVE7/G0B_FIRST/REPORT.md`:

  Psi = (sigma/sqrt2) exp(i theta),   J^mu = sigma^2 d^mu theta = |q| u^mu,
  X = (d theta)^2,   J^2 = sigma^4 X,   u^2 = -1.

  (1) the null-caustic boundary condition: X = 0 <=> J^2 = 0, and the flux J^mu d_mu theta
      through a level set of theta is sigma^2 X, hence zero on the caustic;
  (2) the ratio of two conserved a^-3 currents is constant and blind to a common rescaling;
  (3) the flat direction: with V = mu^2 sigma^2/2 the modulus-sector equations are homogeneous
      under sigma -> lambda sigma (degree 1 in sigma, degree 2 in the charge), so the charge
      density scales by lambda^2 and any positive share is reachable --- no equation selects one;
  (4) the quartic dichotomy: a quartic V = mu^2 s^2/2 + beta s^4/4 with beta != 0 that fixes a
      nonzero amplitude has m_r^2 = -3 mu^2 and c_s^2 = -3; a quartic that preserves the scaling
      has beta = 0;
  (5) the CJ1 line: c_s^2 = 3 b s^2/(3 b s^2 + 4 mu^2) <= 1e-6 forces 2999997 * (beta s^2) <= 4 mu^2;
  (6) the discrete conservation identity: interior changes sum to the boundary flux, so a closed
      chain (no flux through the caustic) conserves its charge.

Axioms: none beyond {propext, Classical.choice, Quot.sound}.  No `sorry`.  No number from data.
kappa = 1/2 FITTED; 5.41 FITTED.  Adopts nothing; changes no gate word.
-/
import Mathlib

open scoped BigOperators

namespace G0B

/-! ## 1. The current, the null condition, and the flux through the caustic -/

/-- `J^2 = sigma^4 X` in a local orthonormal frame `g = diag(-1, +1)`, with
`J^t = -sigma^2 theta_t`, `J^r = sigma^2 theta_r` and `X = -theta_t^2 + theta_r^2`. -/
theorem j_sq (s ut ur : ℝ) :
    -(s ^ 2 * (-ut)) ^ 2 + (s ^ 2 * ur) ^ 2 = s ^ 4 * (-(ut ^ 2) + ur ^ 2) := by
  ring

/-- The clock is null (`X = 0`) exactly where the charge current is null (`J^2 = 0`),
for a nonzero modulus amplitude.  This is the caustic's defining identity. -/
theorem null_iff (s ut ur : ℝ) (hs : s ≠ 0) :
    (-(ut ^ 2) + ur ^ 2 = 0) ↔ (-(s ^ 2 * (-ut)) ^ 2 + (s ^ 2 * ur) ^ 2 = 0) := by
  rw [j_sq]
  constructor
  · intro h
    rw [h, mul_zero]
  · intro h
    exact (mul_eq_zero.mp h).resolve_left (pow_ne_zero 4 hs)

/-- The charge flux through a level set of `theta` (normal `d_mu theta`) is `sigma^2 X`. -/
theorem flux_eq (s ut ur : ℝ) :
    (-(s ^ 2 * ut)) * ut + (s ^ 2 * ur) * ur = s ^ 2 * (-(ut ^ 2) + ur ^ 2) := by
  ring

/-- **The third-caustic boundary condition.**  Where the clock's `u^mu` is null, the charge
current is null and no charge crosses the caustic: `J^2 = 0` and `J^mu d_mu theta = 0`.
The interior charge is therefore frozen at its value at the crossing. -/
theorem caustic_bc (s ut ur : ℝ) (hs : s ≠ 0) (h : -(ut ^ 2) + ur ^ 2 = 0) :
    (-(s ^ 2 * (-ut)) ^ 2 + (s ^ 2 * ur) ^ 2 = 0) ∧
      ((-(s ^ 2 * ut)) * ut + (s ^ 2 * ur) * ur = 0) := by
  constructor
  · exact (null_iff s ut ur hs).mp h
  · rw [flux_eq, h, mul_zero]

/-! ## 2. Two conserved currents: the ratio is constant and blind to a rescaling -/

/-- For two currents that both redshift as `a^-3`, the charge-per-baryon ratio is `a`-independent. -/
theorem ratio_const (Cc Cb a : ℝ) (ha : a ≠ 0) (hb : Cb ≠ 0) :
    (Cc / a ^ 3) / (Cb / a ^ 3) = Cc / Cb := by
  field_simp

/-- A common rescaling of both charges leaves the ratio unchanged: the share is not fixed by
the conservation laws, only measured by them. -/
theorem ratio_common_scale (L Cc Cb : ℝ) (hL : L ≠ 0) (hb : Cb ≠ 0) :
    L * Cc / (L * Cb) = Cc / Cb := by
  field_simp

/-! ## 3. The flat direction: `sigma -> lambda sigma` at fixed `theta` -/

/-- The modulus equation `sigma'' + 3 H sigma' - sigma w^2 + mu^2 sigma = 0` is homogeneous of
degree one in `sigma`. -/
theorem eom_homogeneous (lam s sdot sddot w H mu : ℝ) :
    lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s)
      = lam * (sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s) := by
  ring

/-- Hence a solution scaled by `lambda` is a solution of the same equation. -/
theorem eom_scale (lam s sdot sddot w H mu : ℝ)
    (h : sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s = 0) :
    lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s) = 0 := by
  rw [eom_homogeneous, h, mul_zero]

/-- The charge density `s^2 w` scales by `lambda^2` under the same rescaling. -/
theorem charge_scales (lam s w : ℝ) : (lam * s) ^ 2 * w = lam ^ 2 * (s ^ 2 * w) := by
  ring

/-- The phase equation (charge conservation), homogeneous of degree two in `sigma`. -/
theorem theta_eom_scale (lam s D : ℝ) (h : s ^ 2 * D = 0) : (lam * s) ^ 2 * D = 0 := by
  rw [charge_scales, h, mul_zero]

/-- **The charge is not fixed by the equations.**  The scaled pair solves the same system and
carries `lambda^2` times the charge: a one-parameter family of solutions, all with the same
metric and the same phase. -/
theorem charge_is_free (lam s sdot sddot w H mu : ℝ)
    (h : sddot + 3 * H * sdot - s * w ^ 2 + mu ^ 2 * s = 0) :
    (lam * sddot + 3 * H * (lam * sdot) - (lam * s) * w ^ 2 + mu ^ 2 * (lam * s) = 0) ∧
      ((lam * s) ^ 2 * w = lam ^ 2 * (s ^ 2 * w)) := by
  constructor
  · exact eom_scale lam s sdot sddot w H mu h
  · exact charge_scales lam s w

/-- **Any positive share is reachable.**  For any two positive charge densities there is a
`lambda` that connects them: the model can produce 5.41 for exactly one `lambda`, which is a
fit, not a prediction. -/
theorem any_charge_reachable (X0 X : ℝ) (h0 : 0 < X0) (hX : 0 < X) :
    ∃ lam : ℝ, lam ≠ 0 ∧ lam ^ 2 * X0 = X := by
  refine ⟨Real.sqrt (X / X0), ?_, ?_⟩
  · have : 0 < X / X0 := div_pos hX h0
    positivity
  · rw [Real.sq_sqrt (le_of_lt (div_pos hX h0))]
    field_simp

/-! ## 4. The quartic dichotomy -/

/-- A quartic `V = mu^2 s^2/2 + beta s^4/4` has `V'(s) = mu^2 s + beta s^3`.  A nonzero
stationary amplitude forces `beta s^2 = -mu^2`. -/
theorem quartic_stationary (mu beta s : ℝ) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) : beta * s ^ 2 = -(mu ^ 2) := by
  have h2 : s * (mu ^ 2 + beta * s ^ 2) = 0 := by
    have : s * (mu ^ 2 + beta * s ^ 2) = mu ^ 2 * s + beta * s ^ 3 := by ring
    rw [this]
    exact h
  have h3 : mu ^ 2 + beta * s ^ 2 = 0 := (mul_eq_zero.mp h2).resolve_left hs
  linarith

/-- At that amplitude the radial mass is `m_r^2 = V'' - mu^2 = 3 beta s^2 = -3 mu^2`. -/
theorem quartic_mr2 (mu beta s : ℝ) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) : 3 * (beta * s ^ 2) = -(3 * mu ^ 2) := by
  have h1 : beta * s ^ 2 = -(mu ^ 2) := quartic_stationary mu beta s hs h
  linarith

/-- **The fixed-amplitude quartic has `c_s^2 = -3`**: a gradient instability, not a sound speed.
With K1_CMB's `c_s^2 = m_r^2/(m_r^2 + 4 mu^2)` this is exact. -/
theorem quartic_cs2 (mu beta s : ℝ) (hmu : mu ≠ 0) (hs : s ≠ 0)
    (h : mu ^ 2 * s + beta * s ^ 3 = 0) :
    3 * (beta * s ^ 2) / (3 * (beta * s ^ 2) + 4 * mu ^ 2) = -3 := by
  have h1 : beta * s ^ 2 = -(mu ^ 2) := quartic_stationary mu beta s hs h
  rw [h1]
  have hden : 3 * -(mu ^ 2) + 4 * mu ^ 2 = mu ^ 2 := by ring
  rw [hden]
  field_simp

/-- A quartic term breaks the scaling symmetry: at the witness `(lambda, sigma) = (2, 1)` the
homogeneity `V'(lambda sigma) = lambda V'(sigma)` holds exactly when `beta = 0`. -/
theorem quartic_breaks_scaling (mu beta : ℝ) :
    (mu ^ 2 * 2 + beta * 2 ^ 3 = 2 * (mu ^ 2 * 1 + beta * 1 ^ 3)) ↔ beta = 0 := by
  constructor <;> intro h <;> nlinarith

/-- The free branch (`beta = 0`): `m_r^2 = 0` and `c_s^2 = 0`. -/
theorem free_branch (mu : ℝ) :
    (0 : ℝ) / (0 + 4 * mu ^ 2) = 0 ∧ (0 : ℝ) * mu ^ 2 = 0 := by
  constructor
  · rw [zero_div]
  · ring

/-- **The CJ1 line.**  With `b = beta s^2 >= 0`, `c_s^2 = 3b/(3b + 4 mu^2) <= 1e-6` forces
`2999997 b <= 4 mu^2`, i.e. `b/mu^2 <= 4/2999997 = 1.3333...e-6`: an amplitude-fixing quartic
must be a part in 750,000 of the mass term. -/
theorem cj1_bound (mu bs2 : ℝ) (hmu : 0 < mu) (hb : 0 ≤ bs2)
    (h : 3 * bs2 / (3 * bs2 + 4 * mu ^ 2) ≤ 1 / 1000000) :
    2999997 * bs2 ≤ 4 * mu ^ 2 := by
  have hmu2 : (0 : ℝ) < mu ^ 2 := by positivity
  have hden : (0 : ℝ) < 3 * bs2 + 4 * mu ^ 2 := by nlinarith
  have h1 : 3 * bs2 ≤ (1 / 1000000) * (3 * bs2 + 4 * mu ^ 2) := by
    have hmul := mul_le_mul_of_nonneg_right h hden.le
    rwa [div_mul_cancel₀ _ hden.ne'] at hmul
  nlinarith

/-! ## 5. The discrete conservation identity and the closed caustic -/

/-- The telescoping identity: the net flux into a chain of `n` cells is `f 0 - f n`. -/
theorem sum_range_telescope (n : ℕ) (f : ℕ → ℝ) :
    ∑ i ∈ Finset.range n, (f i - f (i + 1)) = f 0 - f n := by
  induction n with
  | zero => simp
  | succ m ih =>
      rw [Finset.sum_range_succ, ih]
      ring

/-- **The conservation identity.**  The sum of the interior changes equals the boundary flux. -/
theorem discrete_conservation (n : ℕ) (q j : ℕ → ℝ) :
    ∑ i ∈ Finset.range n, (q i - (j i - j (i + 1)))
      = (∑ i ∈ Finset.range n, q i) - (j 0 - j n) := by
  rw [Finset.sum_sub_distrib, sum_range_telescope]

/-- **The caustic is a closed boundary.**  If no charge crosses the caustic (`j 0 = j n = 0`),
the total interior charge is conserved: the interior is frozen at the crossing value. -/
theorem closed_chain (n : ℕ) (q j : ℕ → ℝ) (h0 : j 0 = 0) (hn : j n = 0) :
    ∑ i ∈ Finset.range n, (q i - (j i - j (i + 1))) = ∑ i ∈ Finset.range n, q i := by
  rw [discrete_conservation, h0, hn]
  ring

end G0B

/-! ## Axiom audit -/
#print axioms G0B.j_sq
#print axioms G0B.null_iff
#print axioms G0B.flux_eq
#print axioms G0B.caustic_bc
#print axioms G0B.ratio_const
#print axioms G0B.ratio_common_scale
#print axioms G0B.eom_homogeneous
#print axioms G0B.eom_scale
#print axioms G0B.charge_scales
#print axioms G0B.theta_eom_scale
#print axioms G0B.charge_is_free
#print axioms G0B.any_charge_reachable
#print axioms G0B.quartic_stationary
#print axioms G0B.quartic_mr2
#print axioms G0B.quartic_cs2
#print axioms G0B.quartic_breaks_scaling
#print axioms G0B.free_branch
#print axioms G0B.cj1_bound
#print axioms G0B.sum_range_telescope
#print axioms G0B.discrete_conservation
#print axioms G0B.closed_chain

-- kappa = 1/2 FITTED; 5.41 FITTED; G0b stays FAILS.  Adopts nothing.
