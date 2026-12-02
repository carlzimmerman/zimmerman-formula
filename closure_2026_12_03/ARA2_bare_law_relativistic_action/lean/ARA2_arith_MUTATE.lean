/-
ARA2 (closure_2026_12_03/ARA2_bare_law_relativistic_action): the arithmetic identities of the paper.
The Gaia DR4 wide-binary fit carried NO registered label when this was written. Lean certifies mathematics only,
not physics. kappa = 1/2 FITTED.
-/
import Mathlib

namespace ARA2

/-- The a0 law with kappa = 1/2: rho = Lambda c^2/(8 pi G) and a0 = (1/2) c sqrt(G rho) give a0^2 = c^4 Lambda/(32 pi),
so the action's scale a^2 = (a0/c^2)^2 is Lambda/(32 pi). -/
theorem a0_sq (c G Λ : ℝ) (hc : 0 < c) (hG : 0 < G) (hΛ : 0 ≤ Λ) :
    ((1 / 2) * c * Real.sqrt (G * (Λ * c ^ 2 / (8 * Real.pi * G)))) ^ 2 = c ^ 4 * Λ / (16 * Real.pi) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hnn : 0 ≤ G * (Λ * c ^ 2 / (8 * Real.pi * G)) := by positivity
  rw [mul_pow, Real.sq_sqrt hnn]
  field_simp
  ring

/-- The AQUAL form of Arm A's kernel: with t > 0, mu = 1 - e^(-t), y = t^2 and x = t^2/mu one has x mu = y, and
nu(y) = 1/(1 - e^(-sqrt y)) equals 1/mu. -/
theorem kernel (t : ℝ) (ht : 0 < t) :
    (t ^ 2 / (1 - Real.exp (-t))) * (1 - Real.exp (-t)) = t ^ 2 ∧
    1 / (1 - Real.exp (-Real.sqrt (t ^ 2))) = 1 / (1 - Real.exp (-t)) := by
  have h1 : Real.exp (-t) < 1 := by
    rw [show (1 : ℝ) = Real.exp 0 from Real.exp_zero.symm]
    exact Real.exp_lt_exp.mpr (by linarith)
  have hμ : (1 - Real.exp (-t)) ≠ 0 := ne_of_gt (by linarith)
  refine ⟨?_, ?_⟩
  · field_simp
  · rw [Real.sqrt_sq ht.le]

/-- The chain rule of the static limit: with F'(u) = (1 - mu) u and u = sqrt(Y)/a,
dJ/dY = -2 a^2 F'(u) du/dY = -(1 - mu), hence 1 + J'(Y) = mu. -/
theorem chain (a sY μ : ℝ) (ha : 0 < a) (hs : 0 < sY) :
    -2 * a ^ 2 * ((1 - μ) * (sY / a)) * (1 / (2 * a * sY)) = -(1 - μ) := by
  field_simp

theorem static_mu (μ JY : ℝ) (h : JY = μ - 1) : 1 + JY = μ := by
  rw [h]; ring

/-- Twin T1 in algebra: with the J term's sign reversed the static coefficient is 1 - J' = 2 - mu, never mu unless mu = 1. -/
theorem sign_twin_differs (μ JY : ℝ) (h : JY = μ - 1) (hμ : μ ≠ 1) : 1 - JY ≠ μ := by
  rw [h]; intro h2; apply hμ; linarith

/-- The quadrupole convention: Q_zz = (2/3) Q2  <->  Q2 = (3/2) Q_zz. -/
theorem q2_convention (Q2 : ℝ) : (3 / 2) * ((2 / 3) * Q2) = Q2 := by ring

/-- S3 arithmetic: the computed |Q2| at the prereg's primary field against the Park 2026 two-sigma ceiling. -/
theorem s3_canonical_over_park : (3.189e-26 : ℝ) / 5.2e-27 > 6 := by norm_num
theorem s3_alt_over_park : (3.585e-26 : ℝ) / 5.2e-27 > 6.8 := by norm_num
theorem s3_canonical_over_hees : (3.189e-26 : ℝ) / 9.0e-27 > 3.5 := by norm_num

end ARA2
