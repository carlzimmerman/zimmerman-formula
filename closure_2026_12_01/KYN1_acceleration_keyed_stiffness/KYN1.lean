/-
KYN1 algebra certificate. Lane: Neon's acceleration-keyed stiffness K(Q, Y) in v3s.
Folder closure_2026_12_01/KYN1_acceleration_keyed_stiffness. Criteria CRITERIA.md (frozen 05abc5cf53).
It certifies only algebraic steps the lane uses (L stands for ln(1+u), a free real); not the physics, no number, no label.
  phi_identity: g1 J'(g1) - J(g1) = a0^2 Phi_simple(u1), g1 = a0 u1, J = a0^2 (u^2/2 - u + L), J' = a0 u^2/(1+u).
  supporting_line_bound: -h0 >= J1 - g1 J1' (convexity at g1) gives h0 <= g1 J1' - J1.
  phi_minus_psi: Phi - Psi = u^2 (u - 1) / (2 (1 + u)), Psi = u - L (ghost-free floor function).
  theta_closed: Phi - (u^2/(1+u))^2/2 = u - L - u^2/(2 (1+u)^2) (joint convex + ghost-free floor function).
  paper68_limit_par / _perp: A/(1-A) = (1+x)^2 - 1 and x for A_par = x(2+x)/(1+x)^2, A_perp = x/(1+x).
  disp_elimination: -c/D = -c/k2 - w2/(rho k2) gives w2 = c rho (k2 - D)/D (c = 4 pi G; D = (1-A) k2 + M^2).
  pole_numerator: at M^2 = (A - 1) k2 the numerator A k2 - M^2 equals k2.
  fold_bracket: A < 0 gives -1 < A/(1-A) < 0 (growth rate bounded by sqrt(4 pi G rho_tau)).
  ghost_bracket: A > 1 gives A/(1-A) < -1 (faster than the fold bound; unbounded as A -> 1+).
  partB_identity: K'(q3) = 2 M^2 q3 gives K'(q3)(D-q3) + M^2 (D-q3)^2 = M^2 (D^2 - q3^2).
  scurve_mean: J1 >= 0, g1 > 0 give (J1 + h0)/g1 >= h0/g1.
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem phi_identity (a0 u L : ℝ) (hu : 0 < u) :
    (a0 * u) * (a0 * u^2 / (1 + u)) - a0^2 * (u^2/2 - u + L)
      = a0^2 * (u^3 / (1 + u) - u^2/2 + u - L) := by
  have h : (1 + u) ≠ 0 := by linarith
  field_simp
  ring

theorem supporting_line_bound (h0 J1 Jp1 g1 : ℝ) (hconv : -h0 ≥ J1 - g1 * Jp1) :
    h0 ≤ g1 * Jp1 - J1 := by linarith

theorem phi_minus_psi (u L : ℝ) (hu : 0 < u) :
    (u^3 / (1 + u) - u^2/2 + u - L) - (u - L) = u^2 * (u - 1) / (2 * (1 + u)) := by
  have h : (1 + u) ≠ 0 := by linarith
  field_simp
  ring

theorem theta_closed (u L : ℝ) (hu : 0 < u) :
    (u^3 / (1 + u) - u^2/2 + u - L) - (u^2 / (1 + u))^2 / 2 = u - L - u^2 / (2 * (1 + u)^2) := by
  have h : (1 + u) ≠ 0 := by linarith
  field_simp
  ring

theorem paper68_limit_par (x : ℝ) (hx : 0 < x) :
    (x * (2 + x) / (1 + x)^2) / (1 - x * (2 + x) / (1 + x)^2) = (1 + x)^2 - 1 := by
  have h : (1 + x) ≠ 0 := by linarith
  have h2 : 1 - x * (2 + x) / (1 + x)^2 = 1 / (1 + x)^2 := by field_simp; ring
  rw [h2]
  field_simp
  ring

theorem paper68_limit_perp (x : ℝ) (hx : 0 < x) :
    (x / (1 + x)) / (1 - x / (1 + x)) = x := by
  have h : (1 + x) ≠ 0 := by linarith
  have h2 : 1 - x / (1 + x) = 1 / (1 + x) := by field_simp; ring
  rw [h2]
  field_simp

theorem disp_elimination (c rho k2 D w2 : ℝ) (hD : D ≠ 0) (hk : k2 ≠ 0) (hr : rho ≠ 0)
    (h : -c / D = -c / k2 - w2 / (rho * k2)) : w2 = c * rho * (k2 - D) / D := by
  field_simp at h ⊢
  linarith [h]

theorem pole_numerator (A k2 : ℝ) : A * k2 - (A - 1) * k2 = k2 := by ring

theorem fold_bracket (A : ℝ) (hA : A < 0) : -1 < A / (1 - A) ∧ A / (1 - A) < 0 := by
  have hp : 0 < 1 - A := by linarith
  constructor
  · rw [lt_div_iff₀ hp]; linarith
  · exact div_neg_of_neg_of_pos hA hp

theorem ghost_bracket (A : ℝ) (hA : 1 < A) : A / (1 - A) < -1 := by
  have hn : 1 - A < 0 := by linarith
  rw [div_lt_iff_of_neg hn]; linarith

theorem partB_identity (Kp3 M q3 D : ℝ) (h : Kp3 = 2 * M^2 * q3) :
    Kp3 * (D - q3) + M^2 * (D - q3)^2 = M^2 * (D^2 - q3^2) := by
  rw [h]; ring

theorem scurve_mean (J1 h0 g1 : ℝ) (hJ : 0 ≤ J1) (hg : 0 < g1) : (J1 + h0) / g1 ≥ h0 / g1 := by
  apply div_le_div_of_nonneg_right _ hg.le
  linarith
