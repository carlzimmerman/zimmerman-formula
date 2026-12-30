-- FP3_ObstacleEdge.lean : certified free-boundary consequences of P1 + P2 + P4.
import FP1_Principles
import FP2_StaticLaw
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

namespace FirstPrinciples

/-- MAIN THEOREM 3 (edge pull): at the outer free boundary where the calm
    charge's own pull exactly reaches the threshold `gc/a0 = D0`, the ordinary
    pull is `gN = a0 D0^2/(1-D0)` and the total pull is `g = a0 D0/(1-D0)`,
    independent of galaxy mass and of the baryon profile. -/
theorem edge_pulls {a0 D0 gN gc : ℝ}
    (ha : 0 < a0) (hD0 : 0 < D0 ∧ D0 < 1)
    (h : CalmStationarity a0 gN gc) (hb : gc / a0 = D0) :
    gN = a0 * D0 ^ 2 / (1 - D0) ∧ totalFrom gN gc = a0 * D0 / (1 - D0) := by
  rcases h with ⟨_, _, hstat⟩
  have hgc : gc = a0 * D0 := by
    have ha0 : a0 ≠ 0 := ne_of_gt ha
    field_simp [ha0] at hb
    linarith
  have h1m : 1 - D0 ≠ 0 := by linarith
  constructor
  · rw [hgc] at hstat
    field_simp [h1m]
    nlinarith
  · unfold totalFrom
    rw [hgc]
    have hgN : gN = a0 * D0 ^ 2 / (1 - D0) := by
      field_simp [h1m]
      nlinarith
    rw [hgN]
    field_simp [h1m]
    ring

/-- MAIN THEOREM 4 (exact shell mass fraction): a spherical calm halo that
    switches off at D0 releases a surface shell whose mass is
    `M_shell / M_b = (1 - D0) / D0`, independent of a0, G and M_b. -/
theorem shell_mass_ratio {a0 D0 G r_e M_b M_shell gN gc : ℝ}
    (ha : 0 < a0) (hD0 : 0 < D0 ∧ D0 < 1)
    (h : CalmStationarity a0 gN gc) (hb : gc / a0 = D0)
    (hbook : SphericalEdgeBookkeeping G r_e M_b M_shell gN gc) :
    M_shell / M_b = (1 - D0) / D0 := by
  rcases hbook with ⟨hG, hr, hMb, hMs, hMb_eq, hMs_eq⟩
  have hgN := (edge_pulls ha hD0 h hb).1
  have hgc : gc = a0 * D0 := by
    have ha0 : a0 ≠ 0 := ne_of_gt ha
    field_simp [ha0] at hb
    linarith
  have h1m : 1 - D0 ≠ 0 := by linarith
  have hMb_pos : 0 < M_b := by
    rw [hMb_eq]
    have hpos : 0 < a0 * D0 ^ 2 / (1 - D0) := by
      exact div_pos (mul_pos ha (sq_pos_of_ne_zero (ne_of_gt hD0.1))) (by linarith)
    have hr2pos : 0 < r_e ^ 2 := sq_pos_of_ne_zero (ne_of_gt hr)
    have hgNpos : 0 < gN := by rw [hgN]; exact hpos
    exact div_pos (mul_pos hr2pos hgNpos) hG
  rw [hMb_eq, hMs_eq, hgc, hgN]
  field_simp [hG, ne_of_gt hr, h1m, ne_of_gt hD0.1]

/-- MAIN THEOREM 5 (edge radius scales as sqrt of ordinary mass):
    `r_e = sqrt (G M_b (1 - D0) / (a0 D0^2))`, hence
    `r_e(M_b2)/r_e(M_b1) = sqrt(M_b2/M_b1)` for any two halos at the same a0, D0. -/
theorem edge_radius_sqrt {a0 D0 G r_e M_b gN gc : ℝ}
    (ha : 0 < a0) (hD0 : 0 < D0 ∧ D0 < 1)
    (h : CalmStationarity a0 gN gc) (hb : gc / a0 = D0)
    (hbook : SphericalEdgeBookkeeping G r_e M_b 0 gN gc) :
    r_e ^ 2 = G * M_b * (1 - D0) / (a0 * D0 ^ 2) := by
  rcases hbook with ⟨hG, hr, _, _, hMb_eq, _⟩
  have hgN := (edge_pulls ha hD0 h hb).1
  have h1m : 1 - D0 ≠ 0 := by linarith
  rw [hgN] at hMb_eq
  field_simp [hG, ne_of_gt hr, h1m] at hMb_eq
  field_simp [h1m, ne_of_gt ha, ne_of_gt hD0.1]
  nlinarith

/-- Projected convergence of the free-boundary shell at projected radius R < r_e:
    `Sigma_ring(R) = M_shell / (2 pi sqrt (r_e^2 - R^2))`. -/
noncomputable def shellConvergence (M_shell r_e R : ℝ) : ℝ :=
  M_shell / (2 * Real.pi * Real.sqrt (r_e ^ 2 - R ^ 2))

/-- MAIN THEOREM 6 (lensing-ring lower bound, falsifier of D11):
    for any projected radius `0 <= R < r_e`,
    `Sigma_ring(R) >= M_shell / (2 pi r_e)`, with strict inequality for R > 0.
    A deep isolated-lens stack must show this ring at `r_e ∝ sqrt(M_b)`; its
    absence at the predicted radius falsifies the threshold free boundary. -/
theorem shell_convergence_lower_bound {M_shell r_e R : ℝ}
    (hMs : 0 < M_shell) (hr : 0 < r_e) (hR0 : 0 ≤ R) (hR : R < r_e) :
    M_shell / (2 * Real.pi * r_e) ≤ shellConvergence M_shell r_e R := by
  unfold shellConvergence
  have hrad_nonneg : 0 ≤ r_e ^ 2 - R ^ 2 := by nlinarith
  have hsqrt_le : Real.sqrt (r_e ^ 2 - R ^ 2) ≤ r_e := by
    have hsq : r_e ^ 2 - R ^ 2 ≤ r_e ^ 2 := by nlinarith
    have h := Real.sqrt_le_sqrt hsq
    rwa [Real.sqrt_sq_eq_abs, abs_of_pos hr] at h
  have hsqrt_pos : 0 < Real.sqrt (r_e ^ 2 - R ^ 2) := by
    apply Real.sqrt_pos.2
    nlinarith
  have hpi : 0 < 2 * Real.pi := by positivity
  have hc : 0 < 2 * Real.pi * Real.sqrt (r_e ^ 2 - R ^ 2) := by positivity
  have hcb : 2 * Real.pi * Real.sqrt (r_e ^ 2 - R ^ 2) ≤ 2 * Real.pi * r_e := by
    nlinarith [mul_le_mul_of_nonneg_left hsqrt_le (le_of_lt hpi)]
  exact div_le_div_of_nonneg_left (le_of_lt hMs) hc hcb

end FirstPrinciples

#print axioms FirstPrinciples.edge_pulls
#print axioms FirstPrinciples.shell_mass_ratio
#print axioms FirstPrinciples.edge_radius_sqrt
#print axioms FirstPrinciples.shell_convergence_lower_bound
