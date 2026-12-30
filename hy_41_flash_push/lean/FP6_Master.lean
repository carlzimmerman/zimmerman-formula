-- FP6_Master.lean : the certified chain in one place, with axiom captures.
-- Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L*
-- FITTED; footings canonical/alt never pooled. This is a CONDITIONAL certification:
-- the logical chain from the named principles P1-P4 is proved with Lean's three
-- standard axioms; the physical truth of P1-P4 is NOT established here.
import FP0_Prelude
import FP1_Principles
import FP2_StaticLaw
import FP3_ObstacleEdge
import FP4_KappaNoGo
import FP5_HaloMembership

namespace FirstPrinciples

/-- A complete static-spherical model bundles P1, P2 and P4 at one galaxy. -/
structure StaticHaloModel (a0 D0 G r_e M_b M_shell gN gc : ℝ) : Prop where
  ha0 : 0 < a0
  hD0 : 0 < D0 ∧ D0 < 1
  hstation : CalmStationarity a0 gN gc
  hboundary : gc / a0 = D0
  hbook : SphericalEdgeBookkeeping G r_e M_b M_shell gN gc

/-- THEOREM CHAIN (conditional on P1-P4): the exact galaxy law, the exact BTFR
    with correction, the free-boundary shell mass, the sqrt(M_b) edge scaling,
    and the kappa = 1/2 horizon-length value. -/
theorem chain_summary {c G rhoLambda r_s a0 D0 r_e M_b M_shell gN gc : ℝ}
    (hP3 : HorizonLengthPrinciple c G rhoLambda r_s a0)
    (hhalo : StaticHaloModel a0 D0 G r_e M_b M_shell gN gc) :
    kappaOf c G rhoLambda a0 = 1 / 2 ∧
    gN = totalFrom gN gc ^ 2 / (a0 + totalFrom gN gc) ∧
    M_shell / M_b = (1 - D0) / D0 ∧
    r_e ^ 2 = G * M_b * (1 - D0) / (a0 * D0 ^ 2) := by
  rcases hhalo with ⟨ha0, hD0, hstation, hboundary, hbook⟩
  refine ⟨kappa_of_horizon_length hP3,
          law_from_calm_stationarity ha0 hstation,
          shell_mass_ratio ha0 hD0 hstation hboundary hbook, ?_⟩
  have hgN := (edge_pulls ha0 hD0 hstation hboundary).1
  have hgc : gc = a0 * D0 := by
    have ha0_ne : a0 ≠ 0 := ne_of_gt ha0
    field_simp [ha0_ne] at hboundary
    linarith
  have h1m : 1 - D0 ≠ 0 := by linarith
  have hMb_eq := hbook.2.2.2.2.1
  rw [hgN] at hMb_eq
  field_simp [hbook.1, ne_of_gt hbook.2.1, h1m, ne_of_gt hD0.1] at hMb_eq ⊢
  field_simp [ne_of_gt hbook.1] at hMb_eq
  nlinarith

end FirstPrinciples

#print axioms FirstPrinciples.calmPull_nonneg
#print axioms FirstPrinciples.calmPull_sq_add
#print axioms FirstPrinciples.cubic_free_energy_gap
#print axioms FirstPrinciples.calm_stationarity_unique_minimizer
#print axioms FirstPrinciples.law_from_calm_stationarity
#print axioms FirstPrinciples.law_cross_multiplied
#print axioms FirstPrinciples.calm_pull_closed_form
#print axioms FirstPrinciples.btfr_exact
#print axioms FirstPrinciples.btfr_relative_correction
#print axioms FirstPrinciples.edge_pulls
#print axioms FirstPrinciples.shell_mass_ratio
#print axioms FirstPrinciples.edge_radius_sqrt
#print axioms FirstPrinciples.shell_convergence_lower_bound
#print axioms FirstPrinciples.kappa_of_horizon_length
#print axioms FirstPrinciples.sds_no_horizon_at_r_s
#print axioms FirstPrinciples.saddle_barrier
#print axioms FirstPrinciples.leaf_label_conserved
#print axioms FirstPrinciples.merger_requires_barrier_drop
#print axioms FirstPrinciples.saddle_threshold_speed
#print axioms FirstPrinciples.chain_summary
