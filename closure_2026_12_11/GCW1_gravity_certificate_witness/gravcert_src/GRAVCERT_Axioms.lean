import GRAVCERT

/-!
# GRAVCERT axioms output

`#print axioms` for every master declaration and every horizon/ J-stress theorem.  Expected: only
`propext`, `Classical.choice`, `Quot.sound`, and zero `sorryAx`.
-/

#print GRAVCERT.GravPremises
#print GRAVCERT.PremiseList

#print axioms GRAVCERT.premises_hold
#print axioms GRAVCERT.classical_anchors_hold
#print axioms GRAVCERT.bh_chart_holds
#print axioms GRAVCERT.bh_observables_hold
#print axioms GRAVCERT.weak_field_law_holds
#print axioms GRAVCERT.horizon_chart_hold
#print axioms GRAVCERT.boundary_hold
#print axioms GRAVCERT.gravity_certified
#print axioms GRAVCERT.gravity_certified_full_chain

#print axioms GRAVCERT.Horizon.v_hasDeriv_all
#print axioms GRAVCERT.Horizon.v1_hasDeriv_all
#print axioms GRAVCERT.Horizon.I1_all
#print axioms GRAVCERT.Horizon.I2_all
#print axioms GRAVCERT.Horizon.I3_all
#print axioms GRAVCERT.Horizon.sds_einstein_all
#print axioms GRAVCERT.Horizon.sds_free_fall_all
#print axioms GRAVCERT.Horizon.stealth_covariant_all
#print axioms GRAVCERT.Horizon.pg_det
#print axioms GRAVCERT.Horizon.det_neg_all
#print axioms GRAVCERT.Horizon.ELg_value_all
#print axioms GRAVCERT.Horizon.ELP_zero_all
#print axioms GRAVCERT.Horizon.stealth_solves_A_hilbert_all
#print axioms GRAVCERT.Horizon.hilbertVariation_of_all
#print axioms GRAVCERT.Horizon.s18_chart
#print axioms GRAVCERT.Horizon.falling_clock_unit
#print axioms GRAVCERT.Horizon.held_norm_eq
#print axioms GRAVCERT.Horizon.held_clock_null
#print axioms GRAVCERT.Horizon.held_clock_no_regular_extension
#print axioms GRAVCERT.Horizon.fS_at_two_M
#print axioms GRAVCERT.Horizon.pg_chart_through_horizon

#print axioms GRAVCERT.Horizon.log_le_half
#print axioms GRAVCERT.Horizon.tendsto_Jlaw_atTop
#print axioms GRAVCERT.Horizon.tendsto_sigHeld_atTop
#print axioms GRAVCERT.Horizon.held_J_stress_unbounded
