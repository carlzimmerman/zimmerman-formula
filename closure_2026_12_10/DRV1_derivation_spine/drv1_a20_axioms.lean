import BHS1.H.Interior
import SOB1

-- K1 (BHS1 A9): A5-A8 chain re-proved on UH = {r > 0, f < 1}, off the axis
#print axioms BHS1H.A5.sds_einstein
#print axioms BHS1H.A5.stealth_covariant
#print axioms BHS1H.A5.sds_free_fall
#print axioms BHS1H.A6.Sg_line
#print axioms BHS1H.A6.ELP_zero
#print axioms BHS1H.A6.stealth_solves_A_hilbert
#print axioms BHS1H.A7.stealth_action_stationary
#print axioms BHS1H.A5.Q_one
#print axioms BHS1H.A9.normal_unit
#print axioms BHS1H.A9.gTT_eq
#print axioms BHS1H.A9.infall_inside
#print axioms BHS1H.A9.outgoing_inside
#print axioms BHS1H.A9.old_sub_new
#print axioms BHS1H.A9.nonpos_in
#print axioms BHS1H.A9.all_radii
#print axioms BHS1H.A9.f_eq_one_iff
#check @BHS1H.A7.stealth_action_stationary
#print BHS1H.A5.US

-- K2 (SOB1 A6): uniqueness on R^3
#print axioms SOB1.R3U.unique_R3
#print axioms SOB1.R3U.formB_unique_R3
#print axioms SOB1.R3U.existsUnique_modulo
#print axioms SOB1.R3U.cutoff
#print axioms SOB1.R3U.gB_inj
#check @SOB1.R3U.existsUnique_modulo
