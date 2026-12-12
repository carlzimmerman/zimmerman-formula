import BHS1.R.Witness
import BHS1.RH.Interior
import HIL1_SdS
import HIL1_Witness
import HIL1_Vacuity
import HIL1_Cert
import HIL1_Flat
import HIL1_Pointwise
import FEQ1_Main
import FEQ1_Hole
import BHW1

/-! BHN1 version 2: every Lean declaration the note cites, by its full name, with its axioms.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L*
FITTED. Compiled from source at the note's pin by BHN1v2_lean_build.py; an unknown name stops the build. The
record declarations of BHS1 A7 marked "version 1, zero class" are cited by the note only in its correction, as
the statements version 1 pinned. -/

-- A5: the explicit geometry (BHS1/Covariant.lean)
#print axioms BHS1.A5.pd
#print axioms BHS1.A5.inverse
#print axioms BHS1.A5.Gam_cf
#print axioms BHS1.A5.Ric_cf
#print axioms BHS1.A5.Rs_cf
#print axioms BHS1.A5.Ein_cf
#print axioms BHS1.A5.sds_einstein
#print axioms BHS1.A5.Q_one
#print axioms BHS1.A5.Acc_zero
#print axioms BHS1.A5.sds_free_fall
#print axioms BHS1.A5.stealth_covariant
-- A6: the matter density and its variations (BHS1/Variations.lean)
#print axioms BHS1.A6.D6
#print axioms BHS1.A6.Ldens
#print axioms BHS1.A6.det4
#print axioms BHS1.A6.laplace
#print axioms BHS1.A6.gl_inverse
#print axioms BHS1.A6.det_line
#print axioms BHS1.A6.Sg_line
#print axioms BHS1.A6.mu_metric_var
#print axioms BHS1.A6.mu_clock_var
#print axioms BHS1.A6.var_G
#print axioms BHS1.A6.var_dG
#print axioms BHS1.A6.var_T1
#print axioms BHS1.A6.var_T2
#print axioms BHS1.A6.var_P
#print axioms BHS1.A6.var_dP
#print axioms BHS1.A6.var_lam
#print axioms BHS1.A6.W_abs
#print axioms BHS1.A6.W_sqrt
#print axioms BHS1.A6.ELg
#print axioms BHS1.A6.ELT
#print axioms BHS1.A6.ELP
#print axioms BHS1.A6.ELlam
#print axioms BHS1.A6.ELg_value
#print axioms BHS1.A6.ELT_zero
#print axioms BHS1.A6.ELP_zero
#print axioms BHS1.A6.div_identity
#print axioms BHS1.A6.ELlam_zero
#print axioms BHS1.A6.HilbertVariation
#print axioms BHS1.A6.stealth_solves_A_hilbert
-- A7: pointwise statements, no variation class (BHS1/Stationary.lean)
#print axioms BHS1.A7.Var
#print axioms BHS1.A7.first_var_line
#print axioms BHS1.A7.chart_identity
-- A7: version 1, zero class (cited in the correction only)
#print axioms BHS1.A7.VarOK
#print axioms BHS1.A7.HilbertIntegrated
#print axioms BHS1.A7.stealth_action_stationary
-- HIL1: the matter theorems on the smooth class (HIL1_Matter.lean)
#print axioms HIL1.A7s.VarOKs
#print axioms HIL1.A7s.div_integral_zero
#print axioms HIL1.A7s.matter_first_variation_zero
#print axioms HIL1.A7s.action_hasDeriv
#print axioms HIL1.A7s.window
#print axioms HIL1.A7s.lip_bound
-- HIL1: Hilbert's variation and the total action (HIL1_Defs, _Pointwise, _Main, _SdS, _Witness, _Vacuity, _Cert, _Flat)
#print axioms HIL1.LEH
#print axioms HIL1.dS
#print axioms HIL1.Background
#print axioms HIL1.Variation
#print axioms HIL1.first_variation_density
#print axioms HIL1.hilbert_variation
#print axioms HIL1.variation_nontrivial
#print axioms HIL1.flat_first_variation_ne_zero
#print axioms HIL1.sds_background
#print axioms HIL1.EinG_sds
#print axioms HIL1.hilbert_sds
#print axioms HIL1.gravity_first_variation_zero
#print axioms HIL1.total_action_stationary
#print axioms HIL1.varOKs_nontrivial
#print axioms HIL1.isELDensity_einstein
#print axioms HIL1.elDensity_unique
#print axioms HIL1.varOK_trivial
#print axioms HIL1.hilbertIntegrated_zero
-- FEQ1: the general first variation on the hole (FEQ1_Defs, FEQ1_Hole)
#print axioms FEQ1.MVar
#print axioms FEQ1.mvar_nontrivial
#print axioms FEQ1.hole_total_stationary
-- BHW1: the wide chart through the horizon (BHW1.lean)
#print axioms BHW1.wide_background
#print axioms BHW1.wide_densities_zero
#print axioms BHW1.wide_total_stationary
#print axioms BHW1.horizon_variation
#print axioms BHW1.interior_variation
#print axioms BHW1.wide_value_ne_zero
-- BHS1 A11: the class of version 1 and its repair (BHS1/R/Witness.lean, BHS1/R, BHS1/RH)
#print axioms BHS1.A11.old_varOK_zero
#print axioms BHS1.A11.old_premise_zero
#print axioms BHS1.A11.chart_point
#print axioms BHS1.A11.varOK_nonvacuous
#print axioms BHS1.A11.varOK_nonvacuous_wide
#print axioms BHS1.A11.new_premise_rejects_eval
#print axioms BHS1.A11.a7r_hypotheses_inhabited
#print axioms BHS1.A11.a9r_hypotheses_inhabited
#print axioms BHS1R.A7.VarOK
#print axioms BHS1R.A7.HilbertIntegrated
#print axioms BHS1R.A7.stealth_action_stationary
#print axioms BHS1RH.A9.stationary_on_wide_domain
-- BHS1 A10: the Painleve-Gullstrand clocks at the bifurcation sphere (BHS1/H/Bifurcation.lean; Lambda = 0, M > 0)
#print axioms BHS1H.A10.bifurcation_path
#print axioms BHS1H.A10.no_limit_Tp
#print axioms BHS1H.A10.no_limit_Tm
