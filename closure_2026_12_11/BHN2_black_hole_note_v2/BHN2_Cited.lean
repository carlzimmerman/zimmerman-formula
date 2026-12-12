import BHS1.Covariant
import BHS1.Variations
import BHS1.Stationary
import BHS1.H.Stationary
import BHS1.H.Interior
import BHS1.H.Bifurcation
import BHS1.R.Stationary
import BHS1.RH.Stationary
import BHS1.RH.Interior
import BHS1.R.Witness
import HIL1_Defs
import HIL1_Matter
import HIL1_Main
import HIL1_SdS
import HIL1_Vacuity
import HIL1_Cert
import HIL1_Witness
import HIL1_Flat
import FEQ1_Defs
import FEQ1_Main
import FEQ1_Hole
import BHW1
import NVA1_D_Ctrl
import SRA1_Legendre

/-! BHN2 (version 2 of the black-hole note): every Lean name the note's TeX prints with \lean{}, by its full name,
with its axioms. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2,
5.41 and L* FITTED. Compiled from source at the note's pin by BHN2_lean_build.py; an unknown name stops the build.
A line `#print axioms <full name> -- as: <short>` is a name the TeX prints by its short form. The four `open` lines
are the namespaces the TeX prints (`open` of an unknown namespace is an error). The audit (A18) checks that the set of
names printed in the TeX equals the set listed here. -/

-- namespaces the TeX prints
open BHS1.A5
open BHS1.A6
open BHS1.A7
open HIL1.A7s


-- A5: the explicit geometry (BHS1/Covariant.lean)
#print axioms BHS1.A5.Acc_zero -- as: Acc_zero
#print axioms BHS1.A5.CovariantELForm
#print axioms BHS1.A5.D
#print axioms BHS1.A5.Ein_cf -- as: Ein_cf
#print axioms BHS1.A5.Gam_cf -- as: Gam_cf
#print axioms BHS1.A5.Q_one -- as: Q_one
#print axioms BHS1.A5.Ric_cf -- as: Ric_cf
#print axioms BHS1.A5.Rs_cf -- as: Rs_cf
#print axioms BHS1.A5.inverse -- as: inverse
#print axioms BHS1.A5.pd -- as: pd
#print axioms BHS1.A5.sds_einstein -- as: sds_einstein
#print axioms BHS1.A5.sds_free_fall -- as: sds_free_fall
#print axioms BHS1.A5.stealth_covariant -- as: stealth_covariant

-- A6: matter variations (BHS1/Variations.lean)
#print axioms BHS1.A6.D6
#print axioms BHS1.A6.ELg_value
#print axioms BHS1.A6.ELP -- as: ELP
#print axioms BHS1.A6.ELP_zero -- as: ELP_zero
#print axioms BHS1.A6.ELT -- as: ELT
#print axioms BHS1.A6.ELT_zero -- as: ELT_zero
#print axioms BHS1.A6.ELg -- as: ELg
#print axioms BHS1.A6.ELg_value -- as: ELg_value
#print axioms BHS1.A6.ELlam -- as: ELlam
#print axioms BHS1.A6.ELlam_zero -- as: ELlam_zero
#print axioms BHS1.A6.HilbertVariation -- as: HilbertVariation
#print axioms BHS1.A6.Ldens -- as: Ldens
#print axioms BHS1.A6.Sg_line -- as: Sg_line
#print axioms BHS1.A6.W_abs -- as: W_abs
#print axioms BHS1.A6.W_sqrt -- as: W_sqrt
#print axioms BHS1.A6.det4 -- as: det4
#print axioms BHS1.A6.det_line -- as: det_line
#print axioms BHS1.A6.div_identity -- as: div_identity
#print axioms BHS1.A6.gl_inverse -- as: gl_inverse
#print axioms BHS1.A6.laplace -- as: laplace
#print axioms BHS1.A6.mu_clock_var -- as: mu_clock_var
#print axioms BHS1.A6.mu_metric_var -- as: mu_metric_var
#print axioms BHS1.A6.stealth_solves_A_hilbert -- as: stealth_solves_A_hilbert
#print axioms BHS1.A6.var_G -- as: var_G
#print axioms BHS1.A6.var_P -- as: var_P
#print axioms BHS1.A6.var_T1 -- as: var_T1
#print axioms BHS1.A6.var_T2 -- as: var_T2
#print axioms BHS1.A6.var_dG -- as: var_dG
#print axioms BHS1.A6.var_dP -- as: var_dP
#print axioms BHS1.A6.var_lam -- as: var_lam

-- A7: version 1 (BHS1/Stationary.lean); its class is the zero class
#print axioms BHS1.A7.VarOK
#print axioms BHS1.A7.stealth_action_stationary
#print axioms BHS1.A7.Dfv -- as: Dfv
#print axioms BHS1.A7.HilbertIntegrated -- as: HilbertIntegrated
#print axioms BHS1.A7.Var -- as: Var
#print axioms BHS1.A7.VarOK -- as: VarOK
#print axioms BHS1.A7.chart_identity -- as: chart_identity
#print axioms BHS1.A7.first_var_line -- as: first_var_line

-- the record's wide-domain and repaired copies (BHS1/H, BHS1/R, BHS1/RH)
#print axioms BHS1H.A10.bifurcation_path
#print axioms BHS1H.A10.no_limit_Tm
#print axioms BHS1H.A10.no_limit_Tp
#print axioms BHS1H.A7.VarOK
#print axioms BHS1H.A9.stationary_on_wide_domain
#print axioms BHS1R.A7.HilbertIntegrated
#print axioms BHS1R.A7.VarOK
#print axioms BHS1R.A7.stealth_action_stationary
#print axioms BHS1RH.A7.HilbertIntegrated
#print axioms BHS1RH.A9.stationary_on_wide_domain

-- BHS1 A11 (BHS1/R/Witness.lean)
#print axioms BHS1.A11.a7r_hypotheses_inhabited
#print axioms BHS1.A11.a9r_hypotheses_inhabited
#print axioms BHS1.A11.chart_point
#print axioms BHS1.A11.new_premise_rejects_eval
#print axioms BHS1.A11.new_premise_zero
#print axioms BHS1.A11.oldH_varOK_zero
#print axioms BHS1.A11.old_premise_zero
#print axioms BHS1.A11.old_varOK_zero
#print axioms BHS1.A11.varOK_nonvacuous

-- HIL1
#print axioms HIL1.A7s.VarOKs
#print axioms HIL1.A7s.action_hasDeriv
#print axioms HIL1.A7s.div_integral_zero
#print axioms HIL1.A7s.lip_bound
#print axioms HIL1.A7s.matter_first_variation_zero
#print axioms HIL1.A7s.window
#print axioms HIL1.Background
#print axioms HIL1.EinG_sds
#print axioms HIL1.LEH
#print axioms HIL1.Variation
#print axioms HIL1.dS
#print axioms HIL1.elDensity_unique
#print axioms HIL1.flat_first_variation_ne_zero
#print axioms HIL1.gravity_first_variation_zero
#print axioms HIL1.hilbert_sds
#print axioms HIL1.hilbert_variation
#print axioms HIL1.isELDensity_einstein
#print axioms HIL1.sds_background
#print axioms HIL1.total_action_stationary
#print axioms HIL1.varOK_trivial
#print axioms HIL1.varOKs_nontrivial
#print axioms HIL1.variation_nontrivial

-- FEQ1
#print axioms FEQ1.MVar
#print axioms FEQ1.dSm
#print axioms FEQ1.dStot
#print axioms FEQ1.hole_densities_zero
#print axioms FEQ1.hole_total_stationary
#print axioms FEQ1.mvar_nontrivial
#print axioms FEQ1.mvar_of_varOKs
#print axioms FEQ1.total_variation

-- BHW1
#print axioms BHW1.UW
#print axioms BHW1.horizon_variation
#print axioms BHW1.interior_variation
#print axioms BHW1.wide_background
#print axioms BHW1.wide_total_stationary
#print axioms BHW1.wide_value_ne_zero

-- NVA1
#print axioms NVA1.D.varOKH_trivial

-- SRA1: the law's potential (cited for the limit: it is not continuous on the whole line)
#print axioms SRA1.Wlaw
#print axioms SRA1.Wlaw_zero
#print axioms SRA1.lg_W0
