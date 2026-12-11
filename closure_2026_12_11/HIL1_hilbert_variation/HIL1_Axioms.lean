import HIL1_Cert
import HIL1_Witness
import HIL1_Vacuity
import HIL1_Flat

/-!
# HIL1 axiom report

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). Prints the axioms of every
target of the frozen criteria, block by block. Each line must read `[propext, Classical.choice, Quot.sound]`.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

-- H: the general chart theorem, its regularity exports, the non-zero variation and the flat known answer
#print axioms HIL1.first_variation_density
#print axioms HIL1.hilbert_variation
#print axioms HIL1.low_symm
#print axioms HIL1.low_contDiffOn
#print axioms HIL1.sq_contDiffOn
#print axioms HIL1.GamG_contDiffOn
#print axioms HIL1.RicG_contDiffOn
#print axioms HIL1.variation_nontrivial
#print axioms HIL1.etaF_background
#print axioms HIL1.etaF_low
#print axioms HIL1.etaF_einstein
-- beside the frozen targets: the first variation is not always zero (flat background, Lam != 0)
#print axioms HIL1.flat_first_variation_value
#print axioms HIL1.flat_first_variation_ne_zero
-- the algebra interface
#print axioms HIL1.chr_symm
#print axioms HIL1.chr_trace
#print axioms HIL1.dG_of_inv
#print axioms HIL1.compat
#print axioms HIL1.jacobi_trace
#print axioms HIL1.palatini_alg
#print axioms HIL1.ricci_symm_alg
#print axioms HIL1.density_alg
-- V: the record's class is the zero variation
#print axioms HIL1.varOK_field_zero
#print axioms HIL1.varOK_trivial
#print axioms HIL1.hilbertIntegrated_zero
-- S: the black-hole chart on the smooth class
#print axioms HIL1.A7s.div_integral_zero
#print axioms HIL1.A7s.matter_first_variation_zero
#print axioms HIL1.A7s.action_hasDeriv
#print axioms HIL1.sds_background
#print axioms HIL1.EinG_sds
#print axioms HIL1.hilbert_sds
#print axioms HIL1.gravity_first_variation_zero
#print axioms HIL1.total_action_stationary
#print axioms HIL1.varOKs_nontrivial
-- C: the certificate
#print axioms HIL1.RicG_symm
#print axioms HIL1.isELDensity_einstein
#print axioms HIL1.elDensity_unique
#print axioms HIL1.sds_background_all
#print axioms HIL1.EinG_sds_all
#print axioms HIL1.hilbertVariationAll_of_isELDensity
#print axioms HIL1.GravPremisesA.toGrav
#print axioms HIL1.gravity_certified_from_action
#print axioms HIL1.gravPremisesA_nonempty
#print axioms HIL1.gravity_certified_from_action_nonvacuous
