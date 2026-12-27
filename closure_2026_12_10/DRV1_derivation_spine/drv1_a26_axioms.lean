import drv1_a26b_join
import drv1_a26_reader
import HIL1_Vacuity
import BHS1.H.Bifurcation

/-! DRV1 A26: what the new text of row S18 cites, and the axioms each theorem rests on. The #check lines show that the theorems have the frozen statements as their types, with no premise in front. -/
#check @OPR2.row_S18
#check @OPR2.clock_not_forced
#check @DRV1.A26.rowInside
#check @DRV1.A26.metricForced
#check @DRV1.A26.sameHole
#check @DRV1.A26.clockFree
#check @DRV1.A26.clockForced_false
#check @DRV1.A26.otherLambda_false
#check @DRV1.A26.flowForced_again
#check @DRV1.A26.radiusFree
#check @DRV1.A26.radiusLine
#check @DRV1.A26.otherSpace
#check @DRV1.A26.noUniversalHorizonAtAll
#check @DRV1.A26.noOther_false
#check @A26Reader.myJ1
#check @A26Reader.readingsAgree
#print axioms DRV1.A26.rowInside
#print axioms DRV1.A26.metricForced
#print axioms DRV1.A26.sameHole
#print axioms DRV1.A26.clockFree
#print axioms DRV1.A26.clockForced_false
#print axioms DRV1.A26.otherLambda_false
#print axioms DRV1.A26.flowForced_again
#print axioms DRV1.A26.Ein_gP
#print axioms DRV1.A26.radiusFree
#print axioms DRV1.A26.radiusLine
#print axioms DRV1.A26.otherSpace
#print axioms DRV1.A26.noUniversalHorizonAtAll
#print axioms DRV1.A26.noOther_false
#print axioms DRV1.A26.metricForced_again
#print axioms DRV1.A26.Ein_gQ
#print axioms A26Reader.myJ1
#print axioms A26Reader.readingsAgree
#print axioms OPR2.row_S18
#print axioms OPR2.cartesian_hole
#print axioms OPR2.chart_is_all_but_centre
#print axioms OPR2.hole_stationary
#print axioms OPR2.hole_stationary_law
#print axioms OPR2.flow_forced
#print axioms OPR2.law_qualifies
#print axioms OPR2.no_universal_horizon
#print axioms OPR2.photon_sphere
#print axioms OPR2.shadow
#print axioms OPR2.class_not_empty
#print axioms OPR2.clock_not_forced
#print axioms OPR2.twin_wrong_lambda_false
#print axioms OPR2.twin_double_clock_false
#print axioms OPR2.local_field_equations
#print axioms OPR2.unit_clock_iff
#print axioms FEQ1.field_equations
#print axioms HIL1.hilbert_variation
#print axioms HIL1.varOK_trivial
#print axioms BHW1.sdsW_einstein
#print axioms BHS1H.A10.no_limit_Tp
#print axioms BHS1H.A10.no_limit_Tm
