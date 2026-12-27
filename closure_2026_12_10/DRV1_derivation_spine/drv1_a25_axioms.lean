import drv1_a25_join
import drv1_a25_reader
import ELV1.Radial
import ELV1.Spherical3
import SOB1.Functional
import FEX1_Tied
import FEX5_Sharp

/-! DRV1 A25: what the new text of row S2b cites, and the axioms each theorem rests on. The five #check lines show that A25's theorems have the frozen statements as their types. -/
#check @DRV1.A25.restIsEquation
#check @DRV1.A25.oneStateOfRest
#check @DRV1.A25.roundIsRowS4
#check @DRV1.A25.wrongSign_false
#check @DRV1.A25.oneWithoutAlone_false
/-! the lanes' theorems have their frozen targets as types, for every law of the form and with no premise left (a premise would not show in the list of axioms) -/
example : ∀ K, FEX1.FieldEverywhere K := FEX1.fieldEverywhere
example : ∀ K, FEX2.OneField K := FEX2.oneField
example : ∀ K, FEX5.Target1 K := FEX5.interiorC1
example : ∀ K, FEX5.Target2 K := FEX5.oneSmoothField
example : ∀ K, FEX6.Edges K := FEX6.edges_all
example : ∀ K, FEX6.OneFieldEveryBody K := FEX6.oneFieldEveryBody_all
example : ∀ K, FEX6.FluxFar K := FEX6.fluxFar_all
example : ∀ K, FEX6.FlatFarAway K := FEX6.flatFarAway_all
#print axioms DRV1.A25.restIsEquation
#print axioms DRV1.A25.oneStateOfRest
#print axioms DRV1.A25.roundIsRowS4
#print axioms DRV1.A25.wrongSign_false
#print axioms DRV1.A25.oneWithoutAlone_false
#print axioms Reader.rest_iff
#print axioms Reader.eqn_iff
#print axioms Reader.myJ1
#print axioms Reader.rest_flat
#print axioms Reader.rest_noC2
#print axioms Reader.rest_least
#print axioms FEX1.fieldEverywhere
#print axioms FEX1.tied
#print axioms FEX2.oneField
#print axioms FEX4.R.roundSmoothC1
#print axioms FEX5.interiorC1
#print axioms FEX5.oneSmoothField
#print axioms FEX5.Sh.no_C2_potential
#print axioms FEX6.edges_all
#print axioms FEX6.oneFieldEveryBody_all
#print axioms FEX6.fluxFar_all
#print axioms FEX6.flatFarAway_all
#print axioms ELV1.stationary_iff_EL
#print axioms ELV1.radial_stationary_iff
#print axioms ELV1.EL_of_stationary
#print axioms ELV1.D3.formB_stationaryU_iff
#print axioms ELV1.D3.formB_weakU_iff
#print axioms ELV1.D3.spherical_consistency
#print axioms SOB1.Box.aqual_existsUnique
#print axioms SOB1.Box.aqual_weak_EL
