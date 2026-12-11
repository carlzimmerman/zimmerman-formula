import GCW1

/-!
# GCW1 axioms output

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

`#print axioms` for W1 to W5, their helpers, and the master `GRAVCERT.gravity_certified`. Expected: only
`propext`, `Classical.choice`, `Quot.sound`; zero `sorryAx`.
-/

#print GRAVCERT.GravPremises

#print axioms GCW1.gravPremises_nonempty
#print axioms GCW1.gravity_certified_nonvacuous
#print axioms GCW1.bh_extension_free
#print axioms GCW1.hilbert_canon
#print axioms GCW1.hilbert_unique_on_chart
#print axioms GCW1.gravPremises_law_on
#print axioms GCW1.mkGrav
#print axioms GCW1.canonEL
#print axioms GCW1.lawJ_zero
#print axioms GCW1.lawJ_hasDeriv
#print axioms GCW1.lawJ_one_ne
#print axioms GRAVCERT.gravity_certified
