import FEX1_Main
import FEX1_twins
import FEX2_Main
import FEX2_twins

/-! The proofs of the true statements offered for the altered ones. Lean must refuse all four with "Type mismatch". This shows only that the statements differ;
that the altered ones are FALSE is proved in FEX1_twins.lean and FEX2_twins.lean. -/
example : FEX1.Twins.VectorSourceAnyMass := FEX1.A1.vectorSource
example (K : SOB1.Coef) : FEX1.Twins.FieldEverywhereNeg K := FEX1.fieldEverywhere K
example (K : SOB1.Coef) : FEX1.Twins.EveryFieldHasPotential := FEX1.B.hasPotential K
example (K : SOB1.Coef) : FEX2.Twins.OneFieldAnyFar K := FEX2.oneField K
