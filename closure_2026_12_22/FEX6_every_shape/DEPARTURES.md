# FEX6: departures from the frozen page

1. No frozen statement was changed.
2. `BoundedSource` (part A1) is proved by neither of the two routes of PROOF.md, section 1. The Lean proof bounds the integral of h times phi by the size of grad phi (Poincare's inequality on a ball, since h has no total mass), and gets the source field H from Hahn-Banach and Riesz. H is square integrable and zero outside a ball; there is no formula for it.
3. Force, torque and virial (PROOF.md, section 5) come from one balance identity, tested with (s + e.x) times a round cutoff of width R. With x = R y all limits are taken on the fixed shell 1 <= |y| <= 2 by dominated convergence, not by size estimates term by term.
4. `tullyFisher`, `actionReaction`, `virialFloor` and `physical` were not on the frozen page; they follow from the targets.
5. In `UnitDecay` the constant c comes from the flux of the regularised solution (`FEX5.ballPoincare`), and its error is chosen as r^(25/8) times the right side. PROOF.md takes the average of V instead.
6. FEX6_twins.lean and FEX6_Review.lean were added after the freeze. They are extra and carry no weight for the targets.
7. The review changed the wording of RESULT.md and this page (ten points, all taken in) and no Lean file of the proof.
