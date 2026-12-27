# Note for DRV1's spine, row S2b (for DRV1 to apply; not applied here)

> **Applied on 27 December 2026** in the spine's addendum A25: row S2b is PROVED. Existence and uniqueness are taken from here. The tie to the action, which these lanes do not mention, was proved there (`drv1_a25_join.lean`). The row's text in `SPINE.md` is the one that counts.

2026-12-22. Information only: adopts nothing, changes no count, no row word and no gate word. kappa = 1/2, 5.41 and L* are FITTED.

Checklist of A22 for S2b, proposed text:

- Items 1 to 6 (existence of the continuum field on all of space): **reached by another road**. `FEX1.fieldEverywhere` and `FEX1.tied`: for every continuous density >= 0 of compact support, of any shape, a field with a potential solves the law's equation against every smooth test function of compact support on all of R^3.
  The road is Astra's minimiser on all of space (`WholeSpace.lean`), not an exhaustion by boxes, so the function space, the box bound and the gluing of the checklist are not needed.
- Item 7 (uniqueness): **done, in another class than the one guessed there**. `FEX2.oneField`: exactly one field, up to a set of volume zero, among fields with a potential that differ from a round lump's field of the same mass by a finite energy. No pointwise fall-off is assumed. The finite-energy condition cannot be dropped (`FEX2.Twins.twin4`, shown for empty space).
- For a round smooth body that field is the law at every radius (`FEX2.roundIsLaw`), so S2b's 3-D equation and S4's round law are tied together on all of space.
- Item 8 (C^1 smoothness; Lieberman 1991 Thm 1.7): **not proved; it is now the one thing the row lacks.** `FEX4.smoothFromOneTheorem`: with it (Prop `FEX4.InteriorC1`, a hypothesis, not an axiom) every isolated body has exactly one continuous field, at every point the gradient of a C^1 potential.
  Round smooth bodies need no premise (`FEX4.roundSmooth`). On paper `InteriorC1` is Lieberman's theorem together with the boundedness of weak solutions. Neither has been read at equation level, so by A22's own rule the word PROVED MODULO NAMED CLASSICAL THEOREM does not apply yet.

Whether S2b's word changes is DRV1's grading.

Later on 2026-12-22: item 8 is done, see `../FEX5_field_smooth/FEX5_SPINE_PATCH.md`.
