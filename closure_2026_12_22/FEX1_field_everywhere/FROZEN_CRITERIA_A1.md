# FEX1 addendum A1 (called FEX2): exactly ONE field for one isolated body

2026-12-22, after FEX1's main statement was proved and before any proof of this one was attempted. Information only: adopts nothing, moves no gate word, changes no word of the derivation spine. kappa = 1/2, 5.41 and L* are FITTED.

FEX1 shows that a field exists and that it is the only minimiser of an energy. It leaves open whether another field could solve the same equation. The spine's checklist (DRV1 A22, S2b item 7) asked for uniqueness through a pointwise fall-off that was chosen by guess.
Here the class is the natural one: the field has a potential and differs from a round lump's field of the same mass by a finite energy.

Statements, in `FEX2_Statement.lean`, committed with this page:

- **OneField, the main statement.** Every isolated body with a continuous matter density f >= 0 of compact support, of any shape, has a field of that kind, and only one, up to a set of volume zero, whichever round lump is used for the comparison.
- **RoundIsLaw.** If the body is round and smooth, that one field is the law: g^2/(a0 + g) = G M(r)/r^2 at every radius.
- Parts: P ModularPoincare, M SmoothApprox, U UniqueCore.

Words as in FEX1: PROVED / PROVED FROM A NAMED GAP / NOT DONE, given for the frozen definitions, standard three axioms only. A part that turns out false is said to be so and restated in `DEPARTURES.md`.
Control: OneField without the finite-energy clause must be proved FALSE (a constant field from far away can be added to an empty space). Same independent review as FEX1.

Paper argument, so that a reader can judge it. Let g1, g2 be two such fields, w = g1 - g2 = grad v, S = |g1| + |g2|. The difference of fluxes has size at most 2 d S/(a0 + S) |w| and its product with w is at least (c/a0^2) |w|^3/(a0 + |w|).
Test the difference of the two equations with a cutoff at radius R times (v - m). The cutoff's slope lives between R and 2R; one factor there is the energy between R and 2R, which goes to zero, the other is bounded by part P over the whole ball. So the product integrates to zero and w = 0.
It is standard mathematics; what would be new is only that a machine has checked it. Smoothness (C^1) of the field stays open.
