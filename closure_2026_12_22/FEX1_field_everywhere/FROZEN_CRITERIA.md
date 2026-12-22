# FEX1 criteria: does the theory's field exist everywhere in space, for any lump of matter? A Lean proof, statements fixed first

2026-12-22, before any proof was attempted. Information only: adopts nothing, moves no gate word, edits no gate file, changes no word of the derivation spine (DRV1). kappa = 1/2, 5.41 and L* are FITTED. No number of any galaxy enters; the statements hold for both footings alike, because they hold for every a0 > 0.

## Why

The certified chain (DRV1, A22/A23) keeps one row open that is pure mathematics: S2b, whether the law's field equation has a solution on all of space. It is proved on bounded regions. On all of space `astra_63_push/gravity/WholeSpace.lean` proves that a certain energy has exactly one minimiser,
for an abstract source and an abstract background, and says itself what is missing: the link to a real matter density, and a potential whose gradient the field is. `SPINE4_lean_foundations/S2b/WEAK_EXISTENCE.md` has the whole argument on paper. This lane puts the missing pieces into Lean.

## The statements

They are in `FEX1_Statement.lean`, committed with this page, as definitions without proof. In words:

- **A1 VectorSource.** A continuous source of compact support with zero total mass is the divergence of a continuous vector field of compact support.
- **A2 RoundReference, A3 RoundGalaxy.** A round smooth lump has a round field; its size solves g^2/(a0 + g) = G M(r)/r^2 at every radius; it has a potential and solves the field equation on all of space.
- **B HasPotential.** Every field in the closure of the test gradients has a potential on all of space.
- **C FieldEverywhere, the main statement.** For every continuous matter density f >= 0 of compact support, of any shape, there is a field with a potential on all of space that solves the law's equation div(|g| g/(a0 + |g|)) = 4 pi G rho,
  differs from a round lump's field of the same mass by a finite energy, and is the only minimiser of that energy.

## Words

- **PROVED**: Lean accepts a theorem whose type is exactly the frozen definition, for every K, with the standard three axioms (propext, Classical.choice, Quot.sound), no `sorry`, no added hypothesis.
- **PROVED FROM A NAMED GAP**: the same with one missing step carried openly as a hypothesis. **NOT DONE**: anything less.
- If a frozen statement turns out to be false or badly put, that is said, the new statement is written beside the old one in `DEPARTURES.md`, and the word is given for the new one with that note.

Controls: at least three altered statements are proved FALSE in Lean, among them A1 without the zero total mass and C with the sign of the source reversed.
A second agent, not told what to expect, checks that the statements say what this page says and compiles everything again from source.

## What it will not show

Not: that the law is right, any gate, kappa, the edge R_3 of rule 6, lensing, or motion in time. Not: how the field falls off point by point far away, that it is smooth, or that no other solution of infinite energy exists. Those parts of row S2b stay open.
It is a proof of standard mathematics (Bekenstein and Milgrom's equation; existence is known on paper, for example Milgrom 1986). What would be new is only that a machine has checked it.
