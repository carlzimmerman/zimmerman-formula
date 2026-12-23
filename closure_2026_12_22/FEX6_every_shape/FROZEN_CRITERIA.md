# FEX6: frozen before any proof (2026-12-22)

Information only: adopts nothing, moves no gate word, edits no word of the derivation spine. kappa = 1/2, 5.41 and L* are FITTED. Every statement is for every G > 0 and a0 > 0, so for both footings alike; they are never pooled.

## Question

FEX1 to FEX5: a body with a CONTINUOUS density has exactly one field, continuous, the gradient of a C^1 potential. Real bodies have edges and jumps, and nothing was proved about the field far away from bodies that are not round, nor that a body does not push itself. Can these be proved in Lean, from the same law, with no cited theorem?

## Targets (`FEX6_Statement.lean`)

1 `Edges`, 2 `OneFieldEveryBody`, 3 `FlatFarAway`, 4 `NoSelfForce`, 5 `NoSelfTorque`, 6 `Virial`, each for every K. The parts A1 to D1 are steps, not results.

## Words

- PROVED, per target: Lean accepts a term of exactly that type, no `sorry`, no premise beyond the statement, axioms propext, Classical.choice, Quot.sound only.
- OPEN: anything less. A target proved from an unproved part is OPEN, and the part is named.
- A target found false is reported as FALSE with the counterexample. A frozen statement is not edited; a changed one gets a new name and a line in DEPARTURES.md.

## Tests that must hold

- Altered statements must be refused, and each must also be shown false (in Lean or by hand): a wrong mass inside the root; the self-force statement without "isolated"; one instead of two thirds in the virial; |x|^3 instead of |x|^2 in the far flux.
- A body with a sharp edge must be shown to satisfy the premises (so targets 1 and 2 say more than FEX5).
- A reader who wrote none of the proofs reviews statements, proofs and wording before a push.

## What no outcome can show

That the law is right; any gate; kappa, a0, L*, 5.41; light; growth; moving bodies; rule 6's edge; the cold component; point masses and infinitely thin discs. On paper targets 3, 4 and 6 are known for this kind of law (Bekenstein and Milgrom 1984 and Milgrom's later papers, from memory, not re-read here); no new physics or mathematics is claimed.
