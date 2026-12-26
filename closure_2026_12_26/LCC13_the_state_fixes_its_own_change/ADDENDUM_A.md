# LCC13 addendum A: the state told by the bending one would measure

2026-12-26. Committed with [LCC13_Statement_2.lean](LCC13_Statement_2.lean) **before G5, G6 and G7 were proved in Lean**. The first set ([statements](LCC13_Statement.lean), 2171911bd3) stays as frozen; all of it had compiled as proved before this page. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; footings never pooled.

**Why.** A second reader, asked to break the proved first set, found no hole in it, but this: the state of G1 and G2 holds k_ij, the bending with the helper's part taken off. That part is made of the helper and the clock's rate, two of the things that are said to be left open. What one would measure is the usual K_ij, half the rate at which the shape changes by the clock's own time. With K_ij given instead, the reader could prove that k_ij is the same up to one number for the whole slice, and no more.

| | statement |
|---|---|
| **G5** | two motions with the same shape, the same usual K_ij, the same places and speeds, numbered at the same pace, within `Reach`, have the same k_ij too |
| **G6** | so G1 and G2 hold with the usual bending given: the state as one would measure it fixes clock and push, and its own change |
| G7 | within the limits of both theorems the two ways to tell a state are one |
| F4 | "with the usual bending the numbering need not be matched": to be proved false |
| F5 | "with the usual bending the helper itself is fixed": to be proved false |
| F6 | "how fast the clock's rate itself changes is fixed too": to be proved false. (The example is the reader's, compiled before this page: the same universe, its slices numbered at a changing pace) |

**Worked out by hand before this page, so not blind.** One number c is left, k'_ij = k_ij + c h_ij. The energy equation then says that the push's energy differs by one number all over the slice. Where the push's potential is greatest it has no slope, so there the push's energy is zero; the same holds for the other motion; so that number is zero, and c is either 0 or the one that turns the mean bending round. In both cases the clock's equation is the same for the two motions, so they have the same clock's rate. The helper's spreading sums to nothing round the box, so the mean bending is the mean of the usual one, weighed with the clock's rate, and that is now the same for both. So c = 0.

What counts, and what no word here says: as on the [rules page](FROZEN_CRITERIA.md). Expected: G5 to G7 0.95, F4 to F6 false 0.99.

Termination line: LCC13 addendum A; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
