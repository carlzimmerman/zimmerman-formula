# LCC15 frozen criteria: worlds made of flat sheets of matter. Does the state of one moment fix the whole course, in the action on record?

2026-12-26, on Carl's request (2026-12-26). Committed with [LCC15_Statement.lean](LCC15_Statement.lean) before the main statements were proved. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. What was open

[LCC13](../LCC13_the_state_fixes_its_own_change/RESULT.md) proved that the state of a slice fixes clock, push and the helper's spreading, and how shape, bending and speeds change **at that one moment**. Its page says what this leaves open: that two motions with one state stay together at all **later times**. Equal first changes alone do not give that.

This lane asks for the step to later times where no gravity wave can hide the answer: in **worlds made of flat sheets of matter**. There everything depends on the time and on the height above the sheets only, and lengths along the sheets are the same in both directions. The sheets may be many, thick or thin, of several kinds, and may pass through each other. A gravity wave that runs along the height does not fit in. So a wave there that is not one of the matter itself would be one that ordinary gravity does not have.

**Not blind:** the argument was worked out by hand before this page.

## 2. The targets, in words

A **motion** is LCC13's: the action is stationary under every smooth change of every field, all ten parts of the metric among them, not only under flat changes. No equation is put in by hand.

| | statement |
|---|---|
| **H1** | **one state, one course:** two such worlds in the same state at one moment (shape, how fast it changes, places and speeds of matter with rest mass), numbered at the same pace, are one at all times before and after, as long as the first stays within LCC13's limits: same shape, bending, clock, push where it acts, even numbers, spreading of the helper, places and speeds |
| **H2** | **no room beside the matter, near a given world:** around such a world, within the limits at a moment, there is an eta > 0 such that every other one with the same matter (places and momenta) and the same box (heights named alike, volume, how fast it grows, how unequally) that lies within eta of it is the same, then and later. So near it everything is told by the matter, the names of the heights and at most four numbers of the box |
| H3 | not empty: the expanding universe of cold matter and Lambda is such a world, within the limits at all times, and H1 and H2 hold around it |

**The conditions:** LCC13's `Reach` and `Shallow` (H1: at every time asked for; H2: at the one moment); all charge is carried by matter with rest mass; the threshold, as a function of the charge, has two continuous slopes where it is read.

## 3. What counts

- **PROVED:** H1, H2 and H3 as frozen, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false:** F1 (matching the numbering at one moment is enough), F2 (the helper itself is fixed), F3 (how fast the shape changes need not be given), F4 (in H2 how fast the volume grows need not be given), F5 (in H2 volume and growth need not be given).
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc15_known.py](lcc15_known.py) checks by computer algebra, against the action's own density, the equations of such a world and the identity between two slices that the plan rests on ([output](lcc15_known.out)); with one number made wrong in every line, every line fails ([output](lcc15_known_MUTATE.out)). It shows the plan to be sound. It proves nothing.
- **An independent reader** (a second agent with no part in the draft) attacked the statements twice, by hand. It found no counterexample. It found comments that said more than their formulas: that any wave there would be foreign to ordinary gravity (matter has waves of its own); that the helper and the flux are fixed wholly (only the helper's spreading, and the flux where the push acts); that the four numbers of the box are all free (the action ties them); that a state can be read off without knowing the clock's slices. All of this was mended, and the control F4 was added on its advice.
- A few tools about sums round a circle compile. **None of H1, H2, H3 was proved when this was committed, nor were F1 to F5 proved false.**

## 5. What no word here says

- **Not that the theory is right.** The three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **No win over ordinary gravity:** the most that can come out is that in such worlds this action hides nothing that ordinary gravity does not have.
- **Only worlds made of flat sheets,** and only those that stay so. For other worlds later times stay open.
- **Not that such worlds exist** beside the uniform universe, nor that any of them has a push. The statements are about any that do.
- **Not stability.** H1 speaks of motions that are the same at one moment, H2 of motions with the same matter and the same box.
- **Not beyond the limits,** not for streams that have folded, not for gas with pressure or light.
- **How near "near" is in H2** is not said, and a second world further off is not excluded.
- Lean checks the proofs, not the reading of the action.

Expected, written now: H1 0.8, H2 0.8, H3 0.97 if H1 and H2 hold; F1 to F5 false 0.97.

Termination line: LCC15; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
