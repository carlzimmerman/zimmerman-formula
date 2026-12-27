# LCC18 frozen criteria: worlds made of flat sheets of matter, one gravity wave let in. Does the state of one moment still fix the whole course, and is anything left beside matter, box and that wave?

2026-12-27, on Carl's request (2026-12-27). Committed with [LCC18_Statement.lean](LCC18_Statement.lean) before the main statements were proved. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. What was open

[LCC15](../LCC15_worlds_made_of_flat_sheets/RESULT.md) proved, for worlds made of flat sheets of matter in the action on record, that the state of one moment fixes the whole course before and after, and that near a given world nothing is left beside the matter and at most four numbers of the box. In those worlds the two lengths along the sheets are alike, so that no gravity wave fits in.

This lane lets one in: the two lengths along the sheets may differ from each other. That is room for one of the two kinds of gravity wave that can run along the height. The question is whether clock, push or helper then bring anything of their own beside that wave.

**Not blind:** the equations and the plan of the argument were worked out before this page.

## 2. The targets, in words

A **motion** is LCC13's: the action is stationary under every smooth change of every field, all ten parts of the metric among them, not only under changes that keep the sheets flat or the axes straight. No equation is put in by hand.

| | statement |
|---|---|
| **H1** | **one state, one course:** two such worlds of the same stuff in the same state at one moment (shape, how fast it changes, places and speeds of matter with rest mass), numbered at the same pace, are one at all times before and after, as long as the first stays within LCC13's limits |
| **H2** | **nothing beside the matter, the box and that wave, near a given world:** around such a world, within the limits at a moment, there is an eta > 0 such that every other one of the same stuff with the same matter (places and momenta), the same box and the same wave (two functions of the height) that lies within eta of it is the same, then and later |
| **H3** | **that wave is a gravity wave:** it runs at the pace of light, and neither matter nor push nor clock stands in its equation except through the lengths and the clock's rate. No limits are asked for |
| **H4** | **it does not start by itself:** if the two lengths along the sheets are in one proportion everywhere at one moment and grow equally fast there, they are in that proportion at all times. No limits are asked for |
| H5 | not empty: a universe of cold matter and Lambda whose two lengths along the sheets grow unequally is such a world, within the limits at all times after its start, and H1 and H2 hold around it. **It is the same at every height, so no wave runs in it** |
| H6 | without the wave these worlds are LCC15's, and the same box means the same there |

**The conditions:** for H1 and H2 LCC13's `Reach` and `Shallow` (H1: at every time asked for; H2: at the one moment); all charge is carried by matter with rest mass; the threshold, as a function of the charge, has two continuous slopes where it is read. H3 and H4 ask for none of these.

## 3. What counts

- **PROVED:** H1 to H6 as frozen, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false:** F1 (in H2 how fast the two lengths part need not be given), F2 (in H2 their ratio need not be given), F3 (in H1 the mean of the two rates is enough), F4 (these worlds are all LCC15's), F5 (matching the numbering at one moment is enough), F6 (the helper itself is fixed), F7 (in H4 the proportion alone is enough).
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc18_known.py](lcc18_known.py) checks by computer algebra, against the action's own density, the equations of such a world, the identity between two slices that the plan rests on, and how the wave's two halves are carried up and down ([output](lcc18_known.out), 13 of 13); with one number made wrong in every line, every line fails ([output](lcc18_known_MUTATE.out)). It shows the plan to be sound. It proves nothing.
- **An independent reader** (a second agent with no part in the draft) attacked the statements by hand. It found no counterexample. It found comments that said more than their formulas, all mended: what is the same at every height is the shape of the box and not a wave, so the box has up to six numbers, not four; the example H5 has no running wave; H4 says what it says only for worlds that stay of this kind; and several of LCC15's own caveats were missing.
- LCC15's estimate for two slices was carried over to families with a wave, and those twelve files compile. **None of H1 to H6 was proved when this was committed, nor were F1 to F7 proved false.**

## 5. What no word here says

- **Not that the theory is right.** The three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **No win over ordinary gravity:** the most that can come out is that in such worlds this action hides nothing that ordinary gravity does not have.
- **Not that a world with a running wave exists.** The statements are about any that does.
- **Only one of gravity's two kinds of wave,** only along the height, only with axes that do not turn, only in worlds made of flat sheets that stay so. For all other worlds later times stay open.
- **Not that any of these worlds has a push.**
- **Not stability.** H1 speaks of motions that are the same at one moment, H2 of motions with the same matter, box and wave.
- **Not beyond the limits,** not for streams that have folded, not for gas with pressure or light.
- **How near "near" is in H2** is not said, and a second world further off is not excluded.
- Lean checks the proofs, not the reading of the action.

Expected, written now: H1 0.75, H2 0.75, H3 0.9, H4 0.9, H5 0.75 if H1 and H2 hold, H6 0.97; F5 and F6 false 0.97; F1, F2, F3, F4 and F7 false 0.8 (they rest on the universe of H5).

Termination line: LCC18; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
