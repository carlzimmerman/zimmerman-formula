# LCC13 frozen criteria: does the state of one moment fix its own change, in the action on record?

2026-12-26, on Carl's request (2026-12-26). Committed with [LCC13_Statement.lean](LCC13_Statement.lean) before the main statements were proved. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. What was open

Does the action on record (STA1's push, OWH13's even clock) hide a motion of its own, beside gravity's two waves and the motion of matter? So far:

- [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md): no, among **small and short** ripples. [LCC12](../LCC12_the_open_proofs_for_the_action_on_record/RESULT.md): no, among small ripples of the even universe, of any length.
- [OWH15](../OWH15_one_answer_proved/RESULT.md) and [OWH16](../OWH16_a_state_told_by_two_pairs/RESULT.md): **at one moment**, space, bending and matter leave one push and one clock; and what is free of space and bending is two pairs of functions, as in ordinary gravity.
- Argued by hand only: that this **stays so in time**, for motions that are not small. The new fields (push, helper, even numbers) could start with nothing free and still leave the next moment open. This lane is about that.

**Not blind:** the argument was worked out by hand before this page.

## 2. The targets, in words

A **motion** is any set of all fields, in a box with glued sides, at which the action is stationary under every smooth change inside a bounded piece of space-time, all ten parts of the metric among them. No equation is put in by hand. It need not be small. Its **state** at a moment is: the shape of the slice, how the slice bends, where matter is and how fast it moves. Nothing else.

| | statement |
|---|---|
| **G1** | **the state fixes clock and push:** two motions in the same state at one moment, slices numbered at the same pace, have there the same clock's rate at every place, the same potential of the push, the same flux wherever the push acts, the same even numbers |
| **G2** | **the state fixes its own change:** they also change in the same way at that moment, in shape, bending, places and speeds; and their helpers spread alike. So clock, push and helper have no state of their own |
| G3 | how far it reaches: (a) a slice whose lengths lie between b and q b times those of a flat box of side A has the length C, C^2 = 3/2 q^5 (b A)^2; (b) galaxies, clusters and the mean universe meet the conditions on clock, depth and mass, for either footing |
| G4 | not empty: the expanding universe of cold matter and Lambda is such a motion and inside at all times; whatever is in its state at one moment has no push there and changes as it does |

**The conditions** (`Reach`, `Shallow`): the slice expands at least as fast as Lambda alone would make it; the clock's rate varies by less than half; the push's potential is shallow (eight times it is less than the clock's rate); there is rest mass, more of it than the push's potential times calm charge, and than a term with (a0 threshold depth)^2; for the clock also a length of the box, C, with C times depth at most about half of c/H. At a cluster's depth, 1e-4 c^2, that is 5000 c/H.

## 3. What counts

- **PROVED:** G1 to G4 as frozen, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. G1 alone is less than was asked. A statement found false is said to be false; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false** (F1 to F3): the slices need not be numbered at the same pace; the helper itself is fixed, not only its spreading; shape and matter are enough without the bending.
- At the end wrong proofs and single changes of the frozen text are tried; each must be refused.

## 4. Done before this page was committed

- [lcc13_known.py](lcc13_known.py) holds the formulas behind the argument against finite differences of the action's own density ([output](lcc13_known.out)); with three formulas made wrong it fails three times ([output](lcc13_known_MUTATE.out)). It shows the statements to be likely true. It proves nothing.
- **An independent reader** (a second agent with no part in the draft) attacked the statements. It found nothing false, empty or circular. It found words that said more than their formulas, and one rule of smoothness stricter than its comment said: the draft asked two continuous slopes of matter's places, which leaves out calm matter that grazes the edge of a push. All of this was mended. By its own algebra it checked every field equation with the push on (worst relative difference 9e-11) and the identity G2 rests on (12 digits), and by numbers that the conditions ask 5 to 9 times more mass than is needed.
- **This page does not come before every proof.** To test the statements the reader wrote Lean proofs of G3 (b), of G4 from G2 and G3, and that F1 to F3 are false given G3; they compile for the draft. The facts about the push law and the first change of the action that G1 and G2 will rest on were also proved already. **G1, G2 and G3 (a) were not proved when this was committed.**

## 5. What no word here says

- **Not that the theory is right.** The three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **No win over ordinary gravity:** the most that can come out is that this action hides nothing that ordinary gravity does not have.
- **Not that motions with a push exist.** The statements are about any that do. The example of G4 has no push.
- **One moment.** That two motions with one state stay together at all later times does not follow from equal first changes alone, and is not claimed. Nor is stability.
- **Not beyond the conditions.** Neutron stars and black holes are outside them. That the statement fails there is not said either.
- **Matter means cold streams that have not folded.** Gas with pressure, light and stars' insides are not in here.
- Lean checks the proofs, not the reading of the action.

Expected, written now: G1 0.9, G2 0.75, G3 0.95, G4 0.95 if G2 holds; F1 to F3 false 0.97.

Termination line: LCC13; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
