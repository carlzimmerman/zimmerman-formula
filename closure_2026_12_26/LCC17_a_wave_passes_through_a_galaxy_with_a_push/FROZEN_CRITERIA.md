# LCC17: a gravity wave passes through a weak galaxy with a working push. Frozen before any proof

**Why.** For the action on record since 2026-12-26 it is proved in Lean that a small ripple around a weak galaxy at rest has no start of its own besides the shape of space and matter (LCC16, S4). That says there is no more than one such ripple for each start. Whether there is a gravity wave around a galaxy with a push at all was not proved: LCC14 wrote out a wave with no galaxy, LCC16 a galaxy with a push and a ripple that is no wave (calm charge that turns). We know no closed form for a wave in such a galaxy. So this lane asks for a proof that there is one.

**What "passes" means here.** At the time 0 the ripple of the shape stands in the shell where the push works, and the arrow of the push's flux ripples with it. Within every distance from the middle the ripple fades in the past and in the future (S1). Its store is above zero and kept, and within every distance it goes to zero (S2). So it comes from far away and goes far away.

**How it comes and goes.** From all sides at once: it closes in on the galaxy, goes through the middle and out again on all sides, and its shape at the time -t is its shape at the time t. It is no beam that crosses from one side to the other. It is about 3 to 6 units long, while the matter of this galaxy reaches out to 3.4 units; with the galaxy's scale (a unit is about 13 kpc on the alt footing, 16 kpc on the canonical one) that is 40 to 100 kpc, far longer than any wave an instrument has caught.

**Statements:** [LCC17_Statement.lean](LCC17_Statement.lean).

| | What it says | Expected |
|---|---|---|
| S1 | There is a weak galaxy with a working push (LCC16's conditions, word for word) and a gravity wave that passes through it, its shape made of swings of 1 to 2 radians per unit of time | 0.85 |
| S2 | One such wave has a store above zero, the same at all times; what of it is within any one distance goes to zero in the past and in the future; the motion of matter against the slices holds at most a millionth of it at every time | 0.75 |
| F1 | false: the shape of space never ripples around a weak galaxy with a working push | 0.85 |
| F2 | false: where the push works, the arrow of its flux never ripples | 0.85 |
| F3 | false: a ripple of the shape that is in the shell once comes back there again and again, however late, with some strength | 0.85 |

That F1 to F3 are false follows from S1 in a few lines each; they are no further evidence.

**How it is to be proved.** A ripple of one shape round one axis is told by functions of the distance and the time. For one swing q these solve a set of ordinary equations in the distance. They are turned into sums from the middle outward (or from far inward) around the wave of empty space; what the galaxy adds is so small that going round and round settles. That gives a solution for each q from 1 to 2 that is regular in the middle and changes evenly with q. One swing alone fades too slowly far out (its slopes as 1/r); the sum over q, with weights that vanish at both ends, fades at least one power faster, and fades in time at every place. Then it is shown that this sum solves the action's equations for every change that keeps the names.

**Rules.**
1. Nothing in the statement file or this file is changed after the freeze. A statement that turns out false or cannot be proved is reported as such.
2. Proofs in Lean 4 with the pinned Mathlib, only the axioms propext, Classical.choice, Quot.sound, no `sorry`. Rebuilt from source by one program at the end; wrong proofs and changed frozen texts must be refused.
3. F1 to F3 count as refuted only by a proof of their negation.
4. If S1 is proved and S2 is not, the result is S1, and the page may say only that the wave fades nearby in the past and in the future, not that it comes from far away and goes there.

**Known before the freeze.** The 12 checks of [lcc17_known.py](lcc17_known.py) pass on the run whose output is stored; with wrong formulas put in on purpose 7 of them fail. Five pass all the same and do not test the formulas: that the wave is in the shell, that it fades far out, that none of it is left, that matter moves little, and how much the galaxy changes the wave.

The galaxy is so weak that most checks cannot see its own terms. Two can: (a), by exact fractions, that the six equations used solve the action's equations at a place; and one of (b), in a galaxy made 100,000 times as deep, that the sums solve those six equations with every term of the galaxy, and do not when two of its terms are wrong. The action's equations in (a) were typed by hand; only the proof in Lean ties them to the action itself.

By these numbers the galaxy changes the wave by 7.5 millionths within r = 4 and by 24 millionths beyond r = 20, where its delay adds up; matter's motion against the slices is far below a millionth of the store; and the same start run forward in time by another method gives the same wave to 1 part in 10,000. One check failed at first because slopes were taken too roughly; they are now taken with five points, and no pass line was loosened for it. An earlier plan (a wave that starts in the shell, near any start of one kind) was dropped before the freeze for this one, which says more plainly what a passing wave is and needs no wave of very short length.

**An independent reader** (another model run, which saw the files and not my reasons) read a first version before this freeze, compiled it, and summed the store in Lean's own form by another program: it stays the same to 2 parts in 10,000. It found no false or empty statement and 12 faults, all mended: "passes through" did not say that the wave comes from all sides; F3 was false for a silly reason (it asked for strength at every moment, and any swing passes through zero); the checks could not see the galaxy's own terms; and nine places where words said more than formulas. After that I changed two things it has not seen: `Leaves` asks only that a thing fades, no longer how fast, and the drift's slopes are among what must fade.

**What it will not say, however it comes out.** That there is a wave for every start, from one side, or of every length; how a galaxy bends or slows a wave; what the wave does to the galaxy to second order; that a galaxy is steady; that the galaxy written out looks like one in the sky (the law of galaxies holds in it only between r = 1 and 2, its ordinary matter is held by hand, and it does not solve the equations of size and shape); that a wave tells this theory from ordinary gravity (nothing here shows that it does); that the push's size or potential ripples (in the wave shown only the arrow of its flux turns, as space does); that the theory is right. **The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** G8 stays NOT DECIDED.

Termination line: LCC17; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
