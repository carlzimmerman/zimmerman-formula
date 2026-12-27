# LCC16: a weak galaxy with a push, written out, and a ripple around it; and LCC14's theorems for the ripples they were meant for. Frozen before any proof

**Why.** LCC14 proved that small ripples around a weak galaxy at rest have no start besides the shape of space and matter, and that none grows faster than matter can fall. Two things were left. (1) No weak galaxy with a push, and no ripple around one, had been written down in Lean. (2) Found while writing one down: LCC14's condition for a ripple (`Around`) is too strict. It fixes how places are told (`across`) and still asks the action to stand still under changes that tell them otherwise. A galaxy at rest whose matter is held by something not written down does not solve all its equations, and there this comes to three equations too many.

**How bad, by numbers** ([lcc16_known.py](lcc16_known.py), part (d)): in LCC14's own box 266 ripples keep the names, as many as two waves and matter need, and none of them meets LCC14's condition. The fields of that box are drawn at random and solve none of their own equations. In boxes whose fields solve the clock's own equation the 104 ripples that run like light still miss it, by about 1e-5 and by second order in the depth: little, but the condition is exact, so they are shut out. LCC14's own count (its part (c)) did not show it, since it changed the shape only in ways that keep the names. Around a cloud in flat space a gravity wave that leaves matter alone does meet the condition; ripples in which the cloud gathers do not (S6). LCC14's theorems are true as proved; they speak of too few ripples.

**Statements:** [LCC16_Statement.lean](LCC16_Statement.lean).

| | What it says | Expected |
|---|---|---|
| S1 | There is a weak galaxy with a working push that solves its equations for clock, push and flux and in part of which the push carries the calm charge; around it there is a ripple: the calm charge turns and drags the slices along | 0.9 |
| S2 | Every ripple of LCC14 keeps the names in the new sense | 0.95 |
| S3 | A ripple that keeps the names has a store that is kept | 0.9 |
| S4 | Two such ripples with the same start of shape and matter are the same | 0.9 |
| S5 | None keeps growing faster than twice the pace at which matter falls together | 0.9 |
| S6 | Around a cloud in flat space LCC14's condition ties the clock's ripple to the cloud's density, so it was too strict | 0.85 |
| F1 | false: the two waves alone fix the drift, around galaxies with a push | 0.9 |
| F2 | false: a ripple's sum never passes 12 times what it was | 0.85 |

**Rules.**
1. Nothing in the statement file or this file is changed after the freeze. A statement that turns out false or cannot be proved is reported as such.
2. Proofs in Lean 4 with the pinned Mathlib, only the axioms propext, Classical.choice, Quot.sound, no `sorry`. Rebuilt from source by one program at the end; wrong proofs and changed frozen texts must be refused.
3. LCC14's page gets a correction whatever comes out here. Its frozen files stay as they are.
4. S3 to S5 count as LCC14's theorems repaired only if all three are proved for `Kept`, and S2 with them.

**Known before the freeze.** All 12 number checks of lcc16_known.py pass on the run whose output is stored; run with wrong formulas it fails. Part (d) was wrong three times before: a pass line set by a guess, the tides on moved matter left out (as in LCC14's part (c)), and random fields called a galaxy. The first run with wrong formulas passed all lines, because the switch did not reach the worker processes; mended. S6 was worked out by hand and by whole-number algebra ((e)) before it was written as a statement.

**An independent reader** (another model run, which saw the files and not my reasons) looked for faults before this freeze. No formula was found false. It found 13 faults, most of them words that said more than the formulas; all are mended here, except that two stay as limits: the galaxy obeys the law of galaxies only between r = 1 and 2, and `Kept` depends on the choice of names.

**What it will not say, however it comes out.** That there is a ripple for every start; that a galaxy is steady; that the push takes part in the ripple written out (it does not); that the galaxy written out looks like one in the sky (the law of galaxies holds in it only between r = 1 and 2); that the galaxy written out solves the equations of size and shape or says what holds its ordinary matter; that the theory is right. **The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** G8 stays NOT DECIDED.

Termination line: LCC16; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
