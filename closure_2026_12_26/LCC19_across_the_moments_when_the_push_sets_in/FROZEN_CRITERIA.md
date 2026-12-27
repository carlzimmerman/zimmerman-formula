# LCC19 frozen criteria: across the moments at which the push sets in. Does one moment's state still fix the whole course, if the push switches on in between?

2026-12-27, on Carl's request (2026-12-27). Committed with [LCC19_Statement.lean](LCC19_Statement.lean). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0, threshold and eps, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

**Read this first.** This page does not come before the proofs. When it was committed, drafts of all proofs had compiled against this very text on the author's computer. What it fixes is the wording, what counts, and the checks that are still to come (section 3). A Lean proof cannot be bent to fit as a fit to numbers can; what can go wrong is that a statement says less than its words, and that is what is still to be attacked.

## 1. What was open

[LCC18](../LCC18_flat_sheets_and_one_gravity_wave/RESULT.md) and [LCC15](../LCC15_worlds_made_of_flat_sheets/RESULT.md) proved, for worlds made of flat sheets of matter in the action on record, that the state of one moment fixes the whole course before and after. Their motions had to have two continuous slopes in time in the clock's rate and the helper. By hand, a world in which the push sets in does not have the second one at that moment. So the proofs did not lead from the push's silent time into its acting one, and the page of LCC18 said so.

**The way across:** ask for one continuous slope only, for clock's rate and helper, and prove everything again for this wider class.

## 2. The targets, in words

A **motion** here is a story of the fields for which the action on record is stationary under every smooth change of every field, all ten parts of the metric among them, at all times asked for, **the moments at which the push sets in or ends too**. No equation is put in by hand. How smooth: clock's rate, helper and the push's potential have one continuous slope, the shape two; the rest is LCC13's list word for word.

| | statement |
|---|---|
| X0 | LCC13's motions are among these |
| **X1** | **one state, one course, across such moments too:** two worlds of flat sheets (one kind of gravity wave let in) of the same stuff, in the same state at one moment, numbered at the same pace, are one at all times before and after, as long as the first stays within the limits. In between the push may set in, or spring up, die out, split or join in layers |
| **X2** | nothing is left beside the matter, the box and that wave, near a given world; also if the moment is one at which the push sets in |
| **X3, X4** | the wave's equation holds at such moments too, and the push does not start that wave by setting in |
| X5, X6 | the universe that parts, and LCC15's worlds without a wave: the same for the wider class |
| **X7** | **the push sets in at the same moment and the same places** in two worlds as in X1. If they are in the same state while the push is silent everywhere, that state already leaves no choice of when and where it sets in |
| X8 | in every motion of any shape, the bending of the slices and the helper's spreading have one continuous slope, though the class does not ask for it |
| X9 | the state of one slice fixes clock, push and even numbers there and the rates of all, at such a moment too, for any shape |
| **X10** | **nothing is put in at such a moment:** if the action is stationary under all changes that vanish near finitely many moments, and the fields are as smooth as asked, it is stationary under all changes |

X1 to X6 are LCC18's H1 to H6 and LCC15's H1 and H2, letter by letter; [same_words.py](same_words.py) checks that.

**The conditions** are those of LCC18: for X1, X2, X6 (b), (c) and X7 (b) LCC13's limits (`Reach` and `Shallow`) on the first world; all charge is carried by matter with rest mass; the threshold, as a function of the charge, has two continuous slopes where it is read. X9 asks for `Reach` alone. X3, X4, X7 (a), X8 and X10 ask for none of these.

## 3. What counts

- **PROVED:** X0 to X10 as they stand here, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source in an empty folder, and the result accepted by Lean's own second checker.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false:** F1 to F7 are LCC18's; F8 says that the class is not wider at all.
- At the end single changes of the frozen text and wrong proofs are tried; each must be refused.
- **A second independent reader,** who has not seen the draft, attacks statements, words and numbers. What the reader finds is printed, and mended with a date where it can be.

## 4. Done before this page was committed

- **By hand:** how smooth such a world is where the threshold is reached at single heights. A time s after the moment the layer is as wide as sqrt(s), what it adds to clock's rate and potential goes like s^(3/2), to shape and places like s^(5/2).
- **By numbers:** [lcc19_switch.py](lcc19_switch.py) follows two such worlds from 0.02/H before the moment to 0.02/H after it ([output](lcc19_switch.out), 18 of 18 lines pass). It finds the powers 1.49 and 1.50 for clock's rate and potential, 2.45 to 2.50 for shape and wave, and that the action does not change to first order across the moment. With the wave's beat made wrong 9 of 18 lines fail ([output](lcc19_switch_WRONG_BEAT.out)), with the threshold one per cent too high 4 of 18 ([output](lcc19_switch_WRONG_THRESHOLD.out)). It is a check, not a proof, and does not measure how the helper grows.
- **A first independent reader** attacked two drafts of the statements. No statement was found false or empty. In 22 places a comment said more or less than its formula; all are mended. X7 and X8 were not in the first draft; X10 was then about one moment and is now about finitely many. The reader found and proved that F8 is false.
- **Drafts of all proofs compiled.** One theorem of LCC13 does not carry over by the same argument and is not asked for: that two slices known to agree only in the bending without the helper's part change alike (its G2, and with it G7).

## 5. What no word here says

- **Not that a world crosses such a moment.** That is known by numbers only.
- **Not that every crossing world is as smooth as is asked.** Where the threshold is reached along a whole stretch of heights at once, or where the edge of a layer rides for a while with the same charged bits, it is in general not, by hand. Such worlds are in neither class.
- **Not that the theory is right.** The three failures on record stand (small satellites, the Milky Way, galaxies in clusters). Nothing here touches kappa, 5.41, the threshold or eps, which are put in by hand.
- **No win over ordinary gravity,** which has no push and whose worlds of this kind should behave alike.
- **Later times only for worlds made of flat sheets** with straight axes that stay so, with one of gravity's two kinds of wave, running along the height. For all other worlds they stay open.
- **Not stability,** not anything beyond the limits, nor for streams that have folded, for gas with pressure or for light.
- Lean checks the proofs, not the reading of the action.

Expected, written now: the rebuild and the second checker accept all of it 0.97; a statement is found false or empty 0.03; the second reader finds at least one sentence that says more than its formula 0.7.

Termination line: LCC19; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.

---

# Second set, 27 December: the later moments too

Committed with [LCC19_Statement_2.lean](LCC19_Statement_2.lean). **This part does come before its proofs:** when it was committed, nothing of Y0 to Y3, G1 or G2 had been proved; two estimates for sums round a circle and a few lines of calculus had been written.

## Why a second set

The first set is proved, rebuilt from source and accepted. But a third independent reader found, by hand, that it does not lead as far as this page says. The author's own numbers agree with the reader.

- **Out of silence it holds.** Where the push first sets in, a world is as smooth as the first set asks, and so also where it ends into silence.
- **Once the push acts somewhere, in general it does not hold.** Where a further layer springs up, dies out, splits or joins another, or where a peak of the flux passes the other corner of the push's rule, the helper's spreading changes like the square root of the time and lengths like its 3/2 power. The first set asks for one slope of the first and two of the second.
- **So the words in section 2, "spring up, die out, split or join in layers", say too much.** X1, X2, X5 (b) and (c), X6 and X7 (b) lead in general from silence up to the next such moment. On the numbers on record that is near: the other corner is reached when the flux is 0.3 per cent above the threshold. The reckoning in section 4 (shape like s^(5/2)) is right out of silence only. The proofs are not touched by this, only what they are good for.

## What is asked now

Certain moments are set apart; they must not pile up. Between them a world is a motion as in the first set. At them nothing is asked of the action. Instead the fields must **pass**: shape, k_ij (how the slice bends, the helper's part taken off), clock's rate, push and even numbers, with their slopes in space, and the places and speeds of matter come to the same from before and after. How fast the shape changes may jump, but not without bound.

| | statement |
|---|---|
| Y0 | the first set's motions are among these worlds, and moments may be added to those set apart |
| **Y1** | **one state, one course, across all such moments:** two worlds of flat sheets (one kind of gravity wave let in), in the same state at one time that is none of these moments, are one at all other times before and after, and meet at the moments themselves |
| **Y2** | **the push sets in at the same moments and places in both,** also when it acts elsewhere already |
| Y3 | nothing is left beside the matter, the box and that wave near a given world; the other world may have such moments of its own |
| G1, to be false | "k_ij need not pass" |
| G2, to be false | "this class is not wider than the first" |

The conditions are those of X1, X2 and X7 (b). At a moment set apart, the limits are asked without the entry on how fast the slice grows.

## What counts, and what is not said

As in section 3, with Y0 to Y3 for X0 to X10 and G1, G2 for F1 to F8. If one of them is not proved, that is said by name, and the first set is published with the narrow words above.

- **Not said: that a world with a push is of this kind.** By hand and by numbers such worlds pass in this way at four kinds of moment (out of silence, a further layer, the other corner, a whole stretch of heights at once). That program is made public with the result.
- **Not said: that the action is stationary across such a moment.** That it is so is known for smoother worlds only (X10). In ordinary gravity "shape and k_ij pass without a jump" is the usual condition for joining two pieces of space-time with nothing in between; that it means the same here is not proved.
- Not said again for this class: the wave's own statements X3 and X4. Shut out: moments that pile up, edges that ride for a while with the same charged bits, streams that fold.

A fourth independent reader attacked the draft of this set. No statement was found false. Mended after it: Y3 allowed the other world no moments of its own; the second half of Y0 was missing; four comments said too much.

Expected, written now: Y0 to Y3 proved and G1, G2 refuted, accepted by the rebuild, 0.8; a statement found false or empty 0.04; a further reader finds at least one sentence that says more than its formula 0.6.

---

# Corrected after the two commits, 27 December

Five readers compared these words with the formulas and the proofs with the words ([result](RESULT.md)). No formula is changed, and the text above stands as it was committed. Where it says too much or too little, this holds instead.

**First set**

1. **X9, "the rates of all": false.** The state of one slice, told by shape, usual bending, places and speeds, fixes clock, push where it acts and even numbers on that slice; that the helper spreads alike; and how fast shape, k_ij, places and, where there is rest mass, speeds change there. It does not fix how fast clock, push or even numbers change. For the clock's rate that is false by numbering alone (LCC13's F6). Both motions must be numbered at the same pace there. That (b) asks for less than LCC13's G6 is true for these rates only; the rest of G6 never asked for `Shallow`.
2. **X1 and X7, "no choice":** among worlds of this kind alone: made of flat sheets at all times asked for, as smooth as `Fits` asks, numbered alike, the first within the limits. A course from the same state that is less smooth, or that does not stay flat, is not shut out. The same goes for Y1 and Y2 with `Passes`.
3. **X8:** for the usual bending there was nothing to prove; it follows at once from what the class asks. New are the helper's spreading and k_ij.
4. **X10, "nothing is put in":** nothing beside what `Fits` asks. That does say something: that bending and speeds do not jump. A world that turns at the moment into its own mirror image in time obeys the action before and after it, jumps in no field, and is shut out by this alone. The last sentence of X10's comment, that two motions which join so are one motion, needs one step more: a change of the fields has to be cut in two at that moment. It is now proved too, beside the frozen text: `join` in [LCC19_Join.lean](LCC19_Join.lean).
5. **"The statements hold for every G > 0, a0 > 0, threshold and eps":** for every G > 0 and a0 > 0. X1, X2, X6 (b), (c), X7 (b) and Y1 to Y3 ask that eps is at most 1 and that the threshold has two continuous slopes where it is read. X5 asks for both, and for Lambda > 0, lam = 0, some rest mass, and charge carried by it.
6. **"At single heights":** out of silence the push cannot set in at one height alone. The pull, summed round the glued box, is zero, so at least two layers spring up at once, one in which the flux points up and one in which it points down (by hand; so it is in both worlds of the program).
7. **By numbers, not printed in section 4:** places grow with the powers 2.49 and 2.67, speeds with 1.49 and 1.69; by hand 2.5 and 1.5. Of these two the program only asks that they lie above 2.4 and 1.4. Why the second world's are larger is not settled.
8. **"Such worlds are in neither class":** in general. That none of them is, is not shown.
9. **Left out in section 5.** Not compared in any statement: the helper beyond its spreading, the flux where the push is silent, the vectors Q, Z, Xi, and the places of bits without rest mass. That a world with a push that acts is in the class is not shown in Lean; the example that refutes F8 is a universe without a push, numbered otherwise. The box has glued sides. And both worlds have to be numbered at the same pace at all times: that this can always be done is asked, not proved.
10. **[lcc19_switch.py](lcc19_switch.py) was changed after its commit:** a line that fails now says that nothing is shown (it used to print the words of a pass), and the head says what the program does not see. The right run came out byte for byte as before, the two wrong runs but for these words. Six of its 18 lines fail in neither wrong run.
11. **One file of proofs says less than LCC18's of the same name:** [LCC19_p18NearFacts2.lean](LCC19_p18NearFacts2.lean) leaves out that the slope of the clock's rate changes in time at a bounded pace, since this class does not ask for it. Its head now says so. No later proof needs it.

**Second set**

12. **"With their slopes in space":** those are asked of the shape (two), of k_ij and of the clock's rate, and of nothing else. Push and even numbers must not jump; their slopes are not asked for.
13. **"The first set asks for one slope" of the helper's spreading:** it asks for one slope of the helper. That its spreading has one is X8.
14. **"Out of silence it holds",** here and in the head of the second text: where single peaks of the flux reach the threshold. If whole stretches of heights do so at once, the clock's rate goes with the power 1 of the time there too (by hand), and only the second set holds. Section 5 above says as much.
15. **What the programs do not see.** All of them hold the threshold constant, where the theory reads it off the mean charge, and none computes the theory's kap, mu, Q, Z and Xi. That kap and mu pass such a moment is by hand only: mu is charge over volume, and kap changes as the push's potential does. Nor do they look at how the places change from bit to bit; the fifth reader's own program did, and it passes at all four kinds of moment. So "such worlds do pass in this way" is known by numbers for the rest of the list only.
16. **[lcc19_later.py](lcc19_later.py): two of its lines were changed after the first run.** In that run 110 lines passed and 4 failed ([its output](lcc19_later_FIRST_RUN.out)); the program's head says what was changed and why.
17. **"Not said: that the action is stationary across such a moment":** in Lean that stays so. By numbers it is, in one world of each of the four kinds, and is not if k_ij jumps there ([lcc19_across.py](lcc19_across.py)). One line of that program was changed after its first run, too; its head says so.
