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
