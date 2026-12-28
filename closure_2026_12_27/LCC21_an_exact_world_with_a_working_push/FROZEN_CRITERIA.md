# LCC21 frozen criteria: an exact world with a working push, written out in Lean

2026-12-27, on Carl's request (2026-12-27). Committed with [LCC21_Statement.lean](LCC21_Statement.lean). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

**This page comes before the proofs.** When it was committed, no target below had been proved. The world had been found and tested by numbers.

## 1. What was open

The earlier Lean pages on the action on record (LCC13, LCC15, LCC18, [LCC19](../../closure_2026_12_26/LCC19_across_the_moments_when_the_push_sets_in/RESULT.md), [LCC20](../LCC20_what_joins_the_two_sides/RESULT.md)) say what holds for every world that the action allows. None of them wrote out a world in which the push acts. So a reader could fairly ask whether there is any.

**The question here:** write one out by formulas, with the full equations of gravity and nothing dropped as small, and prove that the whole action allows it.

## 2. The price, said first

- **Lambda is below zero** in it. In nature it is above zero.
- **In this world the threshold rises with the mean charge at least 1/om^2 times as steeply as in proportion:** a million times or more. That much is this world's price, not shown to be needed. W3 is to prove that more than the power 2/3 is needed when Lambda is not above zero. The record's own rule rises at most like the square root. So with the record's kind of rule and Lambda not above zero, no push would act in any world at rest that fits a box with glued sides, whatever the shape of its slices, if its mean charge is above zero. A lone body in endless space is not covered.
- **The matter is fitted in.** How much rest mass and calm charge lies at each height is chosen so that all stands still. A little matter runs along the sheets in four cold streams, because the action has no gas with pressure. The threshold's rule, Lambda, the size of the box and the matter are chosen anew for each depth om.
- **It is a box of endless flat layers,** repeated on all sides, not a lone body.
- **Pull and push in it are weak:** the clock's rate varies by at most a thousandth, and by hand the push is on the first stretch of its rule, below the stretch that gives the law of galaxies.

So this is a proof that the equations can hold together with a push at work. It is not a picture of our universe, nor a world of the record's own threshold rule.

## 3. The targets, in words

| | statement |
|---|---|
| **W1** | **there is an exact world with a working push**, for all G, a0, eps and threshold values above zero and every depth om up to 1/1000 (the clock's rate varies by at most the share om, and by at least a third of it): flat sheets, nothing changes with time, the whole action is stationary at all times under every change of every field; the push acts in two layers per box and nowhere else; matter with rest mass and calm charge rests at every place, and in the layers gravity's pull on it and the push on it are not zero and cancel |
| W2 | for eps up to 1 the world lies within the limits of LCC13's theorem: every motion of the same stuff in the same state at one moment, numbered at the same pace, has the same clock's rate and the same push there, and changes at that moment as this world does: only the streams run on |
| **W3** | **the price, for boxes of any shape:** where the spreading of the slices does not change, Lambda is not above zero and the push acts somewhere, the threshold rises more steeply than the mean charge to the power 2/3; so with a threshold whose square is a constant plus a multiple of the mean charge no push acts there |
| F1, to be false | in a world at rest no push acts |
| F2, to be false | there is a motion in which the push acts everywhere on a slice |
| F3, to be false | with Lambda not above zero, a world at rest with a push that acts can be had with a threshold that does not read the mean charge |

## 4. How the world was found, and tested before the freeze

- With flat sheets the equations leave enough free choice to give the clock's rate, the push's potential and one more function by hand, and to solve for all else without any differential equation. The formulas use only sines, cosines, one exponential, one square root and one cut-off.
- By numbers: every equation of the action (ten parts of the metric, all other fields, the force on each kind of matter) was tested on a sister of this world with a program that takes nothing from the derivation but the action and the first stretch of the push's rule. All hold to the accuracy of the slopes. The world as it is to be proved was then tested for its balance of forces and its signs, for eps from 0.0001 to 1000 and om from 0.000001 to 0.001.

## 5. Done before this page was committed

An independent reader attacked the draft. No target was found false or empty, no altered statement true. Mended after it:

- In the draft om was only a ceiling: a world with no depth to speak of would have met it. Now the clock's rate must also vary by at least a third of om.
- In the draft nothing asked that the streams run or are there at all. Now both are asked.
- Eight sentences said more than their formulas, among them that no world at rest of any shape could have a push (it holds for boxes with glued sides), and that the steep threshold is needed (only the power 2/3 is).

## 6. What counts

- **PROVED:** W1 to W3 as they stand, F1 to F3 refuted, no `sorry`, only Lean's three standard axioms, every file they rest on compiled again from source in an empty folder, accepted by Lean's own second checker.
- **PART PROVED,** with the names of those that are missing. If W1 is missing, the page says in its first line that no exact world with a push has been written out.
- **FAILED,** if W1 turns out false. That is then said in the first line.
- A statement found false or empty is said to be so; a corrected one stands beside it under a new name.
- Single changes of the frozen text and wrong proofs are tried at the end; each must be refused.
- An independent reader attacks proofs, words and page. What is found is printed, and mended with a date.

## 7. What no word here will say

- Not that such a world came about, or could; not that it is steady against small changes, nor "stable".
- Not that the law of galaxies holds in it.
- Not that the theory is right. The three failures on record stand (small satellites, the Milky Way, galaxies in clusters).
- No win over ordinary gravity. Not "the first" of its kind.
- Lean checks the proofs, not the reading of the action.

Expected, written now: W1 done 0.8; all of it done 0.7; a statement found false or empty 0.05; the next reader finds at least one sentence that says more than its formula 0.7.

## Corrected after the commit (2026-12-27)

Added after the proofs; nothing above was changed, and no formula of the frozen statements. A second reader attacked the proofs, their words and the result page. They found no proof broken, and nothing false, empty or circular in W1 to W3 and F1 to F3. But these words, above or in the statement file, are wrong, say more than the formulas, or leave something out:

1. **`ways` asks more than was meant.** The entry says "there is r > 0", and Lean reads this r as a whole number, because nothing in the line says otherwise. Meant was any pace above zero. The world as it was found runs at the pace 1/2; the same world with its time numbered twice as fast has the pace 1 and meets the entry exactly as frozen. Slices can be numbered at any pace, so nothing about the world is won or lost by it. That the pace is a number above zero, as was meant, follows (`ways_meant` in [LCC21_Beside.lean](LCC21_Beside.lean)). The first reader missed it too.
2. **"That much is this world's price, not shown to be needed"** (section 2, and the head of the statement file). Since then it is shown for flat sheets at rest, with the least that is needed (`flat_price`): the threshold must rise more steeply than in proportion to the mean charge, and the weaker the push beside the rest mass, the more steeply. For small eps the world written out here is about as steep as that asks, for large eps far steeper.
3. **"By hand, for flat sheets at rest and any Lambda, the push can act only if the threshold rises more steeply than in proportion"** (statement file). That is right, and now proved. But where Lambda is not below zero it is empty: such a box then holds neither rest mass nor an acting push (`sheets_below` in [LCC21_Below.lean](LCC21_Below.lean)). For worlds at rest of any other shape a known theorem says the same (not proved in Lean here). So what W3 is silent about, Lambda above zero, matters only for slices that spread.
4. **"With the record's kind of rule"** (section 2; "with such a rule" at the head of the statement file). W3 (b) asks that the rule's constant and its multiple are not below zero. In the record's rule the constant stands for Lambda's share today, which is above zero. If it followed Lambda, it would be below zero in such a box; W3 (b) does not cover that.
5. **How fast the streams run is left out.** By the local clock and the local lengths it is about half the speed of light. "Cold" means only that the matter of one stream has one speed at each place, not that it is slow.
6. **How large Lambda is, and how much calm charge there is, are left out** of the price in section 2. With the record's threshold and eps Lambda has, at a depth of 1/1000, some 220 times nature's size on the canonical footing and some 320 times on alt, with the other sign, and more at smaller depths (by hand). The calm charge is 4 + eps times the rest mass (by numbers); for nature LCC13 takes it as at most equal.
7. **"Only sines, cosines, one exponential, one square root and one cut-off"** (section 4). There are three square roots, two cut-off shapes and a few integrals over the box. And besides the three functions one more thing is chosen by hand: how the flux turns round outside the layers, where the push is silent.
8. **"By hand the push is on the first stretch of its rule"** (section 2, and the statement file). That is proved. By hand is only that the law of galaxies belongs to the next stretch.
9. **F1 and F3 speak of worlds made of flat sheets** (`Rests`). The words above, and those beside F1 and F3 in the statement file, say only "a world at rest".
