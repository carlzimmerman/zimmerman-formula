# OWH16 frozen criteria: is a state of the action on record told by gravity's two pairs of free functions, with nothing taken to be small in the difference? In Lean

2026-12-26, on Carl's request to prove the other half in Lean. Committed with the [statements](OWH16_Statement.lean) before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; D0 and eps are set by hand. Footings canonical and alt, never pooled. Cold dark energy, never a particle. No data are read.

## 1. What is open

[OWH15](../OWH15_one_answer_proved/RESULT.md) proved half of "the push has no motion of its own": given a slice's shape, its bending and the matter on it, there is one push and one clock. The other half is that gravity itself keeps its two waves with the even clock. [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md) proved that for small and short ripples on any smooth state, [LCC12](../LCC12_the_open_proofs_for_the_action_on_record/RESULT.md) for small ripples of every length in the even universe. Both name what is left: **the count at any size of the ripple.** For that there are [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md)'s argument by hand and its two programs.

## 2. The way

It is York's, of 1971 to 1973, for ordinary gravity on slices of even bending. A slice's metric is told as phi^4 times a shape, and its bending as a free part, a part strained by a vector, and one even number k. Shape (up to other coordinates) and free part have two functions each at every place: that is what a gravity wave is made of. Size phi and vector are not free: the conditions of energy and momentum fix them. New here: the push, whose flux has a free ring part and whose energy stands in the energy condition; the even clock; the even part of the charge and the threshold, which change with the volume.

By hand, before this page:

1. The clock's equation is the change of the energy condition with the size, read the other way round. So the clock's rate is the price of a volume: a state of the action is a slice where the volume cannot change to first order while energy, momentum and charge hold.
2. The energy condition divided by the right power of the ratio of sizes, summed with the clock's rate, gives one inequality, with no smallness of the difference: every other slice with the same shape, free bending and matter that meets energy, momentum and charge has **at least the volume of the state**, and if it is equal it is the same slice.
3. Two states then each have no more volume than the other. So they are one.
4. Three terms have the wrong sign: the expansion against the clock's unevenness, the push's weight, and the change of the threshold with the volume. The first is held by matter's mean density, the others by the shallowness of the push's potential. These are the conditions `Mild`. Because of them the two slices' lengths may differ by a factor q at most, 10 in nature's range. **So "any size" is not what is proved, but any size of the difference up to that factor.**

## 3. Targets

W1 to W7 and the altered F1 to F3 in [OWH16_Statement.lean](OWH16_Statement.lean). In words:

| | |
|---|---|
| W1 | shape, free part and matter's momentum fix the bending |
| **W2** | **the state has the least volume** of all slices with the same given data that meet energy, momentum and charge, and whose lengths differ from its own by less than a factor q |
| **W3** | **one state:** two states with the same shape up to size, the same free bending, the same even bending and the same matter, lengths within a factor q, have the same size, bending, push, flux where there is a push, and the same clock up to its pace if OWH15's condition on the size of the slice holds |
| W4 | the sizes of the conditions: the threshold on record moves slowly enough at all times, past 1 too; lengths up to 10 times longer or shorter are inside |
| W5 | the count for a wave in each direction: two and two |
| **W6** | **they are pairs:** the bending without trace is the momentum of the shape, the even bending that of the volume |
| W7 | there is a state with a push that meets all conditions |
| F1 | altered: the same without matter and expansion |
| F2 | altered: the flux is one as well |
| F3 | altered: energy, momentum and charge are enough without the clock |

## 4. Checks

- `build.py`: everything from source in an empty folder, no `sorry`, Lean's three standard axioms only; wrong proofs refused; frozen text changed in single places, each time the named proof must be refused.
- `owh16_check.py`: York's formulas and the clock's equation against exact numbers (`known`); the range in nature for both footings (`nature`); whole states solved in boxes from four starts far apart (`boxes`); slices with a ring of flux added, whose volume must be larger (`rivals`). Run before this page; all as wanted (`check_*.out`). In the boxes 24 of 24 starts ended, on one state for each of the six boxes; three boxes meet the conditions for lengths 1.2 times longer or shorter, and in the three that do not, two of them far outside and one of those with a threshold of 1.4, the answer was one all the same. That is six boxes, not a proof.
- An independent reader (a model, my reasons not given to it) attacked a first draft of the statements before they were frozen (section 6). A second look at the result comes before the page is published.

## 5. Words

- **PROVED:** W1 to W7 as frozen, F1 to F3 proved false, all checks pass.
- **PROVED FOR LESS:** some fail or hold only for less; named one by one.
- **NOT PROVED:** W2 or W3 is not.

**What a good word would not mean.** Not that the action is stable: a count says how many motions there are, not that none grows. Not that every start has a future. It mends none of the three failures on record (small satellites, the Milky Way, galaxies in clusters), derives neither the law nor a0 nor kappa, and is no win over ordinary gravity, for which the count is York's own. The record's words change only by Carl.

## 6. What the reader found in the first draft, and what became of it

1. **The draft was not about the threshold on record.** It asked for a threshold below 1 and used another rule for it. The one on record, 0.0741 H/H0, passes 1 near redshift 7. With the draft's way of bounding its change the lengths could have differed by a factor 8 today and by nothing at redshift 7. Mended with another bound: where there is a push at all, its strength is at most the push times the flux over the threshold, and that is small by the shallowness of the potential. Now tau = 1/2 at all times, and a factor 10.
2. The titles said "at any size" and "any slice" where the statements hold within the factor q. Changed.
3. "Nature is inside" said too much: no neutron stars or black holes, and the clock's own condition (OWH15's) is a further one. Changed, and the clock's range widened from a thousandth to a twentieth.
4. The example (W7) asked for a threshold that stands still, without need. Dropped.
5. Not said were: the drift and the helper are asked for nowhere; matter is a finite number of streams; the sign of push and flux is the other one than in the action's formula. Said now.
6. The reader derived every condition from the action and found each term, power and factor right, and found by hand that the draft's W1 to W6 were true and F1 to F3 false.
7. **What is missing between W3 and "exactly two moving degrees of freedom",** in the reader's words shortened: that each choice of free data near a given one has a state (W3 says at most one); that the conditions stay met in time and that helper and drift are fixed (another lane of today, LCC13, is on that); that a closed shape has as many free functions as even space has for each wave (York's and Ebin's theorem, not in Lean); the pace, the even bending and the volume, which belong to the whole slice; matter's own motions; and the flux below the threshold, which stays free and is not felt. That the two and two are pairs was missing as well: W6 was added for it.

## 7. Expected, written now

W1 0.99, W2 0.93, W3 0.93, W4 0.98, W5 0.97, W6 0.97, W7 0.95, F1 to F3 false 0.98. The good word 0.85.

**Not blind:** I worked the inequality out by hand before this page, had the reader's report, and had typed a first page of proof text for the first draft, not compiled.

Termination line: OWH16; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
