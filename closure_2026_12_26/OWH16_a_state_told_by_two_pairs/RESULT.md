# OWH16 result: proved in Lean. On a closed slice, given gravity's two pairs of free functions, the even bending and the matter, the action on record leaves at most one size, one bending and one push, for shallow potentials and a nearly even clock, among all states whose lengths differ by less than ten times. So a third wave has no starting data of its own there

2026-12-26, on Carl's request to prove the other half. Everything was frozen before its proof: [criteria](FROZEN_CRITERIA.md) and [first set](OWH16_Statement.lean) (62a5a17538), then, after a second reader, [addendum A](ADDENDUM_A.md) and [second set](OWH16_Statement_2.lean) (e59469d52a). [Departures](DEPARTURES.md). **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; D0 and eps are set by hand; footings canonical and alt, never pooled. Cold dark energy, never a particle. No data were read.

## The word

**PROVED,** both sets: W1 to W7 and A1 to A4 as frozen, and F1 to F3, G1 and G2 proved false. All checks pass ([build.out](build.out)). Not blind: the way was worked out by hand first.

## In plain words

Does the action on record hide a motion of its own beside gravity's two waves? [OWH15](../OWH15_one_answer_proved/RESULT.md) proved one half of the answer: with space, bending and matter given, there is one push and one clock. This page is the other half: how much of space and bending is free to be given.

A slice of space at one moment has a shape and a size at each place, and a bending that says how it is changing. In ordinary gravity most of that is not free. York showed in the early 1970s that the shape has two free functions and the bending two; the size and the rest follow. Two pairs: two waves. The action on record adds a push, an even part of the charge, a threshold that moves with the volume, and a clock of its own. Each could have let the size slip. None does:

> **Two states with the same shape up to size, the same free bending, the same even bending and the same matter have the same size at each place, the same bending and the same push.** They need not be close to each other; it is enough that no length in the one is ten times the same length in the other. The push's potential must be shallow (1e-4 c^2; a great cluster has 4e-5), the clock's rate within a twentieth of even, and matter, or the bending of a wave, must outweigh what the push can cost; our universe's mean matter does. The clock is the same too, up to its pace, in a box up to about 1.9 c/H wide (OWH15's condition). **That does not cover our whole universe,** of which we see more than six times c/H.

**Why.** A state of the action is the slice of **least volume** among all with the same given shape, free bending, even bending and matter that meet energy, momentum and charge and whose lengths are within the factor (A2). A flux in a ring that is strong enough to push, or any push that is not the state's, costs volume. Of two states neither can be larger than the other, so they are one. The clock is what makes this work: its equation says that the volume cannot shrink to first order, and its rate says how much volume a bit of energy costs at each place. (This compares different possible slices for the same data. It is not about the slices inside one spacetime, where even ones can have the greatest volume.)

## What is proved

| | | |
|---|---|---|
| **A2** | **the state has the least volume** among slices with the same given data that meet energy, momentum and charge, lengths within a factor q; equal volume means the same slice | proved |
| **A3** | **one size, one bending, one push**, and one clock up to its pace if OWH15's condition holds | proved |
| W2, W3 | the same where matter outweighs the push's cost without the waves' help; they follow from A2, A3 | proved |
| W1 | shape, free part and matter's momentum fix the bending (York's) | proved |
| W5, A1 | for a wave in each direction on even space: two free parts in the bending, two in the shape; they are pairs, and nothing is lost in the pairing | proved |
| W6 | the bending without its trace is the momentum of the shape, the even bending that of volume, when gravity's own momentum is put in by hand | proved |
| W4 | the sizes, for a universe with matter: the threshold on record is slow enough at all times, past 1 too; lengths up to 10 times apart are inside until space has grown about four times from now; with a threshold that stands still, 1000 times | proved |
| **A4** | there is a state with a push, a free bending and calm charge **on the even box**, that meets all conditions, for every threshold rule and every q, with some small enough a0. Matter's density and the bending's strength are chosen to fit, and the charge that the threshold reads is any number, not tied to the charge in the box | proved |
| W7 | the first set's example. It stands on a shape no slice of space can have; A4 takes its place | proved |
| F1 | one size without matter and expansion | proved **false**: the size is free |
| F2, G1 | the flux is one as well | proved **false**: below the threshold it is free, and nothing feels it |
| F3, G2 | energy, momentum and charge are enough without the clock | proved **false**: a flux in a ring makes a second, larger slice |

[build.py](build.py) compiles everything from source into an empty folder, with the files of OWH15 it rests on: no hole, Lean's three standard axioms only, seven wrong proofs refused, nineteen changed texts refused, and the frozen texts are byte for byte the committed ones.

## Numbers beside the proof

From [owh16_check.py](owh16_check.py), outputs `check_*.out`:

- **The equations.** York's formulas and the clock's equation against exact fractions: right in every line.
- **Range in nature.** With depth 1e-4 and the clock within a twentieth, the conditions hold today for lengths up to 12.7 (canonical) and 12.6 (alt) times apart, in a universe with its mean matter. For a factor 10 they hold from redshift 1000 on, until space has grown 4.2 and 3.7 times from now.
- **Whole states in boxes.** Six boxes, four starts each, far apart: 24 of 24 end, one state for each box. Three of the boxes meet the conditions, and only for lengths 1.2 times apart, for they are deep; the other three do not, two of them by far. So the boxes do not test the factor ten. They show that the conditions are what the proof needs, not where the answer stops being one.
- **Rings of flux** added in four boxes: the volume was larger every time.

## Known before, and not found

- **Known:** the splitting of the bending, the count two and two, the pairing of the even bending with volume, all York's. For ordinary gravity one size for given data is an old theorem (by the maximum principle), and it asks for less than ours: no clock, no shallowness, no factor q. **With the push switched off this result is weaker than what was known.** Other theories with such a clock and two waves are in print too (the cuscuton, [hep-th/0609150](https://arxiv.org/abs/hep-th/0609150); minimally modified gravity, [1905.02000](https://arxiv.org/abs/1905.02000)).
- **Not found in print:** that this survives a push with a free ring flux, an even charge and a threshold that moves with the volume, which the maximum principle does not reach, and that the state is the slice of least volume then. Six look-ups, three of them for this, turned up nothing like it, which does not make it new. The idea is an old one from electricity, that the field of least energy has no ring in it, carried over to the volume of space; that even bending and volume are a pair is known too ([gr-qc/0502055](https://arxiv.org/abs/gr-qc/0502055)).

## What this does not say

- **Not that a state exists for every choice.** It says at most one. (Shown for some: A4, the boxes. Without matter, an even shear on the even box meets the conditions of A2 and A3 by hand, and in a small Lean check of the second reader's that is not in the build; a wave alone was not worked out.) Space with neither matter nor free bending is outside. A second state more than ten times larger somewhere is not excluded.
- **Not how a state moves on.** That the conditions stay met, and that what is given at one moment fixes the next, is LCC13, another lane of today, not finished when this was written. (Added the same day: [LCC13](../LCC13_the_state_fixes_its_own_change/RESULT.md) does not prove that the conditions stay met, or that one moment fixes the next. It proves less, within limits of its own: two motions that agree on one of the clock's slices in shape, in how fast that changes, in the matter, and in the mean pace at which the slices are numbered, have the same clock's rate, the same push where it acts and the same spreading of the helper there, and their k_ij and the speeds of matter with rest mass change alike at that moment. For worlds made of flat sheets of matter it is proved, within limits, that they then agree at all times: [LCC15](../LCC15_worlds_made_of_flat_sheets/RESULT.md), and since 27 December with one kind of gravity wave let in: [LCC18](../LCC18_flat_sheets_and_one_gravity_wave/RESULT.md), and across the moments at which the push sets in or changes its layers: [LCC19](../LCC19_across_the_moments_when_the_push_sets_in/RESULT.md).) "Wave" is a word about time; what is proved here is about one moment.
- **Not that the action is stable.** A count says how many motions there are, not that none grows. In Lean there are the small and short ripples of [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md) and those of every length in the even universe of [LCC12](../LCC12_the_open_proofs_for_the_action_on_record/RESULT.md) (added the same day: and around a weak galaxy at rest, [LCC14](../LCC14_ripples_of_any_length_around_a_galaxy/RESULT.md), proved again since for the right set of ripples: LCC14's condition shut out ripples in which matter gathers: [LCC16](../LCC16_a_galaxy_with_a_push/RESULT.md), and since 27 December it is proved that a small gravity wave can pass through such a galaxy with a push and, to this order, leaves nothing of its store there: [LCC17](../LCC17_a_wave_passes_through_a_galaxy_with_a_push/RESULT.md)).
- **Not the count on every shape.** W5 and A1 are for a wave on even space, and that their pairs are momenta (W6) is joined to them in words only. That a closed space of any shape has as many free functions at each place is York's and Ebin's theorem, not in Lean here. Nor does Lean check that the proof's list of what a shape is holds for real curved slices; for the even box it is written out along one axis.
- Nothing about neutron stars, black holes or open space.
- Beside the two pairs there stay free: matter's own motions, the even bending, the clock's pace, and the flux below the threshold.
- **It mends none of the three failures on record** (small satellites, the Milky Way, galaxies in clusters). It derives neither the law nor a0 nor kappa. It is no win over ordinary gravity; it says that within this range the action on record adds no third wave.

## The readers' part

Two independent readers (models, both started from here). The first, before freezing, derived every condition from the action and found that the draft was not about the threshold on record; that was mended before the first set. The second looked at the finished proofs, found no hole, and found three faults around them: W7's shape cannot be a slice of space, gravity waves without matter were left out, and the pairing was only half shown. A1 to A4, G1 and G2 are the answer to that. The same reader then read the new proofs, found no hole and called the second set sound, but for the charge that A4's threshold reads (named above), and found twelve places on this page that said too much or left out a condition. All were mended. The second reader had been given the claim, so that reader was not blind.

## Against what was expected

First set: W1 0.99, W2 0.93, W3 0.93, W4 0.98, W5 0.97, W6 0.97, W7 0.95, F1 to F3 0.98, the good word 0.85. Second set: A1 0.98, A2 and A3 0.98, A4 0.93, G1 and G2 0.97. All came.

Termination line: OWH16; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
