# LCC11 result: with the even clock, small and short ripples ring as gravity's two waves and in no other way. Proved in Lean for the action on record

2026-12-26. **Word: PROVED.** All six statements hold exactly as [frozen](LCC11_Statement.lean) in 50df8f08bf, before any proof, and all five altered ones are proved false. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0 and eps > 0 and every threshold between 0 and a0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data were read.

**In plain words.** The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) has gravity, a push, a clock, a helper that keeps the clock's slices growing evenly, and matter. With the clock it had before, push and clock had a ripple of their own, far faster than light ([LCC10](../LCC10_ripples_with_gravity_free/RESULT.md)). [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md) counted, in two programs, that with the even clock this ripple is gone. For small and short ripples that count is now a proof:

> **Near every place and moment of every smooth state, moving or at rest, small and short ripples in a box, however many ripples wide, ring to leading order as gravity's two waves, at the speed of light, and in no other way. The clock's rate, the push and the helper's spreading have no ripple at all.**

"Smooth state" is wide: space may expand, slices may be curved and bend, streams of matter may pass at any speed below light's, and the push may be on or off. Nothing in the proof asks that the action allows the state. One thing is taken as fixed near the event: the threshold's own number, which reads the mean charge and so changes with the age of the universe.

"Small and short" is the price: small in height, and short against everything the state does. **It is not a proof that the action is stable,** and it says nothing about ripples as long as a galaxy. (Added the same day: for those, around a weak galaxy at rest, see [LCC14](../LCC14_ripples_of_any_length_around_a_galaxy/RESULT.md), proved again since for the right set of ripples: LCC14's condition shut out ripples in which matter gathers: [LCC16](../LCC16_a_galaxy_with_a_push/RESULT.md), and since 27 December it is proved that a small gravity wave can pass through such a galaxy with a push and, to this order, leaves nothing of its store there: [LCC17](../LCC17_a_wave_passes_through_a_galaxy_with_a_push/RESULT.md).)

## What is proved

"Box" is a box whose opposite sides are one, as many ripple lengths wide as you like. In it the numbering of the slices is kept: the clock's rate has no even part (what that would change is a name). "Pace" is a ripple's length over its time. All paces are covered from fixed shares of light's up to that of the old ripple, which takes a quarter of the time at half the length.

| | in words | file |
|---|---|---|
| S1 | gravity's and the clock's part of the action, as written in Lean, is the record's: it changes exactly as N sqrt(h) (R3 + k_ij k^ij - k^2), k_ij being how fast the slices bend less the helper's part | [Same](LCC11_Same.lean) |
| **S2** | **where the ripple's action comes from.** Take two ripples that differ in a bounded piece of space and time. When they get small and short, in any order and at any of these paces, the second order of the change of the **whole** action between them comes to the change of one plain expression | [Glass](LCC11_Glass.lean), [Point](LCC11_Point.lean), [Bits](LCC11_Bits.lean), [Form](LCC11_Form.lean), [Limit](LCC11_Limit.lean), [S2](LCC11_S2.lean), [Sum](LCC11_Sum.lean) |
| **S3** | **the equations,** for ripples of any shape: that expression does not change to first order if and only if they hold | [Weak](LCC11_Weak.lean), [S3](LCC11_S3.lean) |
| **S4** | **nothing else.** In the box the clock's rate, the helper's spreading, the push's slope and, where there is a push, its flux have no ripple at all. How fast the slices bend has no slopes that add up, and its trace is one number for all places and times. Matter keeps its speed, to leading order | [Box](LCC11_Box.lean) |
| **S5** | **it passes as light does.** Each part of how fast the slices bend obeys the wave equation with light's speed; it tells all the curvature that the ripple gives the slices; the sum over the box of the squares of its change and its slopes is kept, so that sum does not grow; and it is fixed for all times by itself and its change at one time. For paces far above light's this says only that it stands still, and tells nothing of the curvature | [Box](LCC11_Box.lean) |
| **S6** | **there are two, and they are there.** For each direction and length exactly two shapes are left; and for every start made of finitely many such waves there is a smooth ripple for ever, with all its fields bounded | [Wave](LCC11_Wave.lean) |

[Main](LCC11_Main.lean) also puts S3, S4 and S5 in one sentence, told after the freeze and with nothing new in it: whatever small and short ripple the action itself allows in the box has none in the clock's rate, the helper's spreading, the push's slope and, where there is a push, the flux; and how fast it bends the slices passes as light does, or stands still at paces far above light's.

**Five altered statements are proved false** ([False](LCC11_False.lean)): that the clock before this one has no ripple either; that it would be enough to force the expansion itself to be even, with the helper outside the bending (from its equations written down by hand, on a state at rest); that the clock's rate is fixed even if the slices may be numbered at another pace; that the waves run at twice light's speed; and that there is no gravity wave at all.

**Why it works, in short.** The helper makes the expansion, less the helper's own part, even. The shape's and the clock's equations then say that the spreading of the clock's slope is the same everywhere, and in a box that leaves the clock's rate no ripple. Then nothing drives the push, and its own energy, which cannot be negative, lets it have none. Then the drift's and the clock's equations leave the helper's spreading none. What is left of the bending is gravity's.

## What is left besides the two waves, and does not ring

- matter drifting on at its own speed;
- up to six even rates for the whole box, constant in time: one of swelling (S4), five of shear (by hand from S5);
- the push's potential going up or down everywhere alike: nothing here reads it;
- the flux where there is no push, below the threshold: nothing feels it;
- at paces far above light's, how fast the slices bend stands still, so their shape and curvature change evenly in time. A gravity wave is so slow against such ripples that only a short piece of it is seen. (My first page said here that the curvature stands still. That is wrong in general; the statement does not say it.) A summed curvature can stand there too, tied to matter's drift and the state's own bending;
- names: other coordinates, and the part of the helper that does not spread.

## Checks

- [build.py](build.py) compiles all 65 files (LCC1 to LCC4 and LCC8 to LCC10 as far as they are used, and these) from source in an empty folder, with nothing compiled before: no `sorry`, 14 of 14 theorems on Lean's three standard axioms alone ([output](build.out)).
- 8 of 8 wrong proofs are refused, and a proof with a hole is seen ([list](LCC11_MUTATE.lean)). The frozen text changed in 12 places, one at a time: each time the proof it should break is refused, and the files before it still compile. (In a first run the script named the wrong file for one of the twelve: the change to the action's formula is refused one file earlier than I had expected, at that very formula. The name was put right and everything was run again.)
- Before any proof the frozen formulas were held against numbers got by other routes: 13 of 13 pass ([output](lcc11_known.out)), and with wrong formulas put in 9 of 13 ([output](lcc11_known_MUTATE.out)).
- An independent reader (a model; my reasons were not given to it) derived all statements by hand before they were frozen. **S2 and S3 were false in one corner as first drafted;** they were mended before the freeze. A second one read a draft of this page against the statements. It found no fault in the statements and about a dozen places where the words said more, among them that the box was not named in the main sentence, and one false line on the curvature; all are put right here.
- **Not blind:** I knew OWH13's counts and had worked the proof out by hand before freezing.

## What this does not say

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. **The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** They do not come from ripples.
- **Not that the action is stable.** Large ripples, and ripples as long as the state itself, are not in here. For those there are OWH13's and [OWH14](../../closure_2026_12_25/OWH14_the_action_on_record_with_the_even_clock/RESULT.md)'s programs, OWH13's argument by hand, and [OWH15](../OWH15_one_answer_proved/RESULT.md)'s half in Lean. (Added the same day: for one moment, and for differences of any size within a factor of ten in length, [OWH16](../OWH16_a_state_told_by_two_pairs/RESULT.md) proves that there is at most one size, bending and push for given data, in shallow potentials; and [LCC13](../LCC13_the_state_fixes_its_own_change/RESULT.md), within limits and once the numbering is matched, that shape, bending and matter on one of the clock's slices fix the clock's rate, the push where it acts and the helper's spreading there, and how k_ij and matter's speeds change. Neither says what happens later, or that the action is stable. The later times are proved, within limits, for worlds made of flat sheets of matter: [LCC15](../LCC15_worlds_made_of_flat_sheets/RESULT.md), and since 27 December with one kind of gravity wave let in: [LCC18](../LCC18_flat_sheets_and_one_gravity_wave/RESULT.md), and across the moments at which the push sets in or changes its layers: [LCC19](../LCC19_across_the_moments_when_the_push_sets_in/RESULT.md).)
- **Paces faster still than the old ripple's** are not in here. **Slower than any fixed share of light's** is not either: matter falling together under its own weight, which happens in any theory. By hand nothing else is slow.
- **Leading order only.** That ripples of the full equations tend to these, or stay close to them, is not said. Matter "keeps its speed" for ripples this short; longer ones move it.
- **S2 is about the second order.** For a state that the action allows the first order vanishes. Where something else holds matter up (pressure, orbits that are no single streams) that something must cancel it, and may add terms of the same size; then the expression depends on how the fields are named. By hand, that the clock's rate has no ripple does not.
- **Matter means cold streams.** Light, hot gas and the insides of stars are not in here.
- **The box.** A single ripple in open space that does not repeat is not in S4 and S5. The box shuts out ripples that grow without end at a distance, and it is what keeps the helper from having an even part.
- **At light's pace** the state's bending, push and streams drop out of gravity's equations; they count only at the old ripple's pace. That S6's waves exist is shown for ripples looked at in fixed shares or multiples of light's pace; the waves themselves always run at light's speed.
- **Held:** the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors), and the threshold's own number, for the state and for the ripple.
- The flux at the place must not be exactly at the threshold, nor the push exactly at the edge where the law begins, and fields and density of matter must be smooth there. The places are told so that the clock carries them along; by hand every smooth state can be told so near an event.
- **It is no win over ordinary gravity,** which has the same two waves with no push at all. It shows that push and even clock do not spoil them.
- **Lean checks the proofs, not the reading of the action.** S1 ties gravity's and the clock's part to the record's formula; push and matter are LCC9's formulas, compared by reading. Whoever doubts it should compare the definitions in the [statement file](LCC11_Statement.lean), and those of [LCC9](../../closure_2026_12_25/LCC9_ripples_of_the_action_on_record/LCC9_Statement.lean) and [LCC3](../../closure_2026_12_24/LCC3_expanding_universe/LCC3_Statement.lean) that they use, with [STA1's](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md) and OWH13's pages.
- **What is old:** clock's rate, drift and shape (Arnowitt, Deser, Misner), and the count of gravity's two waves with them. A clock that keeps slices even is older too; OWH13 names the papers. What is worked out here is that both carry through with this push and this clock.

Expected before: S1 0.9, S2 0.85, S3 0.9, S4 0.97, S5 0.95, S6 0.97, F1 to F5 false 0.95. All came in as frozen.

Termination line: LCC11; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
