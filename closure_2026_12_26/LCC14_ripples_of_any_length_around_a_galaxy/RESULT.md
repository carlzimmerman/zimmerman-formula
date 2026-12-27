# LCC14 result: around a weak galaxy at rest, small ripples of any length have no start of their own besides the shape of space and matter. Proved in Lean for the action on record

2026-12-26. **Word: PROVED.** All seven statements hold exactly as [frozen](LCC14_Statement.lean) in 6f0e99fb4f, before any proof of them, and all five altered ones are proved false ([rules page](FROZEN_CRITERIA.md)). **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; S1 to S6 hold for every G > 0 and a0 > 0 and every threshold between 0 and 1, so for both footings alike, never pooled (S3 to S5 also need the push rule's eps to be at least 1000 times the weakness squared, which it is on record; S7 is one example). Cold dark energy, never a particle. No data were read.

**In plain words.** The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) has gravity, a push, a clock, a helper that keeps the clock's slices growing evenly, and matter. Do push, clock and helper bring a motion of their own? For ripples far shorter than anything in the state [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md) proved, in a box and to leading order, that they do not; around the even universe [LCC12](../LCC12_the_open_proofs_for_the_action_on_record/RESULT.md) proved it for every length, one wave number at a time. Left open was a ripple as long as a galaxy, or longer, around that galaxy. There the push, the bent slices and the pull of matter do not drop out. An older action of this programme had, wherever the push works, [a motion that grows](../../closure_2026_12_24/EWG1_extra_wave_around_a_galaxy/RESULT.md), faster the shorter it is, and for whole galaxies too.

> **Take a weak galaxy at rest and small ripples around it, of any length, that fade far away. If two of them agree at one moment in the shape of the slices and how fast it changes (where gravity's two waves live), and in where matter is and how fast it moves, they agree at all times in everything that can be felt. Clock, helper and push have no start of their own.**
>
> **And no such ripple, long or short, can keep growing faster than e^(2 la t), where la is the pace at which matter falls together where it is densest. This is about its slopes and motions, summed in squares over all space. A single rise by up to about 3.5 times in height is not shut out.**

"Everything that can be felt" is: the clock's rate, the size and the shape of space, the drift, the helper's spreading, the push's slope, matter's places and, where there is a push, its flux.

"Weak": depth; pull, push and flux times the distance; and 4 pi G times density times the distance squared are at most a thousandth, in units of light's speed squared. In numbers (not in Lean) simple round models of 10^7 to 10^12 suns have a few millionths outside their innermost 10 parsecs.

la is the root of 4 pi G times the greatest density of all matter, cold dark energy included, or of the strongest tide on matter if that is more. The densest place sets it for the whole galaxy. At the density near the Sun, 0.1 suns per cubic parsec, one over it would be 13 million years; at 100 suns per cubic parsec 0.4 million.

**It is not a proof that a galaxy is steady, or that the action is stable.** Over a galaxy's age the bound on growth is huge. It shuts out what grows faster than matter can fall, whatever its length. The old action's growing motion had no such limit.

## What is proved

| | in words | file |
|---|---|---|
| **S1** | **where the ripple's action comes from.** For every galaxy at rest, weak or not, the second order of the change of the **whole** action (all ten parts of the metric, helper, push and matter free) between two ripples that differ in a bounded piece of space-time comes to the change of one plain expression, `moving` less `holding` | [One](LCC14_One.lean), [S1](LCC14_S1.lean), [Core](LCC14_Core.lean) and the files under them |
| S2 | the weights that say "weak" are there: one over the distance from any place, rounded off, and means of such, so any number of centres | [Weight](LCC14_Weight.lean) |
| S3 | around a weak galaxy a ripple has a store, `moving` plus `holding` summed over the slice (finite, as the proof shows), and it is kept | [Keep](LCC14_Keep.lean), [Law](LCC14_Law.lean) |
| **S4** | **no other start, at any length:** the first sentence above | [Same](LCC14_Same.lean) |
| **S5** | **no ripple outruns falling matter for long.** The amount of ripple, counted in squares and summed over the slice (how fast the shape changes, its slopes, the push's ripple, matter's motion and place), is finite and rises by no more than 12 e^(4 la t) in the time t, forward or back; in height that is 3.5 e^(2 la t). The ripple's length does not enter. Where there is no matter at all la may be zero, and it stays below 12 times what it was, for ever. The slopes of the clock's rate times the size, of the size and of the drift, summed over the slice, are bounded by it at every moment | [Grow](LCC14_Grow.lean), [Bound](LCC14_Bound.lean), [Near](LCC14_Near.lean) |
| **S6** | **with no galaxy** only gravity's waves are left, besides a flux and a part of the helper that nothing feels; they pass at light's speed, and they are there: one is written out in full | [Quiet](LCC14_Quiet.lean), [Wave](LCC14_Wave.lean) |
| S7 | on a thin cloud of matter, held at rest in flat space, there is a ripple that is no wave: matter turns and drags the frame along | [Cloud](LCC14_Cloud.lean) |

**Five altered statements are proved false** ([False](LCC14_False.lean)): that there is no gravity wave either; that the waves pass at twice light's speed; S4 for ripples that need not fade (an even drift everywhere is allowed then); S4 with the flux fixed also where there is no push (it can run there in rings, and nothing feels it); and that the two waves alone fix the drift, whatever matter does.

**Why it works, in short.** The action allows a ripple only if it answers to every small change of every field.

1. **The helper.** Changing it makes the slices grow only as the helper takes up. That removes the one part of motion that counts below zero. This is where the even clock does its work.
2. **The ties.** Changing clock, size, drift and push one at a time ties each of them, moment by moment, to the shape, the push's own energy and matter. In a weak galaxy the kept store is then, to within eight per cent, a sum of squares less one part: the pull of the galaxy and of other matter on matter that is displaced.
3. **The pace.** The store together with matter's displacement bounds all the squares, and this sum changes no faster than 4 la times itself. That is S5.
4. **No other start.** Two ripples with the same start differ by a ripple with an empty start. Its sum is nothing at that moment, so by step 3 it is nothing at all times; then every square is nothing, and each of the other fields with it. That is S4.

## Checks

- [build.py](build.py) compiles all 93 files (LCC1 to LCC5 and LCC8 to LCC11 as far as they are used, and these) from source in an empty folder, with nothing compiled before: no `sorry`, 14 of 14 printed theorems on Lean's three standard axioms alone ([output](build.out)).
- 10 of 10 proofs offered for the wrong statement are refused, and a proof with a hole is seen ([list](LCC14_MUTATE.lean)). The frozen text changed in 14 places, one at a time: each time the proof it should break no longer fits, and the files before it still compile. That shows that the proofs read those places, not that the changed statements are false.
- Before any proof the frozen formulas were held against numbers got by other routes: 11 of 11 pass ([output](lcc14_known.out)). With wrong formulas put in, 7 of the 11 fail ([output](lcc14_known_MUTATE.out)); the other four still pass, the growth of 0.63 below among them, so nothing shows that those four can fail.
- **One of the eleven tries the count of S4 and the size of the growth by another road:** an uneven body in a box, about fifty times deeper than S5 allows, 26 waves in each field, the helper's equation put in by hand, and the galaxy's own tides on displaced matter left out. It has as many frequencies as two waves and matter need and no more. The fastest growth is 0.63 of the root of 4 pi G times the greatest density. It is no check of S5 itself.
- An independent reader (a model; my reasons and number checks were not given to it) derived S1 to S6 and F1 to F5 by hand before the freeze. Its chief finds were that S3 to S5 covered fewer ripples than their words said; both were mended. S7 came after it, and the mended text was not read again before the freeze.
- **A second reader held a draft of this page against the Lean text.** It found no hole in the proofs and 26 places where the words said too much, too little or something wrong. Among them: the draft gave the box check above as a check of S5; it gave the Sun's 13 million years as if it held for the whole galaxy; it left out the helper's part in the proof; and its reason for S4 did not follow. All are put right here.
- **Not blind:** I knew what LCC11 and LCC12 and the programs of [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md) and [OWH14](../../closure_2026_12_25/OWH14_the_action_on_record_with_the_even_clock/RESULT.md) had found, and had worked the proof out by hand before freezing.

## What this does not say

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. **The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** They do not come from ripples.
- **Not that the action is stable, and not that a galaxy is.** The statements are about small ripples, to first order in their height. That ripples of the full equations stay close to these is not said. Large motions are not in here; for those there are, at one moment only and each within its limits, [OWH16](../OWH16_a_state_told_by_two_pairs/RESULT.md) and [LCC13](../LCC13_the_state_fixes_its_own_change/RESULT.md).
- **S4 says that there is no more than one ripple for each start,** not that there is one for every start. That there are such ripples is shown only with no galaxy (S6) and on a thin cloud (S7). **Around a galaxy with a push no ripple but the empty one has been written down in Lean, and no example of a weak galaxy with a push either.** By hand such fields are easy to write down. S7's cloud is held in flat space, with its own steady gravity left out, for one choice of the numbers.
- **Not how the waves run around a galaxy.** That they pass at light's speed is proved here only with no galaxy. That the shape's start is that of two waves is by its form (symmetric, no trace, no slopes that add up) and LCC11's count, not a statement of this page.
- **The galaxy is at rest.** One that turns as a whole, moves or merges is not in here.
- **Matter means cold streams at rest,** with what holds them up left out. Turning stars, gas with pressure and light are not in here. Matter itself may gather or fall, as in any theory.
- **"Galaxy" means its smooth fields.** Single stars, neutron stars and black holes are not weak in this sense.
- **Round bodies are told exactly;** for others the shape of the slices is right to leading order in the depth.
- **The ripple must fade far away, and its rates in time too:** the fields as one over the distance, their slopes as one over its square. A wave that has been streaming out for ever does not fade so fast and is not covered, nor is a plane wave. Without any fading S4 is false (F3).
- **Names.** S4 and S5 ask for ripples told so that their shape has no slopes that add up. By hand that is only a choice of names on a galaxy that solves its equations, for a ripple that fades fast enough. The statements do not ask the galaxy to solve them; then it is a condition.
- **Free, and felt by nothing:** the flux where there is no push, as long as it adds nothing up, and the part of the helper that does not spread.
- **Held:** the galaxy itself, the threshold's own number, Lambda = 0, and the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors).
- **It is no win over ordinary gravity,** which has the same two waves with no push at all. It shows that push and even clock add no start of their own around a galaxy either.
- **Lean checks the proofs, not the reading of the action.** S1 starts from LCC11's `dens`, whose tie to the record's formula is LCC11's S1 for gravity and clock and by reading for push and matter. Whoever doubts it should compare the definitions in the [statement file](LCC14_Statement.lean) and those of [LCC11](../LCC11_two_waves_and_nothing_else/LCC11_Statement.lean) and [LCC9](../../closure_2026_12_25/LCC9_ripples_of_the_action_on_record/LCC9_Statement.lean) that it uses.
- **What is old:** the split into clock's rate, drift and shape (Arnowitt, Deser, Misner), the count of gravity's two waves with it, and the weight rule of S2 (Hardy). A clock that keeps slices even is older too; OWH13 names the papers. What is worked out here is that all of it carries through around a galaxy with this push and this clock.

Expected before: S1 0.9, S2 0.97, S3 0.85, S4 0.85, S5 0.85, S6 0.9, S7 0.9, F1 to F5 false 0.9. All came in as frozen.

Termination line: LCC14; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
