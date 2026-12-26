# LCC10 result: with gravity free to answer, small and short ripples of push and clock ring and do not run away. Proved in Lean, to leading order, for STA1's action with its old clock

2026-12-26. **Word: PROVED.** All seven statements hold exactly as [frozen](LCC10_Statement.lean) in c205132ee1, before any proof, and all five altered ones are proved false. A [second set](ADDENDUM_A.md), frozen in a2bc1cbc66 after a reader found a limit of the first, holds too. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0, a0 > 0 and eps > 0, a threshold below a0 and, in S4 to S6, lam > 0; so for both footings alike, never pooled. No data were read.

**First, which action.** These statements were written for the action that was on record from 25 December, [STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)'s with lam. On 26 December [Carl's decision](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) gave it another clock. With that clock these ripples are gone in every place tested, which is not a proof ([OWH14](../../closure_2026_12_25/OWH14_the_action_on_record_with_the_even_clock/RESULT.md)). **So this page is about the action with the older clock.** Nothing here about ripples is proved for the even clock. (Added the same day: for that clock see [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md).)

**In plain words.** [LCC9](../../closure_2026_12_25/LCC9_ripples_of_the_action_on_record/RESULT.md) proved that ripples of push and clock on an even push, in a box, stay bounded, with gravity and matter held still. That was its largest gap. Here all ten parts of the metric, the push and the places of all matter are free, and the ripple sits at any place of a galaxy at rest where the push works. The ripple is small, and short against everything else there. Such ripples are fast: at half the length they take a quarter of the time, and they outrun light by far. This is where the action before STA1's was ill. To leading order:

- the energy of a ripple's flux (what carries the push) and of its swelling (how fast the volume of a slice grows) is kept, and neither part can be negative, so neither can run away;
- every standing wave of clock's rate and flux rings, each at its own frequency, and does not grow;
- to that frequency gravity's answer does one thing only: lam becomes lam/(1 + 3 lam/2), which at lam = 0.001 is 0.15 per cent less;
- matter at rest takes no part.

**It is not a proof that the action is stable,** and not one about ripples as long as a galaxy.

## What is proved

"Box" is a box of any size whose opposite sides are glued. "Allowed fields at rest" are fields at which the whole action does not change to first order, whatever is done to the free fields near the place.

| | in words | file |
|---|---|---|
| S1 | nothing is left out: every metric with a time and with slices that measure lengths is told by exactly one clock's rate, drift and shape | [Mix](LCC10_Mix.lean) |
| **S2** | **where the ripple's action comes from.** On allowed fields at rest, curved slices included, take two ripples that differ in a bounded piece. When they get small and short at once, however one runs ahead of the other, the change of the **whole** action between them comes to the change of one plain expression | [Split](LCC10_Split.lean) to [S2](LCC10_S2.lean) |
| **S3** | **the equations,** for ripples of any shape: that limit does not change to first order if and only if they hold | [S3](LCC10_S3.lean) |
| **S8, S9** | **the same where stars and gas lie in a pull.** Matter there would fall, so by itself the action allows no such fields at rest, and S2 and S3 say nothing. For the part of the action's change that is even in the ripple's height, both hold on **any** smooth fields at rest | [Held](LCC10_Held.lean) |
| **S4** | **ripples of any shape in the box:** the energy of flux and swelling is kept and neither part can be negative, so both, summed over the box, stay below a bound set by it. The squared changes of all six parts of the slices' bending rate, summed over the box, are a fixed multiple of the swelling's | [S4](LCC10_S4.lean) |
| **S5** | every standing wave of clock's rate and flux rings with a frequency given by one formula; with its crests exactly across the push there is none; the formula is the limit for short waves of LCC9's, with lam/(1 + 3 lam/2) in the place of lam | [S5](LCC10_S5.lean) |
| S6 | for every start of the clock's rate and its speed made of finitely many waves, none exactly across the push, the equations have such a ripple for ever, with all its fields bounded | [S6](LCC10_S6.lean) |
| S7 | allowed fields at rest are there, near one place and without matter. (The ones used have flat slices, an even flux, a clock that runs faster away from a plane, and a negative Lambda chosen to suit. It is no galaxy) | [S7](LCC10_S7.lean) |

**Six altered statements are proved false** ([False](LCC10_False.lean), [Held](LCC10_Held.lean)): S5 with lam itself, as if gravity did not answer; bounded waves for lam of any sign; **bounded waves in RFM3's action, on record until 25 December, with gravity free: one growing wave is shown, from its equations written down by hand;** "no wave across the push" at lam = 0; a bound for the shape of the slices itself; S2 as it stands on fields at rest that the action does not allow.

**Why it works, in one line.** In a short ripple the clock's rate and the drift only set conditions, and what is left is the push's field energy plus, for lam above 0, the swelling of the slices, both with a plus sign.

## Checks

- [build.py](build.py) compiles all 54 files (LCC1 to LCC4, LCC8 and LCC9 as far as they are used, and these) from source in an empty folder, with nothing compiled before: no `sorry`, 18 of 18 theorems on Lean's three standard axioms alone ([output](build.out)).
- 8 of 8 wrong proofs are refused, and a proof with a hole is seen ([list](LCC10_MUTATE.lean)). The frozen texts changed in 9 places, one at a time: each time the proof it should break is refused, and the files before it still compile.
- Before any proof the frozen formulas were held against numbers got by other routes, 6 of 6 ([output](lcc10_known.out)): among them the whole action on bent slices with all ten parts of the metric and two kinds of matter moved, and the frequency against three patches of STA1's second worker, whose program has gravity and matter free, to 2e-6. With three wrong formulas put in, 5 of 6 fail ([output](lcc10_known_MUTATE.out)).
- An independent reader (a model; my reasons were not given to it) derived the first twelve statements by hand before they were frozen: the seven true, the five false.
- A second one read a draft of this page against the formulas. It found 12 places where the words said more, all put right here. One was serious, the limit that S8 and S9 lift. It derived the second set by hand before that was frozen, and corrected what I had written about matter in streams.

## What this does not say

- **Not that the theory is right,** and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s. **The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.** They do not come from ripples.
- **Not that the action is stable.** Small ripples only, in the limit of short ones. What is slower than these ripples does not show here: matter falling together under its own weight, which happens in any theory; gravity waves; any slow growth over the size of a galaxy. STA1's programs looked at slower motions, and found no growth but matter's own in the places tested.
- **Leading order only.** How much the galaxy changes along the wave is left out, and that is not tiny for waves of some kpc. It is not shown that ripples of the full equations stay close to these.
- **What holds stars and gas up is not in the action.** S8 and S9 take for granted that it cancels the first order. What it adds of its own is by hand: pressure adds terms smaller by the ripple's length; a stream of speed v adds terms smaller only by v/c, but its own equation makes them drop out of the others, up to an even drift. Matter in a stream sways a little with the clock.
- **Large ripples are not covered.** STA1 found that they can end.
- **lam above 0 only.** At lam = 0 nothing pulls the ripple back.
- **"Bounded" is meant summed over the box** in S4, and at every place only in S5 and S6, for finitely many waves. Matter may drift at an even speed. The shape of the slices is not bounded in S4 and need not be: places can be told by other names, and a gravity wave is so slow against these ripples that it is seen as an even drift.
- **That a galaxy at rest solves the whole action exactly is not shown,** only asked for in S2 and S3. STA1 found such galaxies by program.
- The place must be one where the push works, off the edge at which it sets in, and where matter and fields are smooth.
- **Held:** the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors), as in LCC9. Their own equations are not asked of the fields at rest.
- **It is no win over ordinary gravity,** which is stable with no push at all.
- **Lean checks the proofs, not the reading of the action.** Whoever doubts it should compare the definitions in the two statement files, and those of [LCC9](../../closure_2026_12_25/LCC9_ripples_of_the_action_on_record/LCC9_Statement.lean) and [LCC3](../../closure_2026_12_24/LCC3_expanding_universe/LCC3_Statement.lean) that they use, with [STA1's page](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md).
- **What is old:** the split of the metric into clock's rate, drift and shape (Arnowitt, Deser, Misner), and energy that is kept and least at rest as the way to show that nothing runs away. What is worked out here is that both carry through for this action with gravity free.

Expected before: 0.8 to 0.98 for each. All came in as frozen.

Termination line: LCC10; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
