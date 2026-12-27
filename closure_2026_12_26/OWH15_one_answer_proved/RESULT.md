# OWH15 result: proved in Lean. Once a slice of space, its bending and the matter on it are given, there is at most one push and one clock. The push has no starting data of its own

2026-12-26. Rules frozen first: [first page](FROZEN_CRITERIA.md) and [statements](OWH15_Statement.lean) (b474523bb5), then, after a reader had attacked them and before any proof of the new ones, [addendum A](ADDENDUM_A.md) and [a second set](OWH15_Statement_2.lean) (443f99e64f). Departures: [DEPARTURES.md](DEPARTURES.md). **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; D0 and eps are set by hand; footings canonical and alt, never pooled. Cold dark energy, never a particle. No data were read.

## The words

- **First set: PROVED FOR LESS.** All eight claims are proved and the three altered ones proved false. But one of the eight (many halos) is about a simpler system than OWH12's, and the title of another says more than it proves. Both are named below.
- **Second set: HOLDS.** All six claims are proved, both altered ones proved false, twelve changed texts refused, and the reader found no break that stays: "V1 to V6 say the right thing about the action. What is left is wording and range." The wording is mended on this page.

## In plain words

The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) gives a lone galaxy its law by a push. With the old clock that push had a ripple of its own, far faster than light. With the even clock none was found in any place tested, but nobody had proved that clock and push together have one answer. Now it is proved:

> **On a closed slice, given its shape, its bending and the matter on it, there is at most one push and one clock's rate (up to its pace), however strong the push and however deep the pull, in a box up to about 1.9 times c/H wide, if the clock stops nowhere and the energy condition holds.**

So clock and push bring nothing of their own to start a motion with. They follow matter and gravity, as the pull of a planet follows the planet.

The short reason. The energy condition fixes the push's energy at each place. Its energy grows with its strength, so both answers have the same strength of push everywhere. Then only its direction could differ, and a different direction costs more than the clock can pay back, as long as the even charge in the box is small enough: 3 n < 2 sqrt(eps), with n = (4 pi G/c^2) (mean density of calm charge) (side / 2 pi)^2.

## What is proved

| | | |
|---|---|---|
| **V3** | **one answer at any depth and strength, with the energy condition, if 3 n < 2 sqrt(eps)** | proved |
| V2 | with the energy condition the push is one, whatever the clocks do. A lemma: it holds for the old clock too, and is no word about ripples | proved |
| V1 | the push's energy as written is the action's own | proved |
| V4 | nature meets V3's condition: 3 n is at most 0.097 in a box as large as the horizon **of that time**, at any time, and 0.109 today in one 1.9 times as large; the limit is 0.1095 | proved |
| V5 | an answer with a push that is not zero exists, for every such law | proved |
| V6 | one answer for **a push for each halo**, with [OWH12](../../closure_2026_12_25/OWH12_one_action_for_many_halos/RESULT.md)'s own clock equation, while the strongest push stays below a bound | proved |
| U1 | one answer **without** the energy condition, for shallow potentials | proved |
| U4 | nature is inside U1: less than 1/50 of the limit | proved |
| U0, U2, U5, U6 | the weight in the clock's equation is right; the pace is free; the statements are not empty | proved |
| U3 | two histories over the same slices have the same clock and push at every moment. Its title, "no ripple of its own of any size", says more than that | proved |
| U7 | many halos with a free push for each: not OWH12's system; V6 takes its place | proved |
| F1 to F3, H1, H2 | one answer below D0 as well; a fixed pace; many halos at any strength (twice); V3 without the same pace | proved **false** |

[build.py](build.py) compiles everything from source and prints [build.out](build.out): ten files, no hole, only Lean's three standard axioms, five wrong proofs refused, twelve changed texts refused.

## Where it reaches, and where it does not

From [owh15_check.py](owh15_check.py), [owh15_check.out](owh15_check.out):

- **Size.** The box may be 1.9 c/H wide today. One box that grows with space and is c/H0 wide today is covered back to z = 2.6 only; half as wide, to z = 13; a tenth, to z = 360. A closed sphere is covered below a radius of 0.52 c/H0, so **our whole universe is not covered.**
- **Many halos (V6).** In a box as large as the horizon it is covered while no push anywhere passes about 530 a0 (canonical) or 420 a0 (alt). Close to a dense star cluster in the middle of a galaxy it could be more, about 1,500 a0. So V6 has no "nature is inside" for a box that large. For a box of 100 Mpc the bound is about 30,000 a0.
- **Solved boxes.** Eighteen of [OWH14](../../closure_2026_12_25/OWH14_the_action_on_record_with_the_even_clock/RESULT.md)'s boxes, four starts each: one answer every time, also far beyond where either proof reaches. So the conditions are what the proof needs, not where the answer stops being one.

## What this does not say

- **That the old extra ripple is gone.** That rests on two things: the bending is even and gravity keeps its two waves, which is [OWH13](../../closure_2026_12_25/OWH13_a_clock_that_keeps_even_slices/RESULT.md)'s count, in two programs and **not in Lean**; and clock and push bring nothing on top, which is this page. Half of it is now proved. (Added the same day: the other half is in Lean too, for small and short ripples around any smooth state, [LCC11](../LCC11_two_waves_and_nothing_else/RESULT.md), and as a count of what is free on one slice, with nothing taken to be small, [OWH16](../OWH16_a_state_told_by_two_pairs/RESULT.md). That, with a slice's shape, bending and matter given and its numbering matched, the helper's spreading is fixed too, and how k_ij and the speeds of matter with rest mass change there, is [LCC13](../LCC13_the_state_fixes_its_own_change/RESULT.md), within limits; and for worlds made of flat sheets of matter the later times too, [LCC15](../LCC15_worlds_made_of_flat_sheets/RESULT.md), since 27 December with one kind of gravity wave let in, [LCC18](../LCC18_flat_sheets_and_one_gravity_wave/RESULT.md), and across the moments at which the push sets in or changes its layers, [LCC19](../LCC19_across_the_moments_when_the_push_sets_in/RESULT.md).)
- That there is always an answer. There is none for a push a few times as strong as gravity in some boxes. V5 shows an answer to these equations in one box with matter chosen for it, not a whole state of the theory.
- Which way the free part of the flux points below the threshold D0: it stays free there (F1), and nothing feels it.
- Anything on black holes or other places where the clock stops, on open slices, on the helper field, on how matter and metric behave, or on how long a solution lasts.
- **It mends none of the three failures on record** (small satellites, the Milky Way, galaxies in clusters). It derives neither the law nor a0 nor kappa, and is no win over ordinary halos or ordinary gravity.

## The readers' part

An independent reader, who did not know what was hoped for, compared statement and action twice. The first time the reader found U7's wrong system, U3's title, the missing energy condition, and with it the theorem that became V3. The second time nothing was found wrong in V1 to V6, only sentences that said too much. All were taken over. The energy condition and V3 are the reader's find, not this lane's.

## Against what was expected

First set: U1 0.9 (proved), U7 0.95 (proved, but the wrong system), good word 0.7 (**missed**). Second set: V3 0.93, V5 0.85, V6 0.95, all 0.8 (all proved).

Termination line: OWH15; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
