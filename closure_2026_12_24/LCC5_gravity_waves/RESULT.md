# LCC5 result: gravity waves follow from the relativistic action and move at the speed of light, proved in Lean

2026-12-24. **Word: PROVED.** W1 to W5 hold exactly as [frozen](LCC5_Statement.lean) in ffe1e56dc8, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

**In plain words:** put a gravity wave of any shape on the expanding universe of [LCC3](../LCC3_expanding_universe/RESULT.md) and ask that the action still does not change to first order, whatever field is changed, at any place and time. Then the wave obeys the wave equation of space-time itself, the one light rays belong to. It never outruns light, and in three universes packets of any shape were found that move exactly with light. The push, the clock's number lam and the calm charge leave it alone. **That is what gravity waves do in ordinary gravity too: the theory passes here, it does not win.**

## What is proved

H = a'/a. The wave gam bends the shape of space alone, g_ij = a^2 (delta_ij + gam_ij), with trace 0 and divergence 0.

| | in words | file |
|---|---|---|
| **W1** | **the equation, from the action:** alone or together with any density ripple the action allows, a wave is allowed if and only if gam'' + 3H gam' = lap gam / a^2. And it changes nothing for density ripples: to first order the two pass through each other | [W1](LCC5_W1.lean) |
| W2 | this is the wave equation of the metric, box gam = 0 | [W2](LCC5_W2.lean) |
| **W3** | **never faster than light,** in every universe of the theory and for every shape: where there is no wave within a distance R, there is none later within R less what light has covered | [W3](LCC5_W3.lean) |
| **W4** | **exactly light's speed:** a packet of any shape moves at speed 1 in still empty space and at no other; in a universe of Lambda alone and in one of cold matter alone it stands at every time where light has come, with nothing trailing behind | [W4](LCC5_W4.lean) |
| W5 | waves of one length obey h'' + 3H h' + q^2 h/a^2 = 0; there is one for every start, for some time before and after; while the universe grows, h'^2 + q^2 h^2/a^2 never grows | [W5](LCC5_W5.lean) |

**Five altered statements are proved false** ([False](LCC5_False.lean)): lam in the wave's speed (speed^2 = 1 + lam); lam in the friction, 3(1 + lam) H; matter weighing on the wave; W1 without divergence 0 (a twist that stands still is allowed and is only a change of coordinates); half of light's reach.

## What this changes for RFM3's claim C5

- **C5 stands and now covers more.** RFM3 checked one wave shape along one direction by computer algebra. Here it is any shape, in any universe of the theory, with all fields varied.
- **Of RFM3's claims on ripples, C6 (no new waves) is still computer algebra.** (Added later the same day: it is now proved to first order in [LCC6](../LCC6_no_new_waves/RESULT.md).) [LCC4](../LCC4_small_ripples/RESULT.md) has the growth of density ripples (C8, its second half).

## Checks

- [build.py](build.py) compiled LCC1 to LCC5 from source in an empty folder: **ACCEPTED, 92 files, no `sorry`** ([build.out](build.out)).
- 12 of 12 printed theorems of this lane rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC5_MUTATE.lean)).
- The frozen equations gave the known answers by other routes, 17 of 17 ([out](lcc5_known.out)); with two wrong numbers put in, 8 of 17 fail.
- No departures from the criteria. The statement file is unchanged since it was committed.

## What this does not say

- **Not that the theory is right.** Nothing here touches kappa, 5.41, the threshold, eps, K, q or 900 km/s, or the Milky Way, the satellites and the galaxies in clusters, where the calm-charge form fails.
- **Nothing new comes out.** The equation, its friction and its speed are textbook. That GW170817 finds the speed of light is a test this action passes, not one it predicted; many other actions fail it.
- **Small means infinitely small,** to first order in the wave's height. A wave meets the push and moving matter at higher order, and that is not computed.
- **The universe is uniform** apart from ripples of first order. Waves through a galaxy or a cluster, past a black hole or through a lens are not covered.
- **"Exactly" is proved for the packets of W4, in three universes;** "never faster" for every wave in every universe. In general a part of a gravity wave in an expanding universe falls behind the light, in ordinary gravity too, and nothing here denies that.
- **How waves are made is not touched,** nor how strong they are. Whether there are other kinds of waves (C6) is not proved, and swirls of the metric are left out. (Added later the same day: both are in [LCC6](../LCC6_no_new_waves/RESULT.md).)
- **Matter is dust** without random motion, and there is no radiation.
- **Lean checks the proofs, not the reading.** The action in the statement was written by hand from RFM3's; LCC3's X1 ties it to LCC2's.

**Added 2026-12-25:** the proof is about RFM3's action. Since today another one is on record, with one term changed ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)); for it this rests on computer algebra and work by hand ([STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)), not on Lean. **Added 2026-12-26:** since then it is proved in Lean for the action now on record, with the even clock and without lam: [LCC12](../../closure_2026_12_26/LCC12_the_open_proofs_for_the_action_on_record/RESULT.md), E13.

Termination line: LCC5; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
