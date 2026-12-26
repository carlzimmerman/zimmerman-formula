# LCC3 result: the expanding universe follows from the relativistic action, proved in Lean

2026-12-24. **Word: PROVED.** X1 to X7 hold exactly as [frozen](LCC3_Statement.lean) in d7ad56e27a, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

**In plain words:** take the relativistic action, change any field in any way at any place and time, all ten parts of the metric among them, and ask that the action does not change to first order. If space is the same everywhere, this holds if and only if there is no push, the charge thins as 1/a^3, and the size grows as with cold matter and Lambda. This was RFM3's claim C4, there by computer algebra with only functions of time varied.

## What is proved

N is the clock rate, a the size, H = a'/(a N), rho = rest mass over a^3.

| | in words | file |
|---|---|---|
| X1 | the action used here is LCC2's for fields at rest, plus the term kap mu that LCC2 left out | [Link](LCC3_Link.lean) |
| X2 | gravity by first slopes changes exactly as Hilbert's sqrt(-g) R, for every smooth metric and every change inside a bounded piece of space-time | same |
| X3 | from the definitions: theta = 3H and R = 6 (H'/N + 2 H^2) | [Even](LCC3_Even.lean) |
| **X4** | **the expansion:** stationary if and only if y = 0, kap = 0, nu = (sum of m f)/a^3, mu = (sum of m)/a^3, (1 + 3 lam/2) H^2 = (8 pi G rho + Lambda)/3 and (1 + 3 lam/2) H'/N = -4 pi G rho | [Vary](LCC3_Vary.lean), [Gravity](LCC3_Gravity.lean), [Others](LCC3_Others.lean), [Expand](LCC3_Expand.lean) |
| X5 | where the universe is not standing still the second equation follows from the first; and H^2/H0^2 = Om mu/mu0 + 1 - Om, for any lam | [Size](LCC3_Size.lean) |
| X6 | such a universe exists from its start on, a = (8 pi G A/Lambda)^(1/3) sinh^(2/3)(...), and it is the only uniform one that grows | Size, Expand |
| X7 | a bit of any state in uniform space: a^2 X'/sqrt(N^2 - a^2 X'^2) stays the same, so own motion dies away and even y and kap do not move it | [Bit](LCC3_Bit.lean) |

**Five altered statements are proved false** ([False](LCC3_False.lean)): the lam term forgotten; the cold charge itself counted as weight; the second equation also where the universe stands still; X6 without "that grows" (a shrinking one is a solution too); a bit whose coordinate speed stays the same.

## Checks

- [build.sh](build.sh) compiled LCC1, LCC2 and LCC3 from source in an empty folder: **ACCEPTED, 35 files, no `sorry`** ([build.out](build.out)).
- 14 of 14 printed theorems of this lane rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC3_MUTATE.lean)).
- The definitions gave the known answers by computer algebra, 10 of 10 ([out](lcc3_known.out)); with two wrong numbers put in, 3 of 10 fail.
- No departures from the criteria.

## What this does not say

- **Not that the theory is right.** Nothing here touches kappa, 5.41, the threshold, eps, K, q or 900 km/s, or the Milky Way, where the calm-charge form fails.
- **Nothing new comes out for the expansion.** These are the ordinary equations of cold matter and Lambda. The lane shows that the push, the clock and the calm charge leave them standing. A lam above zero only makes G and Lambda look smaller here, both by the factor 1/(1 + 3 lam/2).
- **Uniform space is assumed,** with flat slices, and with every field that points somewhere set to zero. Radiation is left out.
- **Small ripples, gravity waves and the absence of new waves** (RFM3's C8, C5, C6) are still computer algebra. (Added later the same day: the growth of small ripples is now proved in [LCC4](../LCC4_small_ripples/RESULT.md) and gravity waves in [LCC5](../LCC5_gravity_waves/RESULT.md), and the absence of new waves, to first order, in [LCC6](../LCC6_no_new_waves/RESULT.md).)
- **The states f are given constants,** matter is dust without random motion, and what changes a state (meetings) is outside the action.
- **The threshold's rise with the expansion is put in by hand.** X5 shows that the rule RFM3 uses for it is H^2/H0^2 for matter and Lambda. It does not show that the threshold must follow it: X4 holds for every positive threshold function.
- **Lean checks the proofs, not the reading.** `dens` in the statement was written by hand from RFM3's action. X1 ties it to LCC2's, which was also written by hand.
- **What is old:** the equations, their solution, theta = 3H and the curvature of uniform space are textbook. The factor 1 + 3 lam/2 is known from khronometric gravity.

**Added 2026-12-25:** the proof is about RFM3's action. Since today another one is on record, with one term changed ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)); for it the expanding universe rests on computer algebra and work by hand ([STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)), not on Lean. **Added 2026-12-26:** since then it is proved in Lean for the action now on record, with the even clock and without lam: [LCC12](../../closure_2026_12_26/LCC12_the_open_proofs_for_the_action_on_record/RESULT.md), E7 and E8.

Termination line: LCC3; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
