# LCC4 result: small ripples follow from the relativistic action and grow like those of ordinary cold matter, proved in Lean

2026-12-24. **Word: PROVED.** R1 to R6 hold exactly as [frozen](LCC4_Statement.lean) in ac546ef4f4, before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data were read.

**In plain words:** put a small ripple on the expanding universe of [LCC3](../LCC3_expanding_universe/RESULT.md) and ask that the action still does not change to first order, whatever field is changed, at any place and time, all ten parts of the metric among them. Then the ripple does what a ripple of ordinary cold matter does. The push stays out of it, matter and light feel one potential with the full G, and all cold matter grows alike. The clock's number lam speeds the growth up a little, by less than 1 per cent since recombination at lam = 0.001.

## What is proved

H = a'/a, rho = rest mass over a^3, h = the height of a wave cos(q x) in the matter.

| | in words | file |
|---|---|---|
| **R1** | **the equations of small ripples, of any shape:** a ripple is allowed if and only if they hold. Its y and kap are the same everywhere, so nothing is pushed | [R1](LCC4_R1.lean) |
| R2 | a wave: one potential, Poisson's equation with the full G whatever lam is, every kind of cold matter grows alike whatever its charge and state, and h'' + 2H h' = 4 pi G rho d with d = (h - 3H a^2 h'/q^2)/(1 + 12 pi G rho a^2/q^2) | [R2](LCC4_R2.lean) |
| R3 | such waves exist for every start, for some time before and after | [R3](LCC4_R3.lean) |
| R4 | at lam = 0 this is the textbook law d'' + 2H d' = 4 pi G rho d, for waves of every length | [Text](LCC4_Text.lean) |
| **R5** | **against ordinary cold matter:** at equal size the ripples have grown at least as much, and at most by the factor (size over size at the start)^(9 lam/10) more, for waves of every length, through the matter age and Lambda's | [Growth](LCC4_Growth.lean) |
| R6 | at lam = 0.001, from a 1091st of the size on: less than 1 per cent more | same |

**Five altered statements are proved false** ([False](LCC4_False.lean)): Poisson's G weakened by 1 + 3 lam/2; the height h itself as what pulls; the cold charge itself counted as weight; R4 for h in place of d; lam slowing the growth.

## What this changes for RFM3's claim C8

- **RFM3's growth equation was written down, not derived, and it is not exact.** With lam in H alone and h itself as what pulls, it is the limit of waves much shorter than the horizon. The exact law is in R2 and differs by terms of order (a H/q)^2. F4, proved false, is that equation taken as exact.
- **RFM3's verdict stands.** Its 0.61 per cent lies inside the band of R5 (0.63 at lam = 0.001 over a factor 1091 in size), and the band holds for waves of every length.
- **Only the second half of C8 is proved.** That the pull of the ripples stays below the threshold (0.19 and 0.15 of it) needs the measured spectrum and stays computer work.

## Checks

- [build.sh](build.sh) compiled LCC1 to LCC4 from source in an empty folder: **ACCEPTED, 65 files, no `sorry`** ([build.out](build.out)).
- 13 of 13 printed theorems of this lane rest on Lean's three standard axioms alone.
- 6 of 6 wrong proofs refused, and a planted hole was seen ([MUTATE](LCC4_MUTATE.lean)).
- The frozen equations gave the known answers by other routes, 13 of 13 ([out](lcc4_known.out)); with two wrong numbers put in, 5 of 13 fail.
- No departures from the criteria.

## What this does not say

- **Not that the theory is right.** Nothing here touches kappa, 5.41, the threshold, eps, K, q or 900 km/s, or the Milky Way, where the calm-charge form fails.
- **Nothing new comes out for the ripples.** This is the growth of ordinary cold matter. The lane shows that the push, the clock and the calm charge leave it standing.
- **Small means infinitely small.** How ripples collapse to halos is not touched, nor how large one may be before the push sets in.
- **Only ripples that go with density.** Gravity waves and swirls are left out, and so is the absence of new waves (RFM3's C5, C6). That they do not mix with density is textbook and not proved here. (Added later the same day: gravity waves, and that they do not mix with density, are now proved in [LCC5](../LCC5_gravity_waves/RESULT.md); swirls, and C6 to first order, in [LCC6](../LCC6_no_new_waves/RESULT.md).)
- **Matter is dust** without random motion, and there is no radiation, so nothing here holds before the matter age. The states f are given constants.
- **The frame is fixed:** the clock's time, and slices that are stretched but not sheared.
- **R5 assumes something about the start:** ordinary matter's wave climbs at least as fast as the growing wave of the matter age, and the wave with lam climbs no slower than that one and at most 9 lam/10 faster (per fold of size). RFM3's starts for short waves lie in that band (R6). For long waves the band is an assumption.
- **Lean checks the proofs, not the reading.** The action in the statement was written by hand from RFM3's; LCC3's X1 ties it to LCC2's.
- **What is old:** the equations at lam = 0 are textbook, and growth with lam is known from khronometric gravity and the cuscuton. Whether the bound of R5 is new was not searched.

**Added 2026-12-25:** the proof is about RFM3's action. Since today another one is on record, with one term changed ([decision](../FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md)); for it this rests on computer algebra and work by hand ([STA1](../../closure_2026_12_25/STA1_a_push_that_redshifts/RESULT.md)), not on Lean. **Added 2026-12-26:** since then it is proved in Lean for the action now on record, with the even clock and without lam: [LCC12](../../closure_2026_12_26/LCC12_the_open_proofs_for_the_action_on_record/RESULT.md), E9 to E12.

Termination line: LCC4; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
