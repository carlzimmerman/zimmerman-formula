# WBM2 result: with every repair at once the pairs FAVOUR NEWTON on both footings, FRAGILE

2026-12-23. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never
pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first; one voting row added in `ADDENDUM_A.md` and all programs and checks committed before a repaired value was read.
**Not new evidence:** the same 20,472 pairs as every reading before.

**Read it together with [WBM3](../WBM3_orbit_sizes_from_positions/RESULT.md),** which measured the one thing assumed here, the sizes of the orbits.

## Numbers

| | canonical | alt |
|---|---|---|
| near pairs (7,386): gamma | 1.071 | 1.103 |
| Newton's sky / the law's sky | 1.099 / 1.264 | 1.103 / 1.299 |
| far pairs (13,086): gamma | 1.044 | 1.031 |
| Newton's sky / the law's sky | 1.073 / 1.235 | 1.070 / 1.269 |
| both together, errors from Newton / from the law | -0.8 / **-4.6** | -0.6 / **-5.2** |
| **word** | **FAVOURS NEWTON** | **FAVOURS NEWTON** |

**The rise toward weak pull is there, and Newton makes it too.** The widest pairs have rounder orbits than the closer ones. A rounder orbit has a higher middle speed. So Newton's own sky
rises toward wide pairs, to 1.10 near and 1.07 far, and the pairs do not rise more.

**The orbit shapes come from directions only,** never from speeds: eccentricities go as e^alpha with alpha = 1.40, 1.56, 1.02, 0.84 (errors 0.07, 0.08, 0.11, 0.21) at 0.6, 2.5, 8 and
20 thousand au. Near and far pairs agree. chi2 12.6 for 16 bins.

## What changes the word

- **FRAGILE by the orbit shapes published by others** (DR3; a weaker trend): LEANS NEWTON, +0.9 / +1.0 from Newton and -3.0 / -3.5 from the law.
- **FRAGILE by the near pairs alone:** LEANS NEWTON, -2.9 / -3.4 from the law. The far pairs alone favour Newton.
- Nothing else does: shapes from the other sample, no hidden stars, twice as many, only slow ones, doubled systematic errors, a lower boosted sky, a second mass relation, rarer wide orbits.

## Two bad choices at once (afterwards, no vote)

| shapes | orbit sizes | word |
|---|---|---|
| measured | an outside draft's | FAVOURS NEWTON |
| published | an outside draft's | LEANS NEWTON |
| published | steeper beyond 5 thousand au | CANNOT TELL |
| published | as steep as our raw counts, an upper limit | FAVOURS THE BOOST |
| one shape for all | steeper beyond 5 thousand au | LEANS TO THE BOOST |

So the answer rests on two things, how round and how rare the widest orbits are. That is why WBM3 was run. Our own directions speak against the published shapes (chi2 40.5 for 16 bins, against
12.6), against one shape for all (41.0) and most against thermal shapes (181).

If Gaia's errors of motion were 1.2 times the quoted ones, the shapes would stay (1.40, 1.55, 1.00, 0.85) and so would the word (`noise_wbm2.py`).

## Checks

The registered lists come back exactly (1.1375 / 1.1575 and 1.0525 / 1.0450). Planted shapes come back within 0.02. Made-up Newton pairs and made-up boosted pairs, read by the
whole chain, land within 0.05 errors of the truth on average. The two gravities lie 3.9 / 4.6 errors apart. The scatter of the made-up results is 10 to 20 per cent
larger than the quoted statistical error, which the systematic errors cover.

## What it does not say

Newton for wide pairs is what form B predicts, so this is no win for it; a boost would not have shown that form B is wrong about galaxies. A law that also changes orbit shapes is not
modelled. The share and kind of hidden stars are still taken from others.

Guess beforehand: Newton within 2 errors, the law at 2 to 4, FRAGILE by the shapes. Right, except that the law is farther away.

Files: `wbm2_data.py`, `wbm2.py`, `read_wbm2.py` (word), `after_wbm2.py`, `noise_wbm2.py`, `profile_wbm2.py` (picture), each with its output.
