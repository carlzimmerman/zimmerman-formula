# CCF1 RESULT: the forest's flux allows the split to sit at the gas-cooling ceiling; the matter-level gate refuses it by a wide margin

2026-12-21. Criteria b6ecbb1d02, committed alone first; grader ebbe543758 committed before the parts it reads were complete; `DEPARTURES.md` lists five departures. TEST lane: adopts nothing,
relabels nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. "Allows" means not excluded; it never says
the data favour the framework.

## Lane words

| footing | word |
|---|---|
| canonical | **THE FOREST ALLOWS THE COOLING CEILING, AT A COST AT MATTER LEVEL** |
| alt | **THE FOREST ALLOWS THE COOLING CEILING** |

No FRAGILE and no CHOICE-DEPENDENT flag. The alt word carries no cost clause only because the adopted form already fails the matter-level gate there.

## Scores (limit 4 for both)

| switch | today, km/s | flux D, canonical | flux D, alt | matter level, canonical / alt |
|---|---|---|---|---|
| v*(z), as adopted | 669 / 808, falling with z | 0.534 +- 0.028 | 0.717 +- 0.028 | 2.87 PASS / 6.37 FAIL |
| **cooling ceiling, median of 16 (primary)** | 353 / 372, constant | **2.02 +- 0.20 HOLDS** | **1.38 +- 0.17 HOLDS** | **897 FAIL / 650 FAIL** |
| lowest | 208 / 223 | 0.72 HOLDS | 0.70 HOLDS | 18.2 / 16.3 FAIL |
| median without metals | 257 / 277 | 1.02 HOLDS | 0.91 HOLDS | 129 / 97 FAIL |
| highest | 617 / 656 | 2.61 NO VERDICT (KA6) | 1.83 NO VERDICT (KA6) | 2147 / 1677 FAIL |
| primary, other baryon layout (T2) | 353 / 372 | 0.78 HOLDS | 0.77 HOLDS | 155 / 142 FAIL |

- The flux score is the row's adopted measure since FRZ4: DESI DR1 flux power, 755 points, z 2.2 to 4.4, 8 seeds.
- Gas brackets move the primary between 0.54 and 3.57 (canonical) and 0.35 and 3.37 (alt). Half the gas smoothing comes closest to the limit.
- **The two measures disagree because they see different things.** The change sits in rare heavy haloes. They weigh heavily in the matter power but fill little of the volume the forest samples (my reading, not tested here). A flux
  score of 2 is therefore a weak test of this switch, not a strong pass: no ceiling in the table reaches 4.

## How much rests on standard-cosmology halo counts (after the fact, sets no word)

The data are measured flux. The model side inherits halo counts, clustering and concentrations fitted to simulations of the standard model. With analytic counts (Press-Schechter, Mo-White), matter level:

| concentrations | v*(z), canonical / alt | cooling ceiling, canonical / alt |
|---|---|---|
| record's counts, x 1 | 2.87 / 6.37 | 897 / 650 |
| analytic counts, x 0.7 | 0.67 / 0.97 | 421 / 243 |
| analytic counts, x 1 | 4.69 / 9.80 | 903 / 644 |
| analytic counts, x 1.3 | 8.33 / 20.2 | 1308 / 999 |

- The ceiling's matter-level fail does not come from the fitted counts.
- **The adopted form's own matter-level score does depend on them.** It runs from 0.7 to 20 and crosses 4 on both footings, so 2.87 PASS and 6.37 FAIL are not firm either way.
- The flux scores were not re-run this way. They use the same counts. The starting spectrum is the CMB-fitted one throughout.

## The other rows (membership only, sets no word)

| below the ceiling / above it, as each row needs | v*(z), canonical / alt | median ceiling, canonical / alt |
|---|---|---|
| SPARC galaxies on the law | 175 / 175 of 175 | 175 / 175 |
| RC100 discs at z 0.6 to 2.5 on the law | 90 / 98 of 100 | 100 / 100 |
| Lovisari groups on the cold side | 1 / 0 of 20 | 20 / 20 |
| X-COP clusters on the cold side | 7 / 7 of 7 | 7 / 7 (6 of 6 usable on alt) |

- FLP1 finds that the groups break the law at R2500, inside R_3, so "on the cold side" is what they ask for. CSW finds that the median ceiling leaves the light clusters' fit unchanged.
- Any constant switch between about 253 and 405 km/s (alt 266 and 425) sorts these four samples the same way. On canonical, 8 of the 16 cooling choices fall there. This is a coincidence worth testing and
  not evidence that cooling is the cause. COOL1 found no link between gas cooling and where cold dark energy sits.

## Known answers and twins
KA1 (v*(z) reproduces XJ1's stored flux in 96 files, deviation 0, and 2.87 / 6.37), KA2, KA3, KA4 (2e-14), KA5, KA7: pass. KA6 passes for every graded case except the highest ceiling, which is
therefore NO VERDICT. TW-1 bites (x 3.41 / 3.69). TW-2 bites (9262 / 8590).

## My expectations
Matter level FAILS on both (85 %): right. Flux HOLDS canonical 50 %, alt 40 %: it holds on both, so I leaned the wrong way on alt.

## What stays open
The capacity limit (ADDENDUM_A1, 1.185 v*) is reported in `RESULT_A1.md`: it survives its frozen tests and fails on groups. Rule 6 is unchanged. A constant switch would still have to pass or explain the matter-level gate and
needs systems between about 260 and 400 km/s, where nothing here has data.
