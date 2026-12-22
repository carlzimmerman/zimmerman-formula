# FSK1 result: the climb with crowding does not repeat at its old size on fresh sky

2026-12-22. Criteria bb12311cd2 (alone, first); programs, old sky and controls 16472ed30a (before any signal of the fresh sky was read); `DEPARTURES.md` D1 to D5. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** RGX1 had seen red galaxies need more and more mass beyond their stars the more company they have. It noticed this after its word was read, so it needed a test on other sky. On 182 square degrees that nobody had used, the climb is less than half as steep, and a second program, written blind, finds none. A climb of the old size is out by about 2 errors. A smaller one is still possible.

## Words

| | canonical | alt |
|---|---|---|
| **Frozen word** | **NO CLIMB** [FRAGILE] | **NO CLIMB** [FRAGILE] |
| climb per quarter, fresh sky | +0.20 +- 0.12 | +0.19 +- 0.11 |
| the same program on the old sky | +0.50 +- 0.10 | +0.46 +- 0.10 |
| **blind second program, fresh sky** | **-0.02 +- 0.13, NO CLIMB** [FRAGILE] | **-0.01 +- 0.12, NO CLIMB** [FRAGILE] |
| blind second program, old sky | +0.35 +- 0.08 | +0.32 +- 0.08 |

The climb is counted in A, the lensing signal over what the law gives for the stars alone (A = 1).

**NO CLIMB is the frozen rule's name.** It means: not above zero at 2 errors, and the old size excluded at 2 errors. It does not mean that zero is shown.

## Fresh sky, red galaxies by quarter (9,698 lenses, log star mass 10.9 to 11.3)

| quarter | A canonical | N canonical | N alt | N on the old sky, canonical | blind, N canonical |
|---|---|---|---|---|---|
| loneliest | 1.54 +- 0.24 | 2.19 [0.95, 3.90] | 1.86 | 2.63 | 3.19 |
| second | 1.54 +- 0.28 | 2.09 [0.72, 4.18] | 1.78 | 2.00 | 2.28 |
| third | 1.82 +- 0.28 | 2.95 [1.25, 5.26] | 2.51 | 3.16 | 2.68 |
| most crowded | 2.12 +- 0.31 | 3.89 [1.81, 6.78] | 3.39 | 5.62 | 2.83 |
| all red | | 2.75 [1.69, 4.18] | 2.40 | 3.39 | |
| all blue (3,784) | | 1.20 [0.47, 2.35] | 1.05 | 0.91 | |

N = star masses needed under the law. RGX1 had 7.9 for its most crowded quarter; the most its supply estimate allows there is 3.7 to 4.4.

## What stands

- **The red-blue gap repeats:** red less blue in A at equal star mass is 0.62 +- 0.25 / 0.57 +- 0.23 on the fresh sky, 0.96 +- 0.20 / 0.88 +- 0.19 on the old one. RBS1's speeds show it too.
- **The crowded quarter no longer stands out on fresh sky.** It needs 3.9 / 3.4 star masses with wide errors, inside the most it could hold. RGX1's 7.9 should not be used as the need of crowded red galaxies.
- **Both skies together:** climb 0.38 +- 0.08 / 0.35 +- 0.07 here, 0.24 +- 0.07 (canonical) in the blind program. This is carried by the sky that suggested it, so it is no confirmation.

## How firm is the word?

- It crosses by little: 0.44 against 0.50. Rows that change it, both footings: DESI window 0.005 (NOT SETTLED), sources behind z + 0.3 (CLIMB REPEATS), mass 10.6 to 11.3 (CLIMB REPEATS, +0.22 +- 0.10), without the inner ring and without the outer ring (NOT SETTLED). In the blind program three rows read NOT SETTLED and none CLIMB REPEATS.
- The error itself: jackknife 0.12 (frozen), shuffled crowding 0.15, bootstrap of lenses 0.14, cross shear 0.18. The first three give NO CLIMB, the last NOT SETTLED (`fsk1_after.out`, post hoc).
- Two sound recipes for counting neighbours move the climb by 0.2, as much as the error. That is the largest known weakness.
- Below redshift 0.3 the climb is 0.01 +- 0.14, above it 0.59 +- 0.28 (reported, no word).
- Fresh less old: -0.30 +- 0.16. A difference of 1.9 errors can also be chance.

## Known answers
All pass: loop against the older code 3.7e-13; the law's shear planted source by source returns A = 1.002 to 1.003 in every quarter; crowding at random points averages zero on both skies; cross shear p 0.67; its climb -0.36 +- 0.18 (p 0.047, passes the frozen line but is not clean, and the blind program sees it too); shuffled crowding +0.015.
Power beforehand: a climb of 0.50 confirmed in 78 per cent of tries, wrongly read as NO CLIMB in 2; no climb read as CLIMB REPEATS in 2 to 3.

## What it means
- CGL1 and CGL2 ask whether crowded red galaxies hold the gas for 5 to 8 star masses. That need rests on the old sky. On the fresh sky the need is about half as large, and their verdicts should be read with that in mind.
- For the law: a missing mass that grows steeply with company is less certain than it looked this morning. The need of red galaxies as a whole stays.
- Standard cosmology expects some climb. This result does not favour the law.

## Limits
- Shear is not corrected for the calibrated source redshifts (LSC1): that would raise every A by about 8 per cent and N by about 17. It does not touch the climb's word.
- Galaxies between r 19.5 and 20 are missing from the crowding count. Its rank correlation with RGX1's count is 0.72.
- Lenses are DESI galaxies (r below 19.5), brighter and nearer than RGX1's.
- The blind agent had seen this lane's old-sky numbers in a commit message, not the fresh-sky ones.
- NO CLIMB as frozen does not count the error of the old climb. With it the gap between the skies is 1.9 (here) and 2.3 (blind) errors.

**Files.** `fsk1_lenses.py`, `fsk1_shear.py`, `fsk1_plant.py`, `fsk1_grade.py` (old, controls, fresh), `fsk1_after.py`, their outputs, `blind_repeat/`. Data outside git: `_external_data/fsk1/`. KiDS-Legacy shapes; DESI DR1 BGS group catalogue v1.0 (its groups and halo masses are not used).

Termination line: FSK1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
