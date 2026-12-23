# WFI21, second program (blind): result

2026-12-23. Written from `../FROZEN_CRITERIA.md` and `HANDOFF.md` alone. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED. No method was changed after the reading.

**In short:** light round lone galaxies is 0.645 +- 0.041 of the simulated halos on the whole sky, 0.619 +- 0.070 on the new part. Q2 (new part): **CANNOT TELL**. Q4: **DISTANCES CANNOT MEND IT**.

## Lenses (lone; in brackets blue)
| part | 10.6-10.9 | 10.9-11.2 | 11.2-11.7 | all |
|---|---|---|---|---|
| whole | 15,423 (6,056) | 19,865 (5,379) | 12,058 (1,812) | 47,346 |
| new | 4,514 (1,763) | 5,681 (1,507) | 3,539 (521) | 13,734 |
| old | 10,909 (4,293) | 14,184 (3,872) | 8,519 (1,291) | 33,612 |

638 blocks, 50,852,861 shapes; 324 old blocks, 20,906,538 shapes. Usable sky 2,308 sq deg, 1,049 with the old blocks alone.

## Amplitudes (signal over simulated signal)
Class errors: larger of jackknife and bootstrap. f_light errors include the authors' distance errors.

| part | light | middle | heavy | f_light |
|---|---|---|---|---|
| whole | 0.775 +- 0.097 | 0.627 +- 0.062 | 0.533 +- 0.042 | **0.645 +- 0.041** |
| new | 0.779 +- 0.172 | 0.539 +- 0.126 | 0.540 +- 0.066 | **0.619 +- 0.070** |
| old | 0.774 +- 0.116 | 0.664 +- 0.066 | 0.529 +- 0.049 | **0.656 +- 0.048** |

## Q1, chi-squares against halos
Against 1 (3 numbers) and against the best single factor (2 left); 0.05 per class and 0.04 common in the errors.

| part | against 1 | chance | best factor | chi-square | chance |
|---|---|---|---|---|---|
| whole | 45.7 | 7e-10 | 0.606 | 3.73 | 0.15 |
| new | 32.7 | 4e-7 | 0.571 | 1.55 | 0.46 |
| old | 40.7 | 8e-9 | 0.614 | 3.47 | 0.18 |

Halos of the simulation's own weight are refused in all parts; halos lighter by one factor fit. The lines for Q1's words are WFI7's, which I may not open, and the law's own amplitudes were not handed over: no Q1 word is given here.

## Blue over red
| part | light | middle | heavy | mean blue over mean red |
|---|---|---|---|---|
| whole | 0.91 +- 0.24 | 0.84 +- 0.19 | 0.64 +- 0.20 | 0.81 +- 0.13 |
| new | 1.00 +- 0.56 | 0.58 +- 0.38 | 0.97 +- 0.36 | 0.86 +- 0.29 |
| old | 0.87 +- 0.30 | 0.93 +- 0.22 | 0.52 +- 0.25 | 0.79 +- 0.14 |

Whole sky, blue: 0.729 +- 0.148, 0.547 +- 0.115, 0.359 +- 0.112; red: 0.800 +- 0.122, 0.653 +- 0.064, 0.558 +- 0.041. Blue is lower by 1.4 errors on the ratio of the means. No word given (lines not in my pages).

## Q2, near (bins 1, 2) against far (bins 3, 4)
| part | near | far | d | d + 2e | d - 2e | word |
|---|---|---|---|---|---|---|
| **new (votes)** | 0.496 +- 0.123 | 0.710 +- 0.081 | -0.214 +- 0.143 | +0.073 | -0.501 | **CANNOT TELL** |
| whole (no vote) | 0.507 +- 0.071 | 0.748 +- 0.046 | -0.242 +- 0.083 | -0.076 | -0.407 | would be REPEATED |
| old (no vote) | 0.513 +- 0.081 | 0.765 +- 0.054 | -0.252 +- 0.097 | -0.058 | -0.445 | would be REPEATED |

The new part has the same sign and nearly the old size, but its error is too large to vote. REPEATED was hardly within its reach: with an error of 0.143 even a true -0.28 is just under 2 errors. The whole-sky line holds the old part that raised the question.

## Q4, shift of the source distances
| part | all means lower by, for f_light = 1 | in errors of 0.0163 | f + 2 full errors | near meets far at | word |
|---|---|---|---|---|---|
| whole | 0.282 | 17.3 | 0.727 | 0.188 (11.5 errors) | **DISTANCES CANNOT MEND IT** |
| new | 0.318 | 19.5 | 0.760 | 0.193 | same |
| old | 0.268 | 16.4 | 0.752 | 0.186 | same |

If each bin moves by its own error instead: 25, 30, 23 errors.

## Known answers (run before the reading)
1. **Planted signal,** simulated profile put as shear on the real source positions, each source with a distance drawn from the authors' shape, lenses and random points through the whole chain: 0.996, 0.998, 1.001 (light, middle, heavy); near bins 0.996, 0.998, 1.001; far 0.996, 0.998, 1.001. With part of the sources made shearless as the count of extra sources asks: 0.983, 0.957, 0.906 without the repair, 0.993, 0.998, 0.999 with it. Passes (0.02). The planted sky has no shape noise.
2. **Cross shear,** chi-square for 7 rings: 5.9, 9.1, 6.8; amplitudes 0.094 +- 0.093, 0.009 +- 0.051, -0.011 +- 0.030. Zero.
3. **Random against random,** half against half: chi-square 10.2, 9.8, 1.8 for 7; amplitudes -0.026, 0.015, -0.002. Zero.
4. Extra sources: round heavy red galaxies up to 1.4 in bins 1 and 2 at 60 to 75 kpc, 1.3 in bin 3, 1.16 in bin 4; light class mostly within 5 per cent, at most 9. As the criteria expected of check (d).

## Choices where the hand-off left room, and what the other choice gives (whole sky)
| choice | other | f_light | d |
|---|---|---|---|
| taken as below | | 0.645 | -0.242 |
| random points on usable cells | on any cell with a source, KiDS's out | 0.652 | -0.248 |
| H from both colours of the light class | each colour its own | 0.645 | -0.242 |
| repair (frozen) | none | 0.618 | -0.265 |
| random signal off (frozen) | left in | 0.641 | not run |

Also chosen: twenty strips with equal numbers of lone lenses, counted from ra 95; old usable cells judged with their own median (16,271 against 16,926 per sq deg); authors' shape joined by straight lines between its points; "a bin counts" stays with the published means when distances are shifted; near and far move together in the distance error of d (apart: 0.144 against 0.143); source weight per lens from rings 60 to 300 kpc; the common 0.04 and own 0.05 are not scaled by the factor.
On the new part: other random points d = -0.213, H by colour -0.217, no repair -0.238. The word stays.

## Worries
- **Bins are not steady.** Whole sky, one bin at a time: 0.38, 0.55, 0.77, 0.72 (bin 1 only for lenses nearer than z 0.13). On the new part bin 1 reads 0.77 and bin 2 0.39, on the old part 0.22 and 0.63. So the low near bins are not the same bin in the two parts; that looks more like scatter than one wrong distance. Single-bin errors were not computed.
- **Most of d sits in the light and middle classes** (near less far -0.47, -0.25, 0.00 on the whole sky). The heavy class, best measured and with the largest repair, shows no gap. One wrong source distance would pull all classes; sources at the lens beyond the repair would show most in heavy red ones. Neither fits well.
- **North 0.667 +- 0.042, south 0.508 +- 0.101**, 1.5 errors apart (redraws of lenses only, looked at after the reading, no vote).
- f_light is a plain mean of three classes, so the noisiest one (light, 0.78) pulls it up; the best single factor is 0.61.
- The repair lifts f_light by 0.03 and takes the extra sources to carry no shear and the light class to have none of its own. If the light class has some, the true repair is larger.
- The divisor uses the lenses' own weights, extra sources included, so rings are weighted slightly by them.
- The simulated table is taken as given; f_light tests it as much as the sky.

## Seen by accident
The session's notes index and the list of recent commits were in front of me from the start. They held: the light at about 0.65 of an ordinary halo in earlier lanes; and, of the first program's checks, that WFI7's sums came back, that its planted signal gave 1.000 1.001 1.002, that its cross shear and random points were zero and that extra sources round heavy red galaxies were found. The criteria page itself names WFI7's 0.66, 0.50, 0.77. No reading of WFI21's first program was seen, and none of this was used.

Programs: `common.py`, `lens_sums.c`, `measure.py`, `step1` to `step6`; outputs `step*.out`; big files in `_external_data/wfi21_blind/`.

Termination line: WFI21 second program; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
