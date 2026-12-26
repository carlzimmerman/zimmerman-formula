# STW1 addendum A1, second program

Written from `ADDENDUM_A1.md` alone. In the lane's folder only the two pages, `stw1_distances.csv` and `stw1_kcor_tables.json` were opened. Program `b_stw1_a1.py`; everything it prints is in `b_stw1_a1.out`.

## Checks

- **(a) PASS at the real scatter.** The unused discs scatter by 0.050 dex in speed about a smooth surface. In six made-up surveys at 0.05 the recipe gives a0 back to -0.001 and the fall to +0.004 (as found -0.065 and -0.198); at 0.06 to within 0.002 and 0.009. **A harder case I added, twice the real scatter, FAILS:** fall -0.057. The cause was found on made-up discs before any real number was read: the floor of 0.05 under the completeness. Without it the fall is -0.010.
- **(b) PASS.** The formula is within 0.02 of the listed completeness for 0.999 of 156,411 sources.
- **(c) PASS.** Both words, all lines and all errors of PLG1's second program come back exactly. DESI's 2,964 discs, built anew with the old cut, are the stored ones.

## Test 1: 18,264 discs, 15,237 in the range, 13,024 after the cut

| | result | word |
|---|---|---|
| F1 | -0.487 +- 0.015 | the effect is there |
| F2 | -0.159 +- 0.022, a third of F1 | **PARTLY** |
| F3 | +0.118 dex (0.600 to 0.787), error about 0.005 | shown |
| F4 | +0.079 +- 0.038, 61 discs, W 0.785, N 0.654 | **STANDS**, by a hair: the line of 2 errors is at 0.076 |

| rows | fall | F4 |
|---|---|---|
| star masses alone | -0.445 +- 0.015 | +0.191 |
| weights alone | -0.416 +- 0.027 | +0.174 |
| cut alone | -0.287 +- 0.015 | +0.152 |
| recipe, cut at 12 | -0.052 +- 0.023 | +0.025 +- 0.036, GONE |
| tables 4 and 5 / 13 and 14 alone | -0.144 / -0.168 | |
| bluer than 0.65, as found / recipe | -0.371 / -0.055 +- 0.025 | +0.115 (blue look-alikes) |
| redder than 0.65, as found / recipe | -0.658 / -0.240 +- 0.031 | |
| ALFALFA, as found / recipe | -0.094 +- 0.040 / -0.019 +- 0.042 | |
| FASHI's distances as on 70 | not changed by it | +0.032 +- 0.040, GONE |

PLG1's own radio discs, for comparison: -0.354 +- 0.048 as found, -0.071 +- 0.066 after the recipe.

F4 by sample: SPARC +0.173 +- 0.071, STANDS; the others +0.041 +- 0.029, GONE. Without the eight SPARC galaxies that have no light at the 26th isophote: +0.026 +- 0.037, GONE.

## Test 2: PLG1's part A

| light, list | word | L1 | L2 | L3 | L4 |
|---|---|---|---|---|---|
| frozen, unchanged | CANNOT TELL | +0.089 +- 0.211, neither | +0.353 +- 0.253, 1.40 errors, pass | pass | pass |
| frozen, corrected | **THE LAW COMES OUT BY ITSELF** | +0.032 +- 0.193, pass | +0.160 +- 0.242, 0.66 errors, pass | pass | pass |
| three times, unchanged | IN PART | +0.148 +- 0.161, pass | +0.367 +- 0.163, 2.25 errors, neither | pass | pass |
| three times, corrected | **THE LAW COMES OUT BY ITSELF** | +0.087 +- 0.148, pass | +0.171 +- 0.146, 1.17 errors, pass | pass | pass |

L3 is a gas slope of -0.090, -0.085, -0.089 and -0.084 in the four cases; L4 is 0.37 to 0.41 and 1.06 to 1.13.

The word is PLG1's name for this ending. By the page it is the ordinary picture and no win for the law.

L2 passes because the climb of the measured a0 goes from -0.089 to +0.105 (radio -0.024 to +0.128, DESI -0.156 to +0.078). What halos of light give hardly moves: +0.278 to +0.277 with three times the light. This is below the 1.4 to 2.0 errors the page expected.

**The page's rows**

| changed alone | frozen | three times | L2 in errors |
|---|---|---|---|
| star masses | CANNOT TELL | IN PART | 1.05 / 2.02 |
| weights | all four pass | all four pass | 1.26 / 1.92 |
| cut | CANNOT TELL | all four pass | 1.11 / 1.80 |
| weights and cut | all four pass | all four pass | 0.96 / 1.39 |
| DESI without the speed cut | CANNOT TELL | IN PART | 1.38 / 2.22 |
| corrected, cut at 12 | all four pass | all four pass | 0.55 / 0.90 |

**PLG1's own twelve rows on the corrected list.** Three times the light: 11 keep the word; stars on DESI's lighter scale gives IN PART (L2 2.22 errors). Frozen light: 7 keep it; KiDS alone, DECADE alone, rings 65 to 300 and DESI discs alone give CANNOT TELL (L1's error passes 0.20), bare halos alone gives IN PART (L4).

On PLG1's rule both words are therefore FRAGILE.

## What I think is wrong or weak in the recipe

1. **The cut at 8 does not finish the job on the unused discs.** The fall left goes -0.159, -0.076, -0.052, -0.050, -0.004 with the cut at 8, 10, 12, 15, 20 (errors 0.02 to 0.035). F2's and F4's words hang on that choice. What is left sits in heavy and red discs: +0.060 at star mass 9.3 to 9.8, -0.280 +- 0.055 at 10.7 to 11.2.
2. **The made-up surveys are too kind.** In the real list 5.4 per cent of the discs lie at the lower limit of -1.5 in log a0; in a made-up survey 0.2 per cent. The share grows with star mass (3.7 to 9.8 per cent) and shrinks with the cut (2.6 per cent at 20). Weak broad lines measured too narrow would do this. That is a guess; it was not tested.
3. **The floor of 0.05** fails on made-up discs at twice the real scatter. On the real discs taking it away changes nothing (-0.155).
4. **Tried and not the cause:** KMP3's 4,635 lines in the table start at signal to noise 10, not 8. Cutting them at 10 leaves -0.162. Second-order terms in the two masses leave -0.186.
5. **PLG1's errors do not count the scatter from which discs are drawn,** and repeating discs hides that the weights lower the number that counts. L2's error on the corrected list is too small by that amount. The number came afterwards, see the last section: 0.043 for the climb, which moves L2 from 1.17 to 1.13 errors.

## Unclear on the page, and what I took

- Range of star mass: the corrected mass for both F1 and F2, so both start from the same discs; F1's own reading uses the uncorrected masses.
- "Turned into log a0": the a0 at which the law gives the disc's pull exactly, held within 1.5 of the sample's.
- "0.2 dex broader": in line width. Signal to noise then falls as width to the -0.5 below 400 km/s and to the -1 above, as in FASHI's own column.
- "All radio discs at hand": the 24,911 of the table, plain least squares.
- Gas share, and with it the lean term of the speed, made again from the corrected star mass.
- F4: the star masses of the discs with curves corrected as well; ALFALFA stays on 70; pooled look-alikes weighted.
- Weights by repeating: 4 / completeness, rounded. DESI's discs once each.
- DESI's own star masses (`lmd`), which place the halos, left alone. Limits 8.5 to 11.5 put on the corrected mass: one disc fewer.

## PLG1's lines on the new discs

After the reading, no vote. Program `b_stw1_a1_new.py`, output `b_stw1_a1_new.out`. The 13,024 unused FASHI discs of F2; halos from part A's two lines of light on the corrected list (A 11.695, B 0.641 frozen; 11.786, 0.667 three times).

**Known answer: PASS.** Six made-up surveys each: gas slope planted 0, back +0.0001; planted -0.050, back -0.0521. As found, without the recipe: +0.0060 and -0.0462. The weighted reading gives part A's own a0 and climbs back to 0.0001.

**Speeds**

| discs | number | a0 (1e-10) | climb | gas slope |
|---|---|---|---|---|
| new, recipe | 13,024 | 0.787 | +0.061 +- 0.018 | -0.0463 +- 0.0024 |
| new, cut at 12 | 8,400 | 0.835 | +0.123 +- 0.020 | -0.0622 +- 0.0029 |
| new, cut at 20 | 3,321 | 0.791 | +0.160 +- 0.036 | -0.0773 +- 0.0037 |
| new, as found | 15,237 | 0.600 | -0.013 +- 0.014 | -0.0201 +- 0.0023 |
| PLG1's own radio, recipe | 1,766 | 0.699 | -0.004 +- 0.087 | -0.0586 +- 0.0064 |

**Halos less speeds** (errors of L1 and L2 from part A: 0.193 and 0.242 frozen, 0.148 and 0.146 three times)

| discs | level, frozen | level, three times | climb, frozen | climb, three times | gas, frozen / three times |
|---|---|---|---|---|---|
| new, recipe | +0.033 (0.17 errors) | +0.103 (0.70) | +0.188 (0.77) | +0.204 (1.40) | -0.006 / -0.001 |
| new, cut at 12 | -0.015 (0.08) | +0.056 (0.38) | +0.156 (0.64) | +0.173 (1.19) | +0.003 / +0.007 |
| new, cut at 20 | -0.035 (0.18) | +0.039 (0.26) | +0.140 (0.58) | +0.156 (1.07) | +0.003 / +0.006 |
| new, as found | +0.103 (0.53) | +0.172 (1.16) | +0.267 (1.10) | +0.283 (1.94) | -0.043 / -0.039 |
| PLG1's own radio, recipe | +0.003 (0.01) | +0.069 (0.47) | +0.272 (1.12) | +0.294 (2.01) | -0.016 / -0.013 |

On the new discs, after the recipe, level and climb stay within 2 of part A's errors with both tables of light, at every cut. The halos climb more steeply than the speeds in every row.

**Point 5.** Discs of the corrected list drawn again, each with its weight: the climb of the speeds is uncertain by 0.043. L2 with that added in squares: 0.65 errors frozen (from 0.66), 1.13 three times (from 1.17).

**To keep in mind**

- L1's and L2's errors are part A's. They come mostly from the light, which is the same light here, so this is a new test of the speeds only.
- The measured climb and gas slope move with the cut by more than their errors (+0.061 to +0.160; -0.046 to -0.077). The halos' gas slope moves along with it (-0.047 to -0.071, three times).
- PLG1's own radio discs read this way come to 2.01 errors in the climb with three times the light, where part A's row "radio discs alone" has 1.48. Here DESI's star mass comes from the line, the range starts at 9.3, and L2's error is that of the whole list.

**What I chose**

- The line: DESI's star mass = 10.366 + 1.352 (own - 10.4), plain least squares over the 2,262 radio discs that pass the cut, scatter 0.194 dex. No scatter is put on the new discs.
- "As found": the same A and B and the same errors; the line fitted again on uncorrected masses (10.332, 1.337).
- PLG1's own radio discs: the same range of mass and distance as the new ones, and DESI's star mass from the line too.
- Gas slope: PLG1's fit with weights; each side with its own a0.

Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
