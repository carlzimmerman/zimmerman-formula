# WBJ1 result, corrected: the pairs lie halfway between Newton and the law; canonical LEANS BOOST on the line, alt NEITHER, both FRAGILE

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** three notes in [ADDENDUM_B.md](ADDENDUM_B.md). The pairs were read again with every repair in [WBM2](../WBM2_every_repair_at_once/RESULT.md) and [WBM3](../WBM3_orbit_sizes_from_positions/RESULT.md): they stand with Newton there.

**Corrected the same evening ([ADDENDUM_A.md](ADDENDUM_A.md)).** This page first said LEANS NEWTON on both. The mock skies lacked one of the catalogue's cuts, which made hidden stars too strong. The skies were made again with the cut; the words and numbers below replace the first ones.

2026-12-23. **Information only: adopts nothing, moves no gate word, changes no registered label (both stay UNDECIDED).** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone before any program. Not blind to earlier readings; that page lists what was seen.

Two ordinary causes raise our wide-pair value: Gaia's parallax offset and hidden third stars. Here both are put in at once, for the first time, on both Gaia DR4 samples: U, 7,416 pairs inside 250 pc, and R, 13,111 other pairs at 250 to 500 pc.

## Numbers

| | canonical | alt |
|---|---|---|
| U: value with Gaia's correction | 1.1100 | 1.1450 |
| U: Newton's sky / boosted sky | 1.027 / 1.178 | 1.028 / 1.205 |
| R: value with the correction | 1.0625 | 1.0500 |
| R: Newton's sky / boosted sky | 0.990 / 1.140 | 0.991 / 1.169 |
| **both samples: errors above Newton's sky (z_N)** | **+2.12** | **+2.20** |
| **both samples: errors from the boosted sky (z_B)** | **-1.99** | **-2.50** |
| **word** | **LEANS BOOST, FRAGILE** | **NEITHER, FRAGILE** |

- **The pairs lie halfway between the two skies,** about two errors from each. No reading of them is comfortable for either.
- **Canonical sits on the line.** z_B is -1.99 and the line is -2; past it the word would be NEITHER, as on alt. The noise of 64 skies alone moves z by about 0.13. LEANS BOOST is a coin toss with NEITHER and must not be quoted without this.
- **The ordinary causes explain part of the excess, not all.** U's distance from Newton's sky falls from 0.144 / 0.160 to 0.083 / 0.117. R's hardly changes: 0.073 / 0.066 to 0.072 / 0.059, because the corrected skies stand lower too.
- With the correction R passes the pipeline's own window (kappa_fit 1.034 / 1.037, before 1.067 / 1.069), so for the first time it has a vote.

## Rows

| row | canonical: z_N, z_B, word | alt: z_N, z_B, word |
|---|---|---|
| no hidden stars | +2.76, -1.68, the same | +2.86, -2.17, the same |
| share 0.06 | +2.58, -1.85, the same | +2.71, -2.25, the same |
| share 0.373 | +1.53, -2.30, LEANS NEWTON | +1.67, -2.81, LEANS NEWTON |
| share 0.373 in R only | +1.69, -2.19, LEANS NEWTON | +1.85, -2.62, LEANS NEWTON |
| hidden stars in both members | +2.24, -1.98, the same | +2.28, -2.51, the same |
| eccentricities flat | +2.30, -2.26, NEITHER | +2.50, -2.51, the same |
| eccentricities e^1.3 | +2.06, -2.10, NEITHER | +2.15, -2.58, the same |
| systematic errors doubled | +1.34, -1.31, CANNOT TELL | +1.35, -1.48, CANNOT TELL |
| no parallax correction (R has no vote) | +2.30, -0.47, the same | +3.18, -0.79, BOOST SIDE |
| U alone | +1.45, -1.16, CANNOT TELL | +2.30, -1.10, LEANS BOOST |

Shown, no vote: R alone +2.01, -1.99 / +1.55, -2.83; upper band edge z_B -2.56 / -3.37.

## What decides it

**Less than the first version of this page said, the share of hidden third stars.** With the catalogue's cut in the skies, most pairs that a hidden star makes fast are thrown out, as they were on the sky, and the rest move the value half as much. The main row takes the published share 0.179. By a straight line through the four shares run, Newton's sky is within 2 errors above about 0.23 / 0.26, and fits with nothing left over only if nine pairs in ten hide a star, which is not credible. [WBJ3](../WBJ3_hidden_share_from_speeds/RESULT.md) reads the share from the pairs' own speeds.

## What is not explained

**R's near and far halves disagree by 2.9 errors, on both footings.** With both causes in, the near half (250 to 375 pc) lies 3.5 / 3.4 errors above Newton's sky and would read BOOST SIDE; the far half lies on it and would read LEANS NEWTON / NEWTON SIDE. Neither the correction nor hidden stars at one share explains that. Until it is understood, the joint number is an average of two parts that do not agree.

## What can be said

- With the two known ordinary causes in, wide pairs still run about two errors faster than Newton allows, and about two errors slower than the law asks for. That is no sound sign of new gravity, and it does not exclude it.
- Form B predicts Newton for wide pairs, so what is left over counts mildly against it, as it does against ordinary gravity.
- G2 and G15 keep their words. By the rules no second program follows a "leans".

## Checks

K1 to K4 and K6 pass. K1 to K3 do not see the fault that was repaired: without hidden stars almost no Newtonian pair comes near the missing cut. Hidden stars in every pair raise Newton's value by 0.108 or more. Of made-up Newton skies read as data 94 / 98 in 100 get NEWTON SIDE and none BOOST SIDE; of boosted ones 95 / 99 in 100 get BOOST SIDE and none NEWTON SIDE. The method could have told the two apart; the real pairs fell between. A separate piece of arithmetic (`wbj1_second_route.py`, output `wbj1_second_route_A.out`) gives the same z values.

The guess written beforehand (z_N +0.6, z_B -4, NEWTON SIDE) was wrong.

## What would settle it

First the reason for R's two halves ([WBJ2](../WBJ2_why_the_halves_disagree/)). Then more pairs with smaller errors (Gaia DR5), and a measured share of hidden stars in these same pairs. This lane is not run again on these pairs with the same inputs.

## Files

`wbj1.py` (catalogues, skies), `wbj1_cut.py` (the missing cut), `wbj1_grade.py` (word), `wbj1_second_route.py`, their `.out` and `.json` files (`_A` = with the cut, valid; without `_A` = first run, replaced), `DEPARTURES.md`, `ADDENDUM_A.md`. Older work used unchanged: [PZA1](../../closure_2026_12_22/PZA1_star_by_star_parallax/README.md) (correction), [DR4CS1](../../closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md) (second sample, mock skies), [TRIP1](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING7/TRIP1_triple_contamination_model/RESULT.md) (hidden stars, after arXiv:2612.01848).
