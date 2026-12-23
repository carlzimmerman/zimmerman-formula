# WBJ1 result: LEANS NEWTON on both, FRAGILE; the share of hidden third stars decides it

2026-12-23. **Information only: adopts nothing, moves no gate word, changes no registered label (both stay UNDECIDED).** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone before any program. Not blind to earlier readings; that page lists what was seen.

Two ordinary causes raise our wide-pair value: Gaia's parallax offset and hidden third stars. Here both are put in at once, for the first time, on both Gaia DR4 samples: U, 7,416 pairs inside 250 pc, and R, 13,111 other pairs at 250 to 500 pc.

## Numbers

| | canonical | alt |
|---|---|---|
| U: value with Gaia's correction | 1.1100 | 1.1450 |
| U: Newton's sky / boosted sky | 1.039 / 1.193 | 1.035 / 1.224 |
| R: value with the correction | 1.0625 | 1.0500 |
| R: Newton's sky / boosted sky | 1.008 / 1.160 | 1.007 / 1.197 |
| **both samples: errors above Newton's sky (z_N)** | **+1.70** | **+1.90** |
| **both samples: errors from the boosted sky (z_B)** | **-2.51** | **-3.00** |
| **word** | **LEANS NEWTON, FRAGILE** | **LEANS NEWTON, FRAGILE** |

- **The pairs lie between the two skies,** nearer to Newton's. On both footings they are still almost two errors above it.
- **Alt sits on the line.** z_B is -2.9995 and the line for NEWTON SIDE is -3. The 64 skies alone move it by 0.15, so on alt the choice between the two words is a coin toss.
- **The ordinary causes explain part of the excess, not all.** U's distance from Newton's sky falls from 0.144 / 0.160 to 0.071 / 0.110; R's from 0.073 / 0.066 to 0.055 / 0.043.
- With the correction R passes the pipeline's own window (kappa_fit 1.034 / 1.037, before 1.067 / 1.069), so for the first time it has a vote.

## Rows

| row | canonical: z_N, z_B, word | alt: z_N, z_B, word |
|---|---|---|
| no hidden stars | +2.74, -1.71, LEANS BOOST | +2.97, -2.33, NEITHER |
| share 0.06 | +2.42, -1.94, LEANS BOOST | +2.57, -2.56, NEITHER |
| share 0.373 | +0.39, -3.56, NEWTON SIDE | +0.56, -4.05, NEWTON SIDE |
| share 0.373 in R only | +0.70, -3.25, NEWTON SIDE | +1.11, -3.62, NEWTON SIDE |
| hidden stars in both members | +1.66, -2.64, the same | +1.74, -3.06, NEWTON SIDE |
| eccentricities flat | +1.87, -2.73, the same | +1.99, -3.10, NEWTON SIDE |
| eccentricities e^1.3 | +1.63, -2.69, the same | +1.79, -3.13, NEWTON SIDE |
| systematic errors doubled | +1.06, -1.66, CANNOT TELL | +1.16, -1.84, CANNOT TELL |
| no parallax correction (R has no vote) | +2.15, -0.69, LEANS BOOST | +3.00, -1.13, LEANS BOOST |
| U alone | +1.25, -1.39, CANNOT TELL | +2.24, -1.45, LEANS BOOST |

Shown, no vote: R alone +1.57, -2.54 / +1.12, -3.30; upper band edge z_B -2.88 / -3.68.

## What decides it

**The share of our pairs that hold a hidden third star.** The main row takes the published 0.179. After the fact, by a straight line through the four shares run: below about 0.12 / 0.15 Newton's sky is more than 2 errors off; above about 0.27 / 0.16 the boosted sky is more than 3 off. Newton's sky would fit with nothing left over at about 0.45, two and a half times the published share. Nobody has measured the share in these pairs.

The inner pairs (kappa_fit) do not fix it: U asks for few hidden stars, R for about the published share, and the shape of the orbits moves the same number.

## What is not explained

**R's near and far halves disagree by 3 errors, on both footings.** With both causes in, the near half (250 to 375 pc) lies 0.157 / 0.169 above Newton's sky and would read BOOST SIDE; the far half lies 0.033 / 0.025 below it and would read NEWTON SIDE. Neither the correction nor hidden stars at one share explains that. Until it is understood, the joint number is an average of two parts that do not agree.

## What can be said

- With the two known ordinary causes in, wide pairs give no sound sign of new gravity, and they do not exclude it.
- They lean against the law acting on wide pairs without a screen. Form B, which predicts Newton for them, is left standing together with ordinary gravity; that is no win over it.
- G2 and G15 keep their words. By the rules no second program follows a "leans".

## Checks

K1 to K4 and K6 pass. The skies without hidden stars give DR4CS1's numbers to four digits. Hidden stars in every pair raise Newton's value by 0.33 or more. Of made-up Newton skies read as data 88 / 98 in 100 get NEWTON SIDE and none BOOST SIDE; of boosted ones 94 / 99 in 100 get BOOST SIDE and none NEWTON SIDE. The method could have told the two apart; the real pairs fell between. A separate piece of arithmetic (`wbj1_second_route.py`) gives the same z values.

The guess written beforehand (z_N +0.6, z_B -4, NEWTON SIDE) was too kind to Newton.

## What would settle it

A measured share of hidden stars in these same pairs, to about 0.05: imaging sharper than Gaia's, speeds of single stars over years, or Gaia DR5. Then the reason for R's two halves. This lane is not run again on these pairs with the same inputs.

## Files

`wbj1.py` (catalogues, skies), `wbj1_grade.py` (word), `wbj1_second_route.py`, their `.out` and `.json` files, `DEPARTURES.md`. Older work used unchanged: [PZA1](../../closure_2026_12_22/PZA1_star_by_star_parallax/README.md) (correction), [DR4CS1](../../closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md) (second sample, mock skies), [TRIP1](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING7/TRIP1_triple_contamination_model/RESULT.md) (hidden stars, after arXiv:2612.01848).
