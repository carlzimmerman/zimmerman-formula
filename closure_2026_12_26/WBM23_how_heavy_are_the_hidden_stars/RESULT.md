# WBM23 result: hidden companions are heavier than the wide-pair reading assumed. With measured weights the reading goes from 0.26 / 0.21 to 0.34 / 0.28 of the law's boost and still LEANS NEWTON

2026-12-26. Rules first (29c4855c52; departures D1 to D4 before the fit, 9cdf5c9225). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; **form B predicts Newton for wide pairs, so Newton is no win for it.**

## 1. The weights

WBM21 A1's largest error was the weight of its hidden stars. Their law had been fitted to companions beyond 100 au. The hidden ones that matter are 3 to 100 au out, and there two nearly complete surveys give 104 companions with a weight (74 of Sun-like stars within 25 pc, 30 of red dwarfs within 15 pc).

| | old law | measured |
|---|---|---|
| slope g of q^g | -0.90 | +0.12 (+0.09 +- 0.20) |
| near twins | 3 % | 1 % |
| companions over half their star's mass, counted on the 104 stars | 39 % foretold | **69 of 104 = 66 +- 5 %** |

Checks: the two surveys agree within 1.3 errors (C1); the law describes the counts with chance 0.026, limit 0.01 (C2, a narrow pass: it puts too many at 0.3 to 0.5 and too few at 0.1 to 0.3 and 0.5 to 0.9); planted laws come back within 0.05 (C3). All met.

Rows: 3 to 30 au heavier (+0.62), 30 to 100 au lighter (-0.40), red dwarfs alone -0.57 +- 0.45. **16 more companions have no weight and are probably light; with all of them at 0.1 to 0.3 the slope is -0.32**, between the old law and the measured one, and the law then fits badly (chance 0.001).

## 2. What it does to the reading

24 made-up skies for each truth and footing, planted with the measured law, no real motion read again. Read with the old law, they come back low: Newton as -0.05 / -0.07, the law as 0.93 / 0.90. The measured law lies a third of the way from the old law to the row "hidden stars heavy" (x = 0.31 / 0.30).

| share of the law's boost (0 Newton, 1 the law) | canonical | alt | errors from Newton | from the law |
|---|---|---|---|---|
| WBM21 A1 as it stands | 0.26 +- 0.29 | 0.21 +- 0.25 | 0.9 / 0.9 | 2.6 / 3.2 |
| **way 1: between A1's own rows** | **0.34 +- 0.25** | **0.28 +- 0.22** | 1.3 / 1.3 | 2.7 / 3.3 |
| way 2: the bias seen on the skies taken out | 0.32 +- 0.26 | 0.29 +- 0.22 | 1.2 / 1.3 | 2.7 / 3.2 |
| way 1 and [WBM24](../WBM24_how_many_slip_through/RESULT.md)'s step (more slip through) | 0.39 +- 0.25 | 0.33 +- 0.22 | 1.5 / 1.5 | 2.5 / 3.1 |

**LEANS NEWTON in every line.** The value moves toward the law, the error gets smaller, and the distance from the law stays the same.

## 3. What it is worth

- **It is an added line under A1, not a new vote.** The pairs are A1's, and A1 was itself made after the fact.
- **A1's row "hidden stars heavy" (0.51 / 0.43, CANNOT TELL) can be set aside:** it has no companion under 0.3 of its star, and 22 of 104 are. A1 stays FRAGILE through its other rows.
- **What would change the word:** a share about 0.1 higher on canonical would make it CANNOT TELL. The two steps found here both went that way.
- WBM24's step is a limit taken from the nearest row, and its two ways of counting disagree by 1.6 errors.
- One program. The surveys' stars are nearer than ours, and most are heavier than ours; the red dwarfs, lighter than ours, ask for a somewhat smaller step.
- My guess was 0.38 / 0.31 and LEANS NEWTON.

## 4. Files

`wbm23_fetch.py` (tables from VizieR), `wbm23_surveys.py`, `wbm23_law.py` (`law.out`), `wbm23_sky.py` (`sky.out`, `sum.out`), `queue23.sh`. Survey tables stay outside the repository. Sources: Raghavan et al. 2010 (ApJS 190, 1), Ward-Duong et al. 2015 (MNRAS 449, 2618), Tokovinin 2014 (AJ 147, 86 and 87).

## Added 2026-12-26, after WBM27

[WBM27](../WBM27_heavy_or_light_seen_apart/RESULT.md) weighed companions that Gaia shows apart. Between 25 and 100 au 0.56 +- 0.11 of them are over half their star's mass, as the one law of this page says (0.59); beyond 100 au only 0.45. One law for all separations, as used here, is therefore too heavy for the far ones. With three zones the reading is **0.30 +- 0.25 / 0.24 +- 0.22** in place of 0.34 / 0.28. LEANS NEWTON, as before; not a new vote.
