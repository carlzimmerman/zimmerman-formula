# WMC1 result: DR4's own mass calibration against the low-mass wide-binary excess

POST HOC, information only. Run by `FROZEN_CRITERIA.md` (commit 68bcc13d89, committed alone before any WMC1 number).
Code `wmc1_run.py`, `wmc1_twins.py`; outputs `wmc1_results.out/.json`, `wmc1_results_MUT_sign.out/.json`,
`wmc1_twins.out/.json`. Changes no registered word. kappa = 1/2 and 5.41 FITTED. Footings never pooled (at fixed s
a0 does not enter; the s / r_M rows are printed per footing). Rule 6 stays ADOPTED. Adopts nothing. Nothing here says
the data confirm, support or rule out a theory; form B and LCDM both predict Newton for these pairs.

## Word

**NO WORD.** Both twins miss their frozen pass marks: T1 (planted error) reads EXPLAINED in 7 of 10 seeds (needs 8),
T2 (null) keeps |D_after| < 2 sigma in 3 of 10 (needs 8). The rule alone, on the real data, gives **EXPLAINED**;
that word does not stand.

## Numbers (real data, 7,416 pairs)

| row | value |
|---|---|
| K1: D_before (low minus high mass half, fixed s) | +0.0611 +- 0.0183, 7 of 7 bins (AST1 +0.061): PASS |
| D_after, BMS1 primary r(M_G) per star | -0.0022 +- 0.0210 (boot 0.0184, calibration 0.0102) |
| reduction R | +0.0633 +- 0.0102 (6.2 sigma) |
| fixed s / r_M, canonical and alt (identical by construction) | +0.0543 +- 0.0197 -> -0.0120 +- 0.0195 |
| M1 mutant (r -> 1/r) | D_after +0.1248: NOT EXPLAINED (MADE WORSE), as required |
| V1: pairs with both stars M_G <= 9 (2,853) | +0.0164 +- 0.0422 -> -0.0310 +- 0.0447 (no measurable split to explain) |
| V2: BMS1 system-light r(M_G) | D_after +0.0402 +- 0.0196 (one third removed) |
| V3: overall weighted mean r_b, all pairs | +0.0452 +- 0.0094 -> +0.0458 +- 0.0093 (unchanged) |

## Why the twins fail, and what the run still shows (information)

- **T2 was badly framed in the criteria.** Applying BMS1's correction to a model sample whose masses are already right
  is a wrong correction, so it must push D negative by the size of the correction. It does, in every seed
  (R = +0.035 to +0.053, D_after about -0.05). The criteria asked T2 to stay near zero; that cannot happen. It is
  reported, not re-written.
- **T1 misses by one seed.** Its 3 misses are PARTLY EXPLAINED, where D_before happened to be low for that subsample.
  The correction itself recovers every time (R = +0.040 to +0.056).
- **Information: the size matches.** Planting BMS1's measured calibration error in Newtonian model samples gives
  D_before +0.003 to +0.079 (mean +0.043). Correct masses give -0.041 to +0.037 (mean -0.005). The data's +0.061 sits
  in the planted range. So the low-mass excess has the size and sign that DR4's own dynamical-mass offset would make.
- **The main limit: extrapolation.** In 61.5 % of the pairs the fainter star has M_G > 9, beyond BMS1's last
  evaluable bin (8-9, 14 points, ln r = +0.090 +- 0.024). Those stars take the 8-9 value held flat, so the result
  rests on it. Among the 2,853 pairs inside BMS1's reach there is no measurable mass split (V1).
  - BMS1's second estimator (system light) removes only a third (V2).
- **The overall excess is not touched.** The correction removes the mass dependence, but the all-pair mean r_b stays
  +0.045 (V3). A star-by-star mass error of this shape moves pairs between halves; it does not lower the level, which
  the frozen gamma fit's kappa nuisance would also absorb (BMS1: gamma-hat shift +0.0003 / +0.0016).

## Reading for the record (information only)

The mass dependence that AST1 found is what DR4's own dynamical masses say the catalogue's mass relation gets wrong:
too high for M_G 3-7 stars, too low for M_G above about 8. With that offset put in, the dependence disappears. But
this rests on one 14-point bin extrapolated over most of the sample, and the twin design failed its own marks, so it
is NO WORD. It explains the excess's mass dependence, not its level. A decisive version needs DR4 dynamical masses for
M_G 9-11 M dwarfs (astrometric-orbit or SB2 systems below 0.5 Msun), which the BMS1 query did not reach.
