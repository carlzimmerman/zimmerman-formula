# Criteria for grading G16 on two pulsars of the European Pulsar Timing Array

2026-12-22. Committed alone. **Nothing is graded here.** Written because GNW1 found a paper that meets PRX1 section 7's text for new data on G16.
Canonical a0 = 9.3603e-11 m/s^2, alt 1.1312e-10, never pooled. kappa = 1/2, 5.41 and L* FITTED.

## The data

K. Liu et al., "High-precision timing of seven binary millisecond pulsars with the European Pulsar Timing Array", [arXiv:2611.07363](https://arxiv.org/abs/2611.07363) (v1, 5 November 2026).
It measures how fast the orbit's period changes for three of its seven pulsars.

| pulsar | among the 69 used rows? | graded before? | distance | used here |
|---|---|---|---|---|
| J0125-2327 | no | its spin value, in DPS1; its orbit value never | parallax | yes |
| J1125+7819 | no | never | only a guess from the electron density along the way, with a large assumed error | yes |
| J1741+1351 | yes | yes | parallax | no, dropped |

**Does it meet the rule?** By the letter, yes: orbit timing, pulsars outside the 69, values no grade has used, no calibration on the 69.
Two weak points. The paper does not print accelerations, so one line of arithmetic is needed. PRX1 names no smallest number of pulsars and no precision, and this set is very small.

## This writer is not blind for J0125-2327

While reading error sizes, a mask failed and three numbers of the paper's table on the orbit's period were seen: for J0125-2327 what is left after the paper's own Galaxy model is taken off; for J1125+7819 that model's own term; for J1741+1351 the proper-motion term.
The first gives away how J0125-2327 comes out. It is not written down here. **So the grade must be run by a fresh session that has not opened the paper's table.** The other central values were not seen.
What protects the grade: the predictions for J0125-2327 were committed on 9 December (`closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/dps1_predictions.csv`), and the rules below are DPS1's own.

## How to grade

1. **Quantity.** a = c x (observed rate - proper-motion term - gravitational-wave term) / orbital period, from the paper's table. Positive means away from the Sun. The paper's "intrinsic" column is not used: it already contains a Galaxy model.
2. **Error.** The larger of (a) the observed and proper-motion errors in quadrature, larger side of each, and (b) the error printed for the "intrinsic" column. For J1125+7819 (b) is larger than (a); find out why in the text before unsealing.
3. **Models.** RM-v, RM-phi, the exact field, and the predicted halo at its four masses; DPS1's four census rows; each footing alone. DPS1's code (`dalos`), imported and unchanged, at the paper's own distances. Newton on the ordinary matter beside, no word.
4. **Order.** Build and commit predictions for both pulsars first. Then a script copies the table into a sealed file outside the repository and prints only its hash. Then open it once.
5. **Line.** chi2 over the two pulsars, nothing fitted. A model is EXCLUDED when p < 0.0027 on every census row (the halo: every row and every mass).
6. **Words.** PRX1 7(c) as written. All three readings excluded: FAILS (with the halo too: SHARED FAIL; without: FORM B ONLY). At least one survives: NOT DECIDED. PASSES cannot be reached.
7. **Beside, no word.** Each pulsar alone; DPS1's 24 pulsars with J0125-2327's spin value replaced by this one.

## Checks that must hold

- Known answer: at DPS1's distance the code gives DPS1's stored values for J0125-2327 to 1e-15 m/s^2; a pulsar at the Sun gives 0.
- After opening: observed minus proper-motion minus Galaxy term gives back the paper's "intrinsic" column to rounding.
- Planted truth: a mock made from the exact field, with these errors, must not exclude the exact field.
- Sabotage: errors divided by 100 on that same mock must exclude it. If not, the word is NOT READY.

## What to expect, from error sizes alone

| pulsar | error on the acceleration | widest gap between any two stored models |
|---|---|---|
| J0125-2327 | 6.9e-11 m/s^2 | 3.3e-11 canonical, 3.6e-11 alt |
| J1125+7819 | 1.5e-10 m/s^2 | not computed; to be built first |

The error is about twice the widest gap. The set cannot tell the models apart. Expected word on both footings: NOT DECIDED, SHARED NOT DECIDED, so no change on the card. A FAILS would need a value about three errors from every model, and that would point at the pulsar or its distance before it pointed at gravity.
What would give it power (the widest gap at three errors): for J0125-2327 a distance about eight times better and an orbit rate about three times better, both together. The orbit rate's own error alone is 2.1e-11 m/s^2.

Whether the grade is worth running, and what it does to G16's word, is Carl's decision.

Information only; adopts nothing; changes no gate word.
