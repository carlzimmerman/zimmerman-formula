# HFL3 RESULT: halo shapes with the faint outer light as flat as it is measured

> **Correction, 22 December 2026 (found while freezing [`HFL5`](../HFL5_cold_halo_shape/FROZEN_CRITERIA.md)).** This page lets the law's halo run on to all radii. Form B as adopted does not: by its rule 6 the law's halo ends at the third caustic, 30 to 72 kpc/h
> for these galaxies, and nearly all of Euclid's points lie outside it, where the rule puts ordinary cold dark energy. So what this page says about "the present field", "the round reading" or "form B" holds for **the law without its edge, not for form B as adopted**. Its numbers and words stand for that. HFL5 computes form B with its edge.

**The theory's present field falls short of Euclid's halo shapes on both footings: 0.047 on canonical and 0.051 on alt against 0.146 +- 0.015 for all red galaxies, 6.7 and 6.5 errors too little, 4.5 and 4.0 at the top of its range. The round reading does worst (0.008). An independent program, given the same outer-light factors, agrees.**
**The window law with sharp balls comes out on the number at the middle of the inputs, 0.140 / 0.154, but its range is wide (0.090 to 0.217 / 0.098 to 0.237), so this is weak support.** The independent program agrees (0.146 / 0.161). By mass the fit is poor: too little stretch for the lightest galaxies and too much for the heaviest, which average out.
SHORT means that the galaxy's own light does not make the measured stretch in that field. Either something stretched and unseen sits there too, or the field equation is another one. More mass is needed around these galaxies in any case.

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted. Footings canonical and alt, never pooled. Not blind: the measured numbers, and HFL1's and HFL2's answers, were known before the rules were frozen (38cf631a47).

## In plain words

HFL1 and HFL2 found that nearly all of a predicted halo stretch comes from the faint light far outside a galaxy, and both had to guess how flat that light is. Here the guess is replaced by factors taken from a measurement: 45,508 galaxies turned to a common axis and added up ([arXiv:1404.2123](https://arxiv.org/abs/1404.2123)).
From it another agent set factors, with several judgements on the way: the outer light is rounder than the body, 0.42, 0.48 and 0.74 of the body's flattening for light, medium and heavy red galaxies. Every prediction drops. The present field, which needed the guess at its most generous, now falls short. The sharp balls, which were too flat with the guess, land on Euclid's number.

The idea came after the sharp balls had come out too flat. It was not tuned: another agent, which was not told what the numbers were for, set them, and they were used as they came. But the direction of the change was known beforehand.

## Result

Each number is the law's shape signal over the **measured** round signal, as Euclid gives it; it is not the stretch of the law's own halo, which makes only part of the round signal. In brackets the range the inputs allow, then measured minus law at the middle in errors of the measurement, then the word.
ON = on the number (it looks at the middle only). "within" = within the brackets: the range reaches the data, even if the middle is far off; it decides nothing.
FLAT-A is the field of the theory's action for a flattened galaxy. The round reading (form B's, adopted only for the rows at the Sun) takes the matter as if it were round. P, S-gauss and S-poisson are the window law with sharp balls and with two soft windows; T(...) are versions that act only inside dense balls.

| canonical | measured | **present field (FLAT-A)** | **P, sharp balls** | S-gauss | S-poisson |
|---|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.202 +- 0.039 | 0.017 [0.008, 0.034], +4.7, SHORT | 0.073 [0.037, 0.120], +3.3, SHORT (FRAGILE) | 0.051 [0.020, 0.094], +3.8, SHORT (FRAGILE) | 0.026 [0.009, 0.058], +4.4, SHORT |
| red, 10.5 to 11 | 0.110 +- 0.022 | 0.035 [0.019, 0.062], +3.4, SHORT (FRAGILE) | 0.114 [0.068, 0.178], -0.2, ON | 0.089 [0.047, 0.148], +0.9, ON | 0.055 [0.025, 0.102], +2.5, within |
| red, 11 to 11.5 | 0.163 +- 0.022 | 0.068 [0.042, 0.112], +4.2, SHORT (FRAGILE) | 0.188 [0.128, 0.285], -1.1, ON | 0.158 [0.101, 0.247], +0.2, ON | 0.110 [0.064, 0.181], +2.4, within |
| **all red** | 0.146 +- 0.015 | **0.047 [0.027, 0.080], +6.7, SHORT** | **0.140 [0.090, 0.217], +0.4, ON** | 0.114 [0.067, 0.183], +2.2, within | 0.075 [0.040, 0.130], +4.8, within |

| alt | measured | **present field (FLAT-A)** | **P, sharp balls** | S-gauss | S-poisson |
|---|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.202 +- 0.039 | 0.019 [0.009, 0.037], +4.6, SHORT | 0.080 [0.040, 0.132], +3.1, within | 0.056 [0.022, 0.103], +3.7, SHORT (FRAGILE) | 0.029 [0.010, 0.063], +4.4, SHORT |
| red, 10.5 to 11 | 0.110 +- 0.022 | 0.038 [0.020, 0.068], +3.2, within | 0.125 [0.075, 0.195], -0.7, ON | 0.098 [0.051, 0.162], +0.6, ON | 0.060 [0.028, 0.111], +2.2, within |
| red, 11 to 11.5 | 0.163 +- 0.022 | 0.074 [0.046, 0.122], +4.0, within | 0.206 [0.140, 0.313], -1.9, ON | 0.173 [0.111, 0.270], -0.5, ON | 0.121 [0.070, 0.198], +1.9, ON |
| **all red** | 0.146 +- 0.015 | **0.051 [0.030, 0.087], +6.5, SHORT** | **0.154 [0.098, 0.237], -0.6, ON** | 0.125 [0.073, 0.201], +1.4, ON | 0.082 [0.044, 0.142], +4.3, within |

- The round reading of form B is SHORT in every column on both footings: 0.008 for all red, 8.8 errors at the edge.
- Versions that switch off outside dense balls, all red: T(5.55) 0.135 / 0.146, ON; T(178) 0.081 / 0.080, within.
- **The lightest red galaxies are the weak spot.** Every law tried falls short of their 0.202 +- 0.039 by 3 to 5 errors at the middle inputs, sharp balls included. The predictions rise with mass; the measurement does not (one constant fits its three columns, HFL2).

## What it means

- **For the theory as it stands.** Its field equation does not make these halo shapes out of the visible matter. Either something stretched and unseen has to be there, or the field equation is another one. With the stars as listed the law makes about 0.6 to 0.7 of the round signal, so more mass is needed anyway; to close the gap
  it would have to carry 0.25 +- 0.04 (alt 0.27 +- 0.05) of the starlight's stretch, or 0.36 +- 0.04 (alt 0.41 +- 0.05) with the round reading (`hfl3_rest.out`, after the fact; errors of the measurement only). Round hot gas alone would not do that, with these stars and these factors.
- **For the window law.** With sharp balls the missing mass would have to be round on average, -0.02 +- 0.05 (alt -0.08 +- 0.06), with the stars as listed. The lightest column asks for 0.38 +- 0.15 (alt 0.44 +- 0.20), and with 1.7 times the stars the missing mass would have to lie across the galaxy on canonical (-0.25 +- 0.10).
  One test is passed at the middle of the inputs. The same law still bends light too weakly (`../BLW_window_law/BLW4_lensing/`) and needs a cut at small sizes to be healthy (`BLW5_relativity`).
- **At the Sun**, in unfinished numbers of `BLW1_discs`, sharp balls pull too hard toward the disc: 85 to 115 / 91 to 122 against 66.4 +- 2.2 Msun/pc^2. So does the present field, less badly: 72 to 92 / 75 to 97.
- The change that brings the window law's pull at the Sun down also makes its halos rounder: `../HFL4_peaked_window_halo_shape/`.

## If the missing mass is an ordinary cold halo (after the fact, `hfl3_rest.out`, decides nothing)

Simulations of ordinary cold halos, with red galaxies turned away from their halos by about 35 degrees, give a halo stretch of **0.195** of the starlight's once their galaxies, which are too round, are matched to real ones; the raw value is 0.285 ([arXiv:1507.04301](https://arxiv.org/abs/1507.04301), sections 4.3.6, 4.3.8 and 5; its authors
compare 0.195 with real red galaxies). Give the missing mass that stretch and all red galaxies come out at (raw value in brackets):

| | canonical | alt |
|---|---|---|
| present field plus such a halo | 0.110 (0.140) | 0.105 (0.129) |
| round reading plus it | 0.071 (0.101) | 0.062 (0.086) |
| P, sharp balls, plus it | 0.192 (0.216) | 0.195 (0.214) |
| S-gauss plus it | 0.173 (0.200) | 0.173 (0.195) |
| S-poisson plus it | 0.136 (0.164) | 0.133 (0.156) |
| such a halo alone, no law | 0.195 (0.285) | the same |

Measured: 0.146 +- 0.015. With such a halo the present field stays 2.4 / 2.7 errors short, sharp balls are 3.1 / 3.3 too much, and the ordinary halo alone, without any law, is 3.3 too much. None of these three matches; the two soft windows lie within two errors at the middle of their inputs (S-poisson 0.7 / 0.9 short, S-gauss 1.8 too much). With 1.7 times the stars the present field's sum is 0.095 / 0.087, 3.4 and 3.9 errors short.
This is not cold dark energy inside this theory: how such a halo is shaped in this theory's field has not been computed. The simulated galaxies have log M* 9.5 to 11 and z 0.2 to 0.6, not quite Euclid's.

## What the words hang on

- **On the factors for the outer light, which were set once.** They come from a measurement and several judgements (`shape/NOTE.md`): the outer value itself, 7 to 10 per cent for turning errors, and how far outer and inner shape go together (60 +- 25 per cent; the two extremes give 0.34, 0.38, 0.60 and 0.49, 0.55, 0.84). The independent repeat used the same factors.
  With the outer light as flat as the body the present field is not SHORT (HFL1) and P is too flat at the middle (HFL2). All three factors would have to be 1.36 (canonical) or 1.22 (alt) times larger before the present field's gap at the top edge drops below three errors.
- **The largest single error named in the note goes upwards.** If all of the roundness of the added-up images came from galaxies turned by a wrong angle, the factors would be near 0.7, 0.7 and 0.9. All red would then be (`hfl3_turn.out`, after the fact): present field 0.058 [0.034, 0.099] / 0.063 [0.037, 0.107],
  6.0 / 5.6 errors short at the middle and 3.2 / 2.6 at the edge, so SHORT on canonical and SHORT (FRAGILE) on alt; P 0.185 / 0.202, within, no longer on the number; S-gauss 0.149 / 0.163, on the number.
- The factors are defined with 1 - b/a, the estimator uses (1 - q)/(1 + q). Turning one into the other lowers them by 4 to 12 per cent and the all-red numbers by about 5 per cent: present field 0.045 / 0.049, P 0.131 / 0.144. No all-red word of these two changes.
- The two heavier columns of the present field are a coin toss: 3 to 10 per cent in the factors moves them between SHORT (FRAGILE) and within. The footings do not really differ there.
- The ranges add in quadrature. With every input pushed up at once the present field reaches 0.158 / 0.171, above the measured number.
- 69 per cent of the present field's signal (with the outer light as flat as the body) comes from light beyond 6 half-light radii, 45 per cent from beyond 10 and 14 per cent from beyond 20, where light profile and flattening are carried on from further in.

The numbers 1.36 / 1.22, 3 to 10 per cent, 0.158 / 0.171 and 69 / 45 / 14 are the repeat's (`blind/`).

## Independent repeat

**Present field and round reading: AGREES.** The same factors were used, so this repeats the calculation, not the factors. Another agent, with the program it wrote for the repeat of HFL1, got 0.045 [0.029, 0.081] / 0.050 [0.032, 0.088] for all red, SHORT on both footings (4.4 and 3.9 errors at the top edge), the same word as here in every column on both footings, and the round reading SHORT everywhere (`blind/RESULT_FLAT.md`).
It was not fully blind: the title of an earlier commit had shown it the all-red pair of the present field. The column values and the round reading were not seen. Several points in the section above are its criticisms.

**Window law: AGREES for all red; one column word differs.** The agent that had repeated HFL2 ran its own program with these factors, without seeing a number of this page (`blind/RESULT_WINDOWS.md`; its outputs, there called `out/`, are in `blind/outputs/`).

| P, canonical / alt | here | repeat | word here | word there |
|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.073 / 0.080 | 0.078 / 0.086 | SHORT (FRAGILE) / within | the same |
| red, 10.5 to 11 | 0.114 / 0.125 | 0.119 / 0.131 | ON / ON | the same |
| red, 11 to 11.5 | 0.188 / 0.206 | 0.195 / 0.214 | ON / ON | ON / **within** |
| **all red** | 0.140 / 0.154 | 0.146 / 0.161 | **ON / ON** | **the same** |

- Range for all red there: 0.091 to 0.215 / 0.099 to 0.236, with the frozen mass bracket. (It first took a wider one, because the brief it got left the size open; that gives 0.069 to 0.261 / 0.076 to 0.285 and the same words for all red.) S-gauss 0.114 / 0.125, S-poisson 0.069 / 0.076 (here 0.075 / 0.082).
- The frozen meaning of a success asked for P ON THE NUMBER for all red **and in at least two columns**. Both programs give that on canonical. On alt this one gives it and the repeat does not (0.214 against 0.163 +- 0.022 is 2.3 errors). So the statement stands on canonical and is NOT SETTLED on alt.
- Its criticism: the all-red match is an average of a miss below and a miss above. With the measurement's errors alone the three columns give chi^2 12.0 / 14.5 there and 12.1 / 13.8 here, for three columns: a poor fit. The input ranges are wide enough to cover most of it. And the choice of window moves all red from 0.069 to 0.146.

## Checks

K1 the straight line in the factor holds within 1.6 per cent; K2 a factor of 1 gives back HFL1's and HFL2's printed numbers exactly; K3 a factor of 0.7 gives HFL2's lower edge. The mutation (the factor put on the round part too) FAILS as it must (`hfl3_checks.out`, `hfl3_checks_MUTATE.out`, top of `hfl3_predict.out`).

## Limits

- One lensing measurement with uncalibrated shapes, read off figures. Neighbours are in the measurement and not in the prediction.
- The outer light is measured on nearby galaxies (z 0.06 to 0.1) and used for z 0.2 to 0.8. One of the six mass curves is misprinted in the source and could not be used; the middle column is set from the curves on either side.
- How far outer and inner flattening go together from galaxy to galaxy is a judgement (60 +- 25 per cent); no source gives it. The turning error allowed for (7 to 10 per cent) is a judgement as well.
- No range covers a factor that changes with mass inside a column, with redshift or with company.
- Lensing is taken equal to dynamics.

## Where things are

`shape/` (the factors: `NOTE.md`, `F.json`), `hfl3_tables.py`, `hfl3_checks.py`, `hfl3_predict.py/.out/.json` (words), `hfl3_rest` and `hfl3_turn` (after the fact), `blind/`, `DEPARTURES.md`, `REVIEW_1.md` (another agent's check of this page; its points are worked in). `cache/` is not committed; `hfl3_tables.py` rebuilds it.
