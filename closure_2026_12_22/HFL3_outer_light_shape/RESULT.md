# HFL3 RESULT: halo shapes with the faint outer light as flat as it is measured

**The theory's present field falls short of Euclid's halo shapes on both footings: 0.047 on canonical and 0.051 on alt against 0.146 +- 0.015 for all red galaxies, 6.7 and 6.5 errors too little, 4.5 and 4.0 at the top of its range. An independent repeat agrees.**
**The window law with sharp balls comes out on the number: 0.140 / 0.154.** WINDOWS_STATUS
SHORT means that the light of the galaxy alone does not make the stretch. It does not exclude the law: whatever else sits around these galaxies can be stretched too, and more mass is needed there anyway.

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted. Footings canonical and alt, never pooled. Not blind: the measured numbers, and HFL1's and HFL2's answers, were known before the rules were frozen (38cf631a47).

## In plain words

HFL1 and HFL2 found that nearly all of a predicted halo stretch comes from the faint light far outside a galaxy, and both had to guess how flat that light is. Here the guess is replaced by a measurement: 45,508 galaxies turned to a common axis and added up ([arXiv:1404.2123](https://arxiv.org/abs/1404.2123)).
The outer light turns out rounder than the body: 0.42, 0.48 and 0.74 of the body's flattening for light, medium and heavy red galaxies. Every prediction drops. The present field, which needed the guess at its most generous, now falls short. The sharp balls, which were too flat with the guess, land on Euclid's number.

The idea came after the sharp balls had come out too flat. It was not tuned: another agent, which was not told what the numbers were for, set them, and they were used as they came. But the direction of the change was known beforehand.

## Result

Law [input range], measured minus law in errors at the middle, word. ON = on the number, "within" = within the brackets, which decides nothing.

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
- **The lightest red galaxies are the weak spot.** Their halos are the most stretched ones measured (0.202), and every law tried falls short of them by 3 to 5 errors at the middle inputs, sharp balls included. The predictions rise with mass; the measurement does not.

## What it means

- **For the theory as it stands.** Its field equation does not make these halo shapes out of the visible matter. With the stars as listed the law makes about 0.6 to 0.7 of the round signal, so more mass is needed there in any case, and that mass would have to carry 0.25 +- 0.04 (alt 0.27 +- 0.05) of the starlight's
  stretch, or 0.36 +- 0.04 (alt 0.41 +- 0.05) with the round reading (`hfl3_rest.out`, after the fact). Round hot gas cannot be all of it. Cold dark energy lying along the galaxy could.
- **For the window law.** With sharp balls the missing mass would have to be round, -0.02 +- 0.05 (alt -0.08 +- 0.06), as hot gas roughly is. That fits together, and it is one test passed. The same law still bends light too weakly (`../BLW_window_law/BLW4_lensing/`), needs a cut at small sizes to be
  healthy (`BLW5_relativity`), and in unfinished numbers pulls too hard toward the disc at the Sun (`BLW1_discs`).
- **The two needs work against each other.** The change that repairs the Sun's row, a weight that spares flat layers, makes halos rounder: `../HFL4_peaked_window_halo_shape/`.

## If the missing mass is an ordinary cold halo (after the fact, `hfl3_rest.out`, decides nothing)

Simulations of ordinary cold halos, with galaxies turned away from their halos by about 35 degrees, give red galaxies a halo stretch of 0.285 of the starlight's (Table 3 of [arXiv:1507.04301](https://arxiv.org/abs/1507.04301); its abstract says about 0.20). Give the missing mass that stretch, 0.20 to 0.285, and all red galaxies come out at:

| law plus such a halo | canonical | alt |
|---|---|---|
| present field | 0.112 to 0.140 | 0.106 to 0.129 |
| round reading | 0.073 to 0.101 | 0.063 to 0.086 |
| P, sharp balls | 0.194 to 0.216 | 0.196 to 0.214 |
| S-gauss | 0.174 to 0.200 | 0.174 to 0.195 |
| S-poisson | 0.137 to 0.164 | 0.134 to 0.156 |

Measured: 0.146 +- 0.015. So the present field with cold dark energy around it comes close at the upper value (0.4 and 1.1 errors short; 2.3 and 2.7 at the lower one), while sharp balls overshoot by 3 to 5 errors and would need a round remainder. With 1.7 times the stars the present field's sum drops to 0.096 to 0.110 / 0.087 to 0.095.
**Two cautions.** By the same simulations an ordinary cold halo with no law at all has 0.20 to 0.285, above the measured number too, so the simulated value may not suit this sample (masses, redshifts and estimators differ). And nobody has computed how a halo of cold dark energy is shaped inside this theory's field.

## What the words hang on

- **On the measured outer light.** With the outer light as flat as the body the present field is not SHORT (HFL1) and P is too flat at the middle (HFL2). All three factors would have to be 1.36 (canonical) or 1.22 (alt) times larger before the present field's gap at the top edge drops below three errors.
- **The likeliest way for the factors to be wrong is upwards.** If all of the roundness of the added-up images came from galaxies turned by a wrong angle, the factors would be near 0.7, 0.7 and 0.9 (`shape/NOTE.md`). The middle values would then be, all red (`hfl3_turn.out`, after the fact):
  present field 0.058 / 0.063 (6.0 and 5.6 errors short), P 0.185 / 0.202 (2.7 and 3.9 too much), S-gauss 0.149 / 0.163 (-0.2 and -1.2), S-poisson 0.095 / 0.104 (3.4 and 2.8 short). So the present field's shortfall survives this, and which window fits does not.
- The two heavier columns of the present field are a coin toss: 3 to 10 per cent in the factors moves them between SHORT (FRAGILE) and within. The footings do not really differ there.
- The ranges add in quadrature. With every input pushed up at once the present field reaches 0.158 / 0.171.
- 69 per cent of the present field's signal (with the outer light as flat as the body) comes from light beyond 6 half-light radii, 45 per cent from beyond 10 and 14 per cent from beyond 20, where light profile and flattening are carried on from further in.
- The factors are defined with 1 - b/a, the estimator uses (1 - q)/(1 + q). Turning one into the other lowers them by 4 to 12 per cent and the all-red numbers by about 5 per cent: present field 0.045 / 0.049, P 0.131 / 0.144. No all-red word of these two changes.

## Independent repeat

**Present field and round reading: AGREES.** Another agent with its own program got 0.045 [0.029, 0.081] / 0.050 [0.032, 0.088] for all red, SHORT on both footings (4.4 and 3.9 errors at the top edge), the same word as here in every column on both footings, and the round reading SHORT everywhere (`blind/RESULT_FLAT.md`).
It was not fully blind: the title of an earlier commit had shown it the all-red pair of the present field. The column values and the round reading were not seen. Most of the points in the section above are its criticisms.

BLIND_WINDOWS

## Checks

K1 the straight line in the factor holds within 1.6 per cent; K2 a factor of 1 gives back HFL1's and HFL2's printed numbers exactly; K3 a factor of 0.7 gives HFL2's lower edge. The mutation (the factor put on the round part too) FAILS as it must (`hfl3_checks.out`, `hfl3_checks_MUTATE.out`, top of `hfl3_predict.out`).

## Limits

- One lensing measurement with uncalibrated shapes, read off figures. Neighbours are in the measurement and not in the prediction.
- The outer light is measured on nearby galaxies (z 0.06 to 0.1) and used for z 0.2 to 0.8. One of the six mass curves is misprinted in the source and could not be used; the middle column is set from the curves on either side.
- How far outer and inner flattening go together from galaxy to galaxy is a judgement (60 +- 25 per cent); no source gives it. The turning error allowed for (7 to 10 per cent) is a judgement as well.
- No range covers a factor that changes with mass inside a column, with redshift or with company.
- Lensing is taken equal to dynamics.

## Where things are

`shape/` (the factors: `NOTE.md`, `F.json`), `hfl3_tables.py`, `hfl3_checks.py`, `hfl3_predict.py/.out/.json` (words), `hfl3_rest` and `hfl3_turn` (after the fact), `blind/`, `DEPARTURES.md`. `cache/` is not committed; `hfl3_tables.py` rebuilds it.
