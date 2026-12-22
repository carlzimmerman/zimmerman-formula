# SHO41 frozen rules (2026-12-22): the settling rule and the action's own disc field, tested on about 600 rotation curves outside SPARC

Committed alone, before any speed of the locked galaxies is compared with any law. The scripts were committed just before and are not changed after this file.
Data: PROBES I (Stone et al. 2022, https://arxiv.org/abs/2209.09912; doi 10.5281/zenodo.10456320), downloaded on Carl's decision of 2026-12-22 (`FETCH_LOG.md`).
Information only. **No gate word moves whatever comes out.** kappa = 1/2, 5.41, L* and the rule's 0.02 stay FITTED. The two footings (canonical / alt) are never pooled.

## Why
SHO39 left two things open. Discs as a whole preferred the round relation to the action's own disc field, but the sharpest curves leaned the other way (size +0.88 +- 0.35). And one rule with one fitted number, the settling rule, passed its test on SPARC's held-back half, but showed nothing in 33 galaxies outside SPARC (+0.2 errors, low power).
PROBES has many sharp optical curves of galaxies that had no part in any of this.

## The two questions
Size = how strong a law's difference from the round relation is in the curves, in ln(pull): 0 = round relation, 1 = that law at full strength.
- **Q1: size A of the action's own disc field** (mu = x/(1+x), solved for each galaxy's stars and gas).
- **Q2: size B of the settling rule** as frozen in ADDENDUM_A13, constant 0.02 from SPARC's set A.

Both with a0 free. What the laws predict for the locked galaxies, speed against the round relation (median, per cent) at 0.5 / 1 / 2 / 3 disc lengths: action -4.7 / -4.1 / -2.5 / -1.4; settling rule -4.1 / -3.0 / -1.8 / -1.7. The effect is twice as large in galaxies with weak pull as in the others.

## Galaxies (`p41_sample.py`, `SAMPLE.tsv`)
In this order: not in SPARC nor among lane R5's 33 (1503 left), no fault flag on the images (1278), disc length settled (1261), tilt 35 to 78 degrees (1022), disc length at least 4.5 arcsec (860), both sides measured to 1.5 lengths (790), central light above the disc line under 25 per cent (782), farther than 10 Mpc (779), at least 4 bins with both sides (766), infrared light and colour measured (765).
Split by a hash of the name: **102 practice, 663 locked**. With the bin rules below 616 locked galaxies with 4465 bins are used.

## Model of each galaxy (no speed used)
- Stars: infrared light (W1) at 0.5 solar masses per solar light, spread like the sharp z image times 10^(1.0 x (g-r)) of the galaxy's own colour profile (https://arxiv.org/abs/1507.03016). Gas: 1.33 x HI, measured (ALFALFA, FASHI) or estimated from light, size and colour (0.27 dex); a ring profile (https://arxiv.org/abs/1510.07666) sized by https://arxiv.org/abs/1605.01489.
- Curve: folded about its centre in bins of 2 arcsec or a quarter disc length, both sides needed, divided by sin(tilt) and 1+z.
- Bins used: beyond two disc lengths at any tilt; inside them only up to 70 degrees, because dust slows the inner speeds of optical curves from about there on (https://arxiv.org/abs/astro-ph/0204414); not where seeing and slit (1.8 arcsec) change the predicted speed by more than 4 per cent.
- Free per galaxy, within its error: star scale 0.10 dex, gas, colour slope 0.2, speed scale (tilt 4 degrees, distance).
- Free for the whole sample: a0; colour slope (1.0, error 0.25); gas factor (0.10 dex); ripple factor (0.8, error 0.3); how round the central light is (0.5, error 0.35) and how much heavier (error 20 per cent); a gradient of mass-to-light beyond the colours (error 0.03 dex per disc length); the size.
- Noise: published errors, 2.5 per cent of the top speed tied between neighbours, 9 per cent smooth over two lengths, and an unknown noise scale for each galaxy (Student's t, 7), set on the practice group.
- Errors: from the scatter of the galaxies' own slopes, at the minimum (`exact`).

## What was looked at before this file
- Practice group (94 usable galaxies): A = +0.22 +- 0.66, B = -0.33 +- 1.20. It decides nothing. It was used to find a fault of the first star model (SPARC's 0.03 dex per length ignores that these discs redden inward) and to set the noise.
- Of the locked group only what needs no law: radii, the published errors, how much the two sides differ, the top speed.
- Simulated speeds on the locked galaxies' shapes (`p41_power.py`, `parts/`). 12 copies for each law, with all free numbers drawn at random:

| truth | A | B | settling rule over round, over action (-2 ln L) |
|---|---|---|---|
| round relation | +0.13, spread 0.33 | +0.08, spread 0.47 | -5 (-15 to +4), +5 (-4 to +14) |
| action's field | +1.16, spread 0.34 | +0.73, spread 0.62 | +2 (-5 to +13), -14 (-26 to -5) |
| settling rule | +0.43, spread 0.35 | +1.11, spread 0.49 | +5 (+1 to +16), +7 (-3 to +14) |

- Shifts when the truth has another mass or data model than the fit (A / B): stars 1.6 times thicker -0.13 / -0.09; gas ring 1.35 times wider -0.10 / +0.15, 0.75 times as wide -0.07 / +0.25; SPARC's star gradient -0.19 / -0.40; seeing 1.2 arcsec -0.01 / -0.09, 3 arcsec +0.01 / +0.20; gas pressure of 10 km/s +0.07 / +0.06, of 20 km/s +0.28 / +0.29; inner speeds slowed by dust by 5 per cent at 70 degrees +0.09 / +0.18; the MLS curve instead of the framework's -0.16 / -0.15.

**Error of the models, fixed here: 0.23 for A, 0.38 for B** (these shifts added in square, SPARC's gradient and the MLS curve at half weight, 20 km/s left out). It is added in square to the error from the galaxies: e.

**Three full rehearsals** on simulated speeds (`parts/s41_locked_mock_*.out`): truth the action's field: A +0.87 +- 0.31, LIKE THE ACTION'S OWN DISC FIELD, FRAGILE; truth the round relation: A -0.15 +- 0.28, LIKE THE ROUND RELATION, and B DOES NOT REPEAT, FRAGILE; truth the settling rule: B +0.68 +- 0.38, NOT DECIDED.

**Power.** Q1: about three chances in four to name the right one of round relation and action. **Q2: LOW POWER**, about one chance in three to get past NOT DECIDED, because e is about 0.6.

## Words (`p41_words.py` works them out)
| | Q1 | Q2 |
|---|---|---|
| 1 within 2e, 0 not | **LIKE THE ACTION'S OWN DISC FIELD** | **REPEATS** |
| 0 within 2e, 1 not | **LIKE THE ROUND RELATION** | **DOES NOT REPEAT** |
| both within 2e | **NOT DECIDED** | **NOT DECIDED** |
| neither, size between 0 and 1 | **IN BETWEEN** | **IN BETWEEN** |
| neither, size outside | **NEITHER** | **NEITHER** |

Tags:
- **FRAGILE** if the word changes in any row of the list MARK in `p41_run.py` (either footing's a0 with the common star scale free by 0.1 dex; second noise setting; central light held flat or round; thicker stars; gas ring wider or tighter; seeing 1.2 or 3 arcsec; gas pressure 10 km/s; MLS curve; inside only up to 65 degrees; nothing inside half a length; galaxies not typed as barred; measured gas only), or without the three galaxies that pull the size up most, or down most.
- **NOT THE SAME EVERYWHERE** if the size differs by more than 3 errors between the halves of any of five splits: tilt (57 degrees), pull, survey, barred or not, disc length (3.5 kpc). The tilt split is the check on dust, which slows inner speeds much as the action's field does.
- For Q2, if the word is REPEATS: **THE ACTION'S FIELD FITS BETTER** if the settling rule at full strength is 2 or more errors behind it, **NOT TOLD APART FROM THE ACTION'S FIELD** if it is less than 2 errors ahead.

Printed beside, deciding nothing: both sizes free together; every law of A13 at full strength (round cloud, hollow round cloud, the two twins of the settling rule whose switch is a fixed 2 kpc or one disc length); a0 for each law; zones; extreme models (SPARC's gradient, a ball 1.4 times heavier, 20 km/s, all tilts, no seeing limit, slopes held); an own gradient for weak-pull galaxies.

## What the words will and will not mean
- LIKE THE ACTION'S OWN DISC FIELD: in these discs, mostly between 0.3 and 3 disc lengths, the curves show the slowing that the theory's own field gives and that the round relation lacks. It would support what SHO39's sharp curves hinted at. It would not support an action of the theory as a whole, and says nothing about kappa.
- LIKE THE ROUND RELATION: the theory's own disc field is not seen in sharp curves, and SHO39's H2 stands on independent data.
- REPEATS or DOES NOT REPEAT: about the settling rule as a description. It has no action, so it can never be more than FITS, NOT A THEORY.
- The run is made once. An idea these galaxies suggest afterwards is exploration and needs other data.
- A second agent repeats both sizes with its own code from the raw files, without seeing this lane's result first. If its word differs, the result carries **NOT REPEATED**.
