**On Li et al.'s clean lenses the bare law does worse than form B on both footings: LAW ALONE WORSE (canonical), LAW ALONE WORSE (alt).
On KiDS with the photo-z leak removed: LAW ALONE NO BETTER (canonical), LAW ALONE NO BETTER (alt). Form B does not fit Li et al. either (p 1e-5 / 7e-4).**

Criteria: `../FROZEN_CRITERIA.md` (99b687b7d8), `CANDIDATES.md` (0b71ba5613, alone, before any new number). Scripts before the graded run: bf586d9478.
Changes: `DEPARTURES.md`. Information only: adopts nothing, moves no gate word; G11a stays FAILS. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled; pairs of numbers are canonical / alt. Not reviewed yet, so no word counts until someone else repeats the deciding number.

## In plain words

Take the galaxy law, feed it only the ordinary matter, and add nothing. Does it bend light around lonely galaxies by the right amount? At 0.5 to 1.1 Mpc
it does: 1.18 +- 0.11 / 1.08 +- 0.10 of the predicted signal is seen. But the curve has the wrong shape. The data drop faster with distance than the law:
closer in (0.15 to 0.25 Mpc) the data lie 54 / 41 per cent above the law, and at 1.3 to 2.7 Mpc they reach only 0.75 / 0.68 of it. Moving all
galaxy masses up or down together does not repair this. Extra cold mass close to the galaxy does help on this sample, but the same halo is far too heavy
on KiDS.

## The deciding numbers

| Li et al. (c), chi-square on 15 points | canonical | alt |
|---|---|---|
| form B | 49.5 | 38.7 |
| law alone | 74.0 (24.5 worse) | 58.7 (20.0 worse) |
| law alone, second route (`syn1_check.py`, closed formula) | 74.5 | 59.2 |

The line for WORSE is +9. FITS also needed p >= 0.01; the law has 9e-10 / 4e-7.

## A = data / model

Above 1 the model pulls too little. "Light halo" is DCS1's uncapped cold part, sized on today's baryons as if none were lost. A galaxy that lost baryons would
hold more cold, so that row is a **lower bound on the cold part**. Caps are cut from the same halo. Words of the three cold rows are information.

### (c) Li et al., corrected masses, early types +0.15 (15 points)

| canonical | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 1.28 +- 0.10 | 1.36 +- 0.08 | 1.10 +- 0.08 | 1.21 +- 0.11 | 1.16 +- 0.14 | 49.5 | 1.4e-05 | - |
| law alone | 1.25 +- 0.10 | 1.54 +- 0.09 | 1.28 +- 0.09 | 1.18 +- 0.11 | 0.75 +- 0.09 | 74.0 | 8.6e-10 | WORSE |
| law + cap 60 | 1.24 +- 0.10 | 1.43 +- 0.08 | 1.07 +- 0.08 | 1.03 +- 0.09 | 0.71 +- 0.08 | 59.0 | 3.7e-07 | WORSE |
| law + cap 100 | 1.23 +- 0.10 | 1.35 +- 0.08 | 1.03 +- 0.07 | 1.03 +- 0.09 | 0.71 +- 0.08 | 50.8 | 9.0e-06 | NO BETTER |
| law + light halo | 0.86 +- 0.07 | 1.07 +- 0.06 | 0.99 +- 0.07 | 1.03 +- 0.09 | 0.71 +- 0.08 | 23.4 | 7.7e-02 | FITS |

| alt | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 1.17 +- 0.09 | 1.30 +- 0.08 | 1.08 +- 0.08 | 1.20 +- 0.11 | 1.16 +- 0.14 | 38.7 | 7.1e-04 | - |
| law alone | 1.15 +- 0.09 | 1.41 +- 0.08 | 1.17 +- 0.08 | 1.08 +- 0.10 | 0.68 +- 0.08 | 58.7 | 4.2e-07 | WORSE |
| law + cap 60 | 1.14 +- 0.09 | 1.31 +- 0.08 | 0.99 +- 0.07 | 0.95 +- 0.08 | 0.65 +- 0.08 | 52.0 | 5.7e-06 | WORSE |
| law + cap 100 | 1.13 +- 0.09 | 1.25 +- 0.07 | 0.95 +- 0.07 | 0.95 +- 0.08 | 0.65 +- 0.08 | 46.0 | 5.4e-05 | NO BETTER |
| law + light halo | 0.81 +- 0.07 | 1.01 +- 0.06 | 0.92 +- 0.06 | 0.95 +- 0.08 | 0.65 +- 0.08 | 31.9 | 6.6e-03 | NO BETTER |

### (c0) Li et al., without the assumed +0.15

| canonical | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 1.44 +- 0.12 | 1.53 +- 0.09 | 1.29 +- 0.09 | 1.45 +- 0.13 | 1.46 +- 0.17 | 87.0 | 3.6e-12 | - |
| law alone | 1.42 +- 0.12 | 1.74 +- 0.10 | 1.44 +- 0.10 | 1.33 +- 0.12 | 0.84 +- 0.10 | 103.8 | 2.5e-15 | WORSE |
| law + cap 60 | 1.41 +- 0.11 | 1.59 +- 0.09 | 1.20 +- 0.08 | 1.18 +- 0.11 | 0.80 +- 0.10 | 79.0 | 1.0e-10 | NO BETTER |
| law + cap 100 | 1.39 +- 0.11 | 1.49 +- 0.09 | 1.17 +- 0.08 | 1.18 +- 0.11 | 0.80 +- 0.10 | 68.6 | 7.8e-09 | BETTER |
| law + light halo | 0.98 +- 0.08 | 1.24 +- 0.07 | 1.14 +- 0.08 | 1.18 +- 0.11 | 0.80 +- 0.09 | 30.2 | 1.1e-02 | FITS |

| alt | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 1.32 +- 0.11 | 1.47 +- 0.09 | 1.26 +- 0.09 | 1.44 +- 0.13 | 1.45 +- 0.17 | 75.0 | 5.6e-10 | - |
| law alone | 1.30 +- 0.11 | 1.59 +- 0.09 | 1.32 +- 0.09 | 1.21 +- 0.11 | 0.77 +- 0.09 | 81.2 | 4.1e-11 | NO BETTER |
| law + cap 60 | 1.29 +- 0.11 | 1.46 +- 0.09 | 1.11 +- 0.08 | 1.08 +- 0.10 | 0.73 +- 0.09 | 63.0 | 7.6e-08 | BETTER |
| law + cap 100 | 1.28 +- 0.10 | 1.38 +- 0.08 | 1.08 +- 0.08 | 1.08 +- 0.10 | 0.73 +- 0.09 | 54.4 | 2.2e-06 | BETTER |
| law + light halo | 0.92 +- 0.08 | 1.16 +- 0.07 | 1.06 +- 0.07 | 1.08 +- 0.10 | 0.73 +- 0.09 | 25.0 | 5.0e-02 | FITS |

### (b) KiDS with the photo-z leak removed, its error added (48 points, line 73.68)

| canonical | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 1.00 +- 0.09 | 1.00 +- 0.08 | 0.92 +- 0.09 | 1.17 +- 0.10 | 1.50 +- 0.16 | 71.7 | 1.5e-02 | - |
| law alone | 0.98 +- 0.09 | 1.17 +- 0.10 | 1.04 +- 0.10 | 1.09 +- 0.09 | 0.82 +- 0.09 | 79.6 | 2.8e-03 | NO BETTER |
| law + cap 60 | 0.97 +- 0.09 | 1.09 +- 0.09 | 0.85 +- 0.08 | 0.98 +- 0.08 | 0.79 +- 0.09 | 79.1 | 3.1e-03 | NO BETTER |
| law + cap 100 | 0.97 +- 0.09 | 1.00 +- 0.09 | 0.84 +- 0.08 | 0.98 +- 0.08 | 0.79 +- 0.09 | 80.5 | 2.3e-03 | NO BETTER |
| law + light halo | 0.66 +- 0.06 | 0.82 +- 0.07 | 0.84 +- 0.08 | 0.98 +- 0.08 | 0.79 +- 0.09 | 114.3 | 2.5e-07 | WORSE |

| alt | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 0.91 +- 0.09 | 0.95 +- 0.08 | 0.90 +- 0.08 | 1.16 +- 0.09 | 1.50 +- 0.16 | 74.5 | 8.4e-03 | - |
| law alone | 0.89 +- 0.08 | 1.07 +- 0.09 | 0.95 +- 0.09 | 1.00 +- 0.08 | 0.75 +- 0.09 | 83.3 | 1.2e-03 | NO BETTER |
| law + cap 60 | 0.89 +- 0.08 | 1.00 +- 0.09 | 0.79 +- 0.07 | 0.90 +- 0.07 | 0.72 +- 0.08 | 93.0 | 1.1e-04 | WORSE |
| law + cap 100 | 0.89 +- 0.08 | 0.93 +- 0.08 | 0.78 +- 0.07 | 0.90 +- 0.07 | 0.72 +- 0.08 | 96.3 | 4.4e-05 | WORSE |
| law + light halo | 0.62 +- 0.06 | 0.77 +- 0.06 | 0.78 +- 0.07 | 0.90 +- 0.07 | 0.72 +- 0.08 | 144.5 | 1.3e-11 | WORSE |

### (a) KiDS as graded in G11a (48 points, line 73.68)

| canonical | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 1.09 +- 0.06 | 1.07 +- 0.06 | 1.13 +- 0.06 | 1.53 +- 0.07 | 1.87 +- 0.14 | 199.1 | 2.6e-20 | - |
| law alone | 1.07 +- 0.06 | 1.23 +- 0.07 | 1.25 +- 0.07 | 1.37 +- 0.06 | 1.09 +- 0.08 | 127.0 | 4.6e-09 | BETTER |
| law + cap 60 | 1.06 +- 0.06 | 1.12 +- 0.06 | 1.02 +- 0.06 | 1.23 +- 0.06 | 1.04 +- 0.07 | 90.1 | 2.3e-04 | BETTER |
| law + cap 100 | 1.05 +- 0.06 | 1.04 +- 0.06 | 1.02 +- 0.06 | 1.23 +- 0.06 | 1.04 +- 0.07 | 88.8 | 3.1e-04 | BETTER |
| law + light halo | 0.74 +- 0.04 | 0.87 +- 0.05 | 1.02 +- 0.06 | 1.23 +- 0.06 | 1.04 +- 0.07 | 130.7 | 1.4e-09 | BETTER |

| alt | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1** | 1.3-2.7 Mpc | chi2 | p | word |
|---|---|---|---|---|---|---|---|---|
| form B | 0.99 +- 0.06 | 1.02 +- 0.06 | 1.11 +- 0.06 | 1.52 +- 0.07 | 1.87 +- 0.14 | 195.8 | 9.3e-20 | - |
| law alone | 0.98 +- 0.06 | 1.12 +- 0.06 | 1.14 +- 0.07 | 1.25 +- 0.06 | 0.99 +- 0.07 | 95.1 | 6.1e-05 | BETTER |
| law + cap 60 | 0.97 +- 0.06 | 1.03 +- 0.06 | 0.95 +- 0.05 | 1.13 +- 0.05 | 0.95 +- 0.07 | 77.3 | 4.7e-03 | BETTER |
| law + cap 100 | 0.96 +- 0.06 | 0.96 +- 0.05 | 0.94 +- 0.05 | 1.13 +- 0.05 | 0.95 +- 0.07 | 80.0 | 2.6e-03 | BETTER |
| law + light halo | 0.70 +- 0.04 | 0.82 +- 0.05 | 0.94 +- 0.05 | 1.13 +- 0.05 | 0.95 +- 0.07 | 149.1 | 2.7e-12 | BETTER |

## What the table says

- **The amplitude at 0.5-1.1 Mpc does not decide.** The law alone is within 2 sigma of 1 there on (c), on both footings. The shape decides.
- **It is not the masses.** With one free mass shift per model (fitted, information) the law reaches 47.6 / 49.3 and form B 24.9 / 19.1. Form B then wants
  +0.14 / +0.12 dex more mass; the law wants +0.18 / +0.10 and still misses the outer group (0.61 on both).
- **On KiDS the law's lead over form B is gone once the leak is removed.** As graded it led by 72 / 101; now it is behind by 7.9 / 8.8. That is close to the line of 9.
- **Form B on (b) reads 71.7 / 74.5.** Canonical is under 73.68, but this is **not a pass**: part of the drop is the added error
  (90.9 / 94.3 without it), the group at 1.3-2.7 Mpc still fails (1.50 +- 0.16), and the leak is contested (NWT12). NWT12's 76.3 / 79.1 is the same without neighbours.
- **The light halo is the best row on Li et al.** (23.4 / 31.9; FITS canonical, p 0.077) **and the worst on KiDS** (114.3 / 144.5 with the leak). Below 0.25 Mpc the two
  samples want different amounts of mass under the same recipe, a difference NWT12 also left open. It fails on Li et al. too if the lenses are weighted by D_l^2 (77.5 / 119.8).
- **No model here fits both samples.**

## Things that had to be watched

**A halo that never ends.** The law is integrated to 100 Mpc. Cutting it at 30, 10 or 3 Mpc changes chi-square on (c) by at most 1.5 and A by at most 0.01.
Far shells act like a flat sheet, which shear does not see.

**Neighbours.** On (c) no model has a neighbour term. On KiDS the record gives neighbours inside form B's turnaround radius their baryons only and a full
halo outside. The law has no such radius, so this is borrowed from form B. It matters a lot. Law alone on (b), chi-square / A at 1.3-2.7 Mpc:

| neighbours | canonical | alt |
|---|---|---|
| none | 93.2 / 0.78 | 97.4 / 0.71 |
| record's rule | 79.6 / 0.82 | 83.3 / 0.75 |
| every neighbour with its full halo | 135.1 / 0.54 | 175.1 / 0.49 |

For a law without an edge the last row is the consistent one, apart from adding halos linearly, which the law does not allow exactly. So the KiDS word is kind to the
law. A rough neighbour term on (c), taken from KiDS, gives the law 69.5 / 53.0 (record's rule) or 98.3 / 104.0 (full halos); form B gets 50.4 / 39.7 or 40.2 / 29.3.
WORSE holds in all of them.

**External field.** No lens has a measured one. The record's stand-in is the Milky Way's, 0.0127 / 0.0105 a0. A field weakens the law far out. A for law alone:

| field | (c) 0.5-1.1 Mpc | (c) 1.3-2.7 Mpc | chi2 (c) | chi2 (b) |
|---|---|---|---|---|
| none (graded) | 1.18 / 1.08 | 0.75 / 0.68 | 74.0 / 58.7 | 79.6 / 83.3 |
| stand-in | 1.21 / 1.09 | 1.07 / 0.92 | 66.5 / 45.1 | 74.3 / 67.7 |
| 0.03 a0 | 1.65 / 1.60 | 2.27 / 2.27 | 106.2 / 90.4 | 127.8 / 127.7 |
| 0.05 a0 | 2.46 / 2.44 | 3.70 / 3.69 | 161.0 / 150.4 | 191.1 / 193.9 |

The stand-in repairs the outer group and helps. Canonical on (c) stays WORSE; **alt on (c) becomes NO BETTER, and alt on (b) becomes FITS** (67.7 at 0.98 +- 0.08; its p is
0.03). So the alt words depend on the field. From 0.03 a0 the law fails badly. The misfit at 0.15-0.25 Mpc is not touched by any field.

## Other checks

- Li et al., masses by type, by mass, gas held fixed, NWT12's gas rule, LIP1's old masses, D_l^2 and D_l^-0.16 weights: WORSE in all 14 cells (`syn1_grade.out`).
- Without the assumed +0.15: WORSE canonical (103.8 against 87.0), NO BETTER alt (81.2 against 75.0). Chi-square rises there for every model except the light halo on alt (31.9 to 25.0).
- Controls: all pass (form B, law, light halo and cap 100 on KiDS; LIP1 as run; the review's 1.206 / 1.196 and chi-square; NWT12's leak; projection to 1e-14).
- MUTATE: the frozen one could not move a word already at the bottom and exits 0; the added one (`--plant`) turns (c) to FITS and exits 1 (DEPARTURES D2).
- No Lean: no exact statement is made.

## What could be wrong

1. **The lens masses and the lens list are rebuilt, not published.** The biggest weakness. A constant error is covered above; a wrong mix of heavy and light lenses is not.
2. **The inner misfit carries much of the word.** Lenses are point masses with gas from a formula. Hot gas or satellites around them would add
   mass inside 0.25 Mpc and help the law; neither is modelled here.
3. The external field is a guess, and the alt words move with it.
4. Every chi-square is far above its number of points, so a difference of 9 is a frozen rule, not a significance.
5. The leak's profile comes from the same team, shear and sky as (c), and its size is contested.

## Expected beforehand

LAW ALONE BETTER 0.45, WORSE 0.1: **wrong**. The expected loss from the web field beyond 0.5 Mpc: wrong at the stand-in, right from 0.03 a0. The gap shrinking below 9 at
a free mass shift: wrong (22.7 / 30.2). DB or a cap lowest on (c): right.

## Check it yourself

`python3 -I -B syn1_check.py` takes seconds: excess surface density = sqrt(M_b a0 / G) / (4 R) + M_b / (2 pi R^2), averaged over the 265,669 lenses in NWT12R's `blind_pop.npz`
(local file; its `blind_scale.py` rebuilds it), against Li et al.'s `clean1_delta_sigma` and covariance, Hartlap factor 47/63.
Full run: `syn1_build.py` (about 4 minutes on a loaded machine), then `syn1_grade.py` (seconds).

SYN1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
