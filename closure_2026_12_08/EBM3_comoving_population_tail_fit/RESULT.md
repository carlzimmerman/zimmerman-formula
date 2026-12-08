# EBM3 result: a co-moving unbound population fitted to the tail, asked to predict the rest

Written 2026-12-08 19:02 UTC. Criteria `EBM3_CRITERIA.md` (committed alone first). Post hoc with respect to EBM1 and EBM2; not
blind. No new fetch. One graded run (6 fits) plus 3 mutant fits; section 4 is post hoc (3 more fits) and labelled.
Information only: adopts nothing, changes no gate word; G2 stays FAILS for form B as adopted and G15 stays NOT
DECIDED. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Mocks are not a measurement of gravity.

## 1. Frozen words

| | canonical | alt |
|---|---|---|
| **Primary** | **IT ACCOUNTS FOR PART** | **IT ACCOUNTS FOR PART** |
| Flags | TAIL FIT POOR, TAIL SHAPE NOT HIS | TAIL FIT POOR, TAIL SHAPE NOT HIS |
| P2 our estimator on Newton plus the fitted population | 1.0475 +- 0.0025: CARRIES PART (share of our excess 0.279) | 1.0492 +- 0.0025: CARRIES PART (0.303) |
| P1 his widest bin (his 1.0882 +- 0.0351) | 1.0110 +- 0.0030: **NO STEP** | same |
| P3 his inner wide bins | 1.0007, 1.0007, 1.0024: INNER BINS STAY FLAT | same |
| P4 his pooled statistic | 1.0074: HIS READING KEPT | 1.0072: HIS READING KEPT |
| mean kappa | 0.9900 | 0.9913 |

**The fit failed, and that limits the words.** The family (one velocity dispersion, numbers following projected
area, a flat tail floor) does not reproduce his ten tail counts: chi2 45.1 on 7 degrees of freedom, and the best
point sits at two edges of the frozen grid (sigma_v 1.00 km/s, f0 0.006; K 250).

| his bin (AU) | 200 | 350 | 550 | 850 | 1300 | 2000 | 3200 | 5000 | 8000 | 14000 |
|---|---|---|---|---|---|---|---|---|---|---|
| his tail count | 0 | 2 | 6 | 10 | 14 | 19 | 23 | 15 | 25 | 27 |
| fitted model | 5.2 | 11.8 | 15.8 | 16.7 | 14.9 | 13.9 | 11.7 | 11.8 | 17.1 | 42.5 |

- The area law concentrates the population in the widest bin (7.3 % of it; 1.8 % of the 8-14 kAU bin), so the floor
  has to supply the tail everywhere else and overshoots the close bins.
- The fit wants a wide velocity spread, not the cold 0.25-0.35 km/s I guessed. At 1 km/s only 21 % of the widest
  bin's members survive the v~ < 3 cut, and the population is close to EBM2's chance-alignment shape.
- P5: the model's tail members split 0.393 / 0.306 / 0.302 across the three speed bands against his 59 / 28 / 22
  (0.541 / 0.257 / 0.202); chi2 10.6 on 2 dof.
- The mock therefore carries 1.5 to 1.6 times his tail in the widest bin (0.057-0.060 against 0.0376; K0 caution).
  Even so our estimator reads only 1.05 and his widest bin moves by 1.1 %.

## 2. Information rows (no word; seed 3101)

| row | fit | T_o canonical / alt | his widest bin | T_h |
|---|---|---|---|---|
| I1 sigma_v at the low end of its range (0.93 km/s; the high end is the grid edge, same as the best fit) | chi2 46.1 | 1.0475 / 1.0525 | 1.0084 | 1.0070 |
| I2 flat separation law, refitted (sigma_v 1.00 at the edge, K 230, f0 0.003) | chi2 16.1, p 0.024: acceptable | 1.0500 / 1.0525 | 1.0081 | 1.0092 |

I3: the fitted population's share of his bins from 2 kAU: 0.08 %, 0.22 %, 0.58 %, 1.8 %, 7.3 % (area law); 0.64 %,
1.1 %, 1.8 %, 3.3 %, 6.8 % (flat law). I4: 1 km/s is about four times the circular speed at 20 kAU.

## 3. Controls

| control | result |
|---|---|
| K1, K2 (from EBM2, same base mocks) | PASS, PASS |
| K0 (printed, no line) | caution: widest-bin mock tail 0.057-0.060 against his 0.0376 |
| MUTATE (same member counts, bound-like v~) | reads as required on both footings: D_o +0.0017 +- 0.0025, widest-bin shift +0.0008: DOES NOT MOVE OURS, NO STEP |
| Lean `EBM3.lean` (8 theorems on integer twins) | exit 0 |
| Lean mutant `EBM3_MUTATE.lean` | exit 1 |

By-hand guesses: sigma_v 0.25-0.35 km/s: wrong (1.00, at the edge). Share of the widest bin 8-15 %: 7.3 %. P1
1.04-1.09: wrong (1.011). P2 1.06-1.12: low (1.048 / 1.049), word right. P3, P4 words right. Primary right.
Departures: none.

## 4. Post hoc: the case the family could not reach (written after the numbers were seen; no word; `ebm3_posthoc.py`)

A **cold** co-moving population **confined to the 14-30 kAU bin**: scan its dispersion (0.15 to 0.40 km/s) and its
share of that bin (8 to 25 %), three seeds, and take the grid point nearest his two numbers for that bin (C 1.0882
+- 0.0351; tail 27 of 719 = 0.0376). Circular speed at 20 kAU for 1.5 solar masses is 0.26 km/s.

| sigma_v (km/s) | share | his widest bin | that bin's tail | note |
|---|---|---|---|---|
| 0.15 | 0.25 | 1.0504 | 0.0168 | too few fast pairs |
| **0.20** | **0.20** | **1.0595** | **0.0370** | nearest his two numbers |
| 0.20 | 0.25 | 1.0788 | 0.0448 | |
| 0.26 | 0.12 | 1.0362 | 0.0403 | |
| 0.26 | 0.25 | 1.0826 | 0.0814 | twice his tail |
| 0.32 | 0.08 | 1.0205 | 0.0366 | |

At the nearest point (0.20 km/s, a fifth of the bin):

| | this mock | real pairs |
|---|---|---|
| his four widest bins | 1.000, 1.000, 1.000, 1.0595 | 1.0019, 1.0044, 1.0093, 1.0882 (+- 0.02, 0.02, 0.02, 0.035) |
| his pooled statistic | 1.032 | 1.0188 +- 0.0334 |
| tail in the widest bin | 0.0370 | 0.0376 |
| our estimator, canonical | **1.0783 +- 0.0073** (kappa 0.975) | 1.1700 +- 0.0500 (kappa 0.969) |
| our estimator, alt | **1.0800 +- 0.0066** (kappa 0.977) | 1.1625 +- 0.0525 (kappa 0.971) |

- A population in one bin moves our estimator by +0.08. That is direct evidence for EBM2's untested reading: our fit
  takes its asymptote largely from the widest bin.
- Such a population reproduces his tail count in that bin, his flat inner bins and his pooled number, gives about
  two thirds of his step (0.8 of his errors short), and takes our reading about halfway. What is left of ours is
  0.09 +- 0.05.
- The grid point was picked after the graded run by a rule fixed in the script; it is one point of a 25-point scan
  and the neighbouring points are printed in `ebm3_posthoc.out`. Whether a fifth of the pairs at 14-30 kAU can be
  unbound co-movers is outside this lane.

## 5. The two readings, at equal strength

**Law reading.** The population that the tail counts actually prefer (wide velocity spread, following area) gives
no step and carries under a third of our excess, like every tail-constrained population in EBM2. Getting further
takes a population tuned to one bin, placed there by hand, and even that leaves our reading 1.8 (canonical) / 1.6 (alt) sigma short and his
step a third short.

**Data reading.** The excess is in one bin. A single, physically ordinary population there, a fifth of the pairs
drifting together at 0.2 km/s, matches his fast-pair count, his flat inner bins and his pooled number at once, and
halves our excess; the widest bin is where such pairs are expected to be most common. Inside 14 kAU his statistic is
flat to 2 %, where a boost of the registered size and shape would show 5 to 9 % (EBM1 section 5, P3).

Neither reading is preferred by this lane. A test that separates them needs the widest bin on its own: the same
estimator with that bin removed, or line-of-sight velocities for those pairs.

## 6. What this does not show

- It does not show the sky is Newtonian and it does not show a boost.
- It does not say the co-moving pairs exist; no count of them from Galactic structure is made here.
- Three free numbers on ten counts, at the grid's edge, is a failed fit; the frozen words describe that family only.
- It does not touch the registered 7,416 pairs; it tests his published binned statistic, not his alpha_grav.
