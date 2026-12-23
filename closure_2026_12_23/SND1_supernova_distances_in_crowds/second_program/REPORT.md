# SND1, second program

**Supernovae back the FASHI stream distances about half way: beta = +0.53 +- 0.17. That is 3.2 errors from plain redshift (0) and 2.8 from the stream model (1). They show no clear trend with crowding: t = -0.022 +- 0.012 (1.8 errors).**
The half-way value is not firm: it falls with distance and with date. The other stream model (2M++) fits fully: beta_2 = +1.05 +- 0.22.
I met no other result on supernovae and crowding.

## Counts
- 409 rows make 291 supernovae (30 calibrators) in 88 cubes. 221 have r_L, in 67 cubes. 69 peaked after MJD 57204, 49 of them with r_L.
- y: mean 0.30, spread 0.21. r_L: spread 0.025. r_2: spread 0.025. One supernova's error: about 0.053 dex.
- r_L rises with y by +0.018 +- 0.009. r_2 does not (-0.004 +- 0.008, same objects). r_L and r_2 go together (0.75).

## Controls (2,000 dealings each, saved before the real numbers)
All 12 pass. Beta 0 and 1 come back as -0.001 and 1.002; t 0 and -0.04 as -0.000 and -0.040; joint pairs come back too.

## Real numbers
- beta alone +0.527 +- 0.167. t alone -0.022 +- 0.012 (291); on the 221 with r_L, -0.009 +- 0.014.
- Together: beta +0.579 +- 0.168, t' -0.026 +- 0.016. A second route (direct search for the least loss) gives the same slopes to four decimals.

| Row | beta | t | beta, joint | t', joint |
|---|---|---|---|---|
| beyond 40 Mpc | 0.38 +- 0.16 | -0.013 +- 0.011 | 0.45 +- 0.16 | -0.023 +- 0.016 |
| no calibrators | 0.42 +- 0.15 | -0.020 +- 0.012 | 0.47 +- 0.16 | -0.023 +- 0.015 |
| 20 degrees off the plane | 0.51 +- 0.18 | -0.031 +- 0.013 | 0.58 +- 0.17 | -0.040 +- 0.016 |
| host mass as a term | 0.53 +- 0.17 | -0.022 +- 0.012 | 0.58 +- 0.17 | -0.026 +- 0.016 |
| nothing pulled in | 0.52 +- 0.16 | -0.022 +- 0.012 | 0.57 +- 0.16 | -0.025 +- 0.016 |
| after MJD 57204 | 0.15 +- 0.23 | -0.022 +- 0.023 | 0.17 +- 0.24 | -0.018 +- 0.028 |
| own FASHI entry left out (my row) | 0.53 +- 0.17 | -0.022 +- 0.012 | 0.58 +- 0.17 | -0.026 +- 0.016 |

## Second stream model
r_2 alone +1.05 +- 0.22 (291). Together: r_L +0.14 +- 0.16, r_2 +0.90 +- 0.34. Once r_2 is in, r_L adds nothing clear. With y: r_2 +1.04 +- 0.22, y -0.013 +- 0.011.

## Attacks, all after the real numbers
- **Strongest, date.** Older supernovae may have fed the FASHI stream model; I could not check this here. Before the date beta is 0.65 +- 0.20, after it 0.15 +- 0.23. The gap is 0.50 +- 0.31, only 1.6 errors. The clean half alone does not back FASHI's distances. beta_2 does not move (1.08 and 1.07).
- **Random motion of hosts** moves the place and the redshift distance together. Adding 150 or 300 km/s with no stream present gives a fake beta of -0.07 or -0.26. So this can pull a true 1 down; it cannot make a positive beta. Fake t is +0.002 or +0.006, the wrong sign. The real places already hold some motion, so this is a guide, not a correction.
- **Near places lead.** beta is 1.18 +- 0.36 at 20 to 40 Mpc, 0.58 +- 0.24 at 40 to 80, 0.19 +- 0.15 at 80 to 120. One cube of 10 supernovae carries 0.12 of beta (0.41 without it).
- **One direction on the sky** as a term: beta 0.40 +- 0.13, beta_2 0.84 +- 0.29, t unchanged.
- Equal weights: beta 0.67 +- 0.21, t -0.033 +- 0.016. Dust: no change. The bias term in the brightness gives 0.01 in beta and 0.07 in beta_2. Noise in r_L is about 1 percent of its variance.
- Other gauges of crowding (5 or 12 Mpc, or brighter galaxies) give t of 1.2 to 1.9 errors, always negative.
- If a stream model is taken as fully right, the slope left with y is -0.037 +- 0.016 (FASHI) or -0.007 +- 0.014 (2M++), same objects.

## Choices I made
- HOST_RA is never a good value in this file (all are -999 or -9), so every place is the supernova's own.
- Joined rows: weighted mean brightness, smallest single error, since most of the error is shared. Five supernovae listed under two names were also joined, from places and dates only, before any real number.
- The miss is pulled in again at each step until it settles. Dealt-out misses are dealt in units of their error. Cube errors were the larger ones for beta.
- The row for host mass uses one straight term. The mean count is a least squares parabola through the four points.
