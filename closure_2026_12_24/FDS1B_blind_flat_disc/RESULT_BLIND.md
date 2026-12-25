# FDS1B: a second, blind program for the flat galaxy run forward in time

2026-12-24. Written from the physics in the task and FDS1's FROZEN_CRITERIA.md only; FDS1's programs, runs and results were not opened. Numbers and checks only; no word is given here. kappa = 1/2 and 5.41 FITTED; K, q, w_b by hand. Canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) are kept apart.

## The program

[fds1b.c](fds1b.c) (C, one core per run), [fit.py](fit.py) (the fit for s and a), [check_direct.py](check_direct.py) (sums over rings, no grid solver).

- Potentials at the centres of 120 x 93 cells: 0.3 kpc in R to 12 kpc and 0.2 kpc in z to 3 kpc, then each cell 5 / 6 per cent wider than the last, out to 300 kpc. Outer edge and everything beyond it: round shells.
- The push is the lowest point of a convex energy on the grid: Newton steps, conjugate gradients with a kept band factor in front, started from the last two steps. At every step the summed residual is under 1e-6 of the summed source.
- Bits laid down with quadratic weights; the force on a bit is the slope of the potential with the same weights, so energy is kept as the step goes to zero.
- 60,000 bits of 2.178e7 Msun, from 5,258 shells (cold mass 1.307e12 Msun); step 0.0005 Gyr, 21,580 steps.
- Meetings: pairs drawn at random inside each cell (round shells beyond 300 kpc), number 0.5 n (n-1) KR m dt / V.

## Known answers, checked first

| check | result |
|---|---|
| flat reference speeds, 8.122 / 20 / 50 kpc, canonical | 201.9 / 185.8 / 173.8 km/s (asked: 202.1 / 186.5 / 173.8) |
| same, cells half as wide | 201.1 / 185.5 / 173.8 |
| alt, for the record | 207.1 / 192.8 / 181.6 |
| round law speeds, canonical / alt | 191.8 / 179.9 / 171.5 ; 197.1 / 186.8 / 179.1 |
| flat cold matter laid down at rest, 1 Gyr, meetings on | s 0.999, a 1.000 over the last half; speeds 202.0 / 185.7 / 173.9 |
| same, no meetings | s 0.997, a 1.001 |
| both again, half the step | s 0.999, a 1.000 ; s 0.999, a 1.000 |
| energy books in those runs | no meetings: off by 4e9, against 7.0e12 of motion set free; with meetings: 1.125e12 lost in meetings, books agree to 1.1e10 (half the step: 6e9 and 5e9) |
| ordinary matter's pull against ring sums | 11 places at 1.1 kpc: within 0.05 per cent; in the plane at 8.122 / 20 / 50 kpc: +2.0 / -0.8 / +1.1 per cent |
| solve 100 times tighter (1e-8), first 0.6 Gyr | over 3.3 to 3.6 Gyr s 1.041 against 1.056, a 0.958 against 0.951, speeds within 0.3 km/s |

The laid-down flat state was cut where the pull falls to the threshold (about 130 kpc): 7.44e11 Msun in 34,121 bits.

## The runs: last 1 billion years (12.79 to 13.79)

| run | s | a | s with a = 1 | chi-square of the fit | V 8.122 | V 20 | V 50 |
|---|---|---|---|---|---|---|---|
| **canonical, meetings** | **1.002** | **0.999** | 1.000 | 0.0 | 201.9 | 185.7 | 171.7 |
| other random numbers | 1.002 | 0.999 | 1.000 | 0.0 | 201.9 | 185.7 | 171.5 |
| half the step | 1.002 | 0.999 | 1.000 | 0.0 | 201.9 | 185.7 | 171.8 |
| twice the bits | 1.001 | 0.999 | 1.000 | 0.0 | 201.9 | 185.7 | 171.7 |
| cells two thirds as wide (own flat reference: 202.0 / 186.4 / 173.9) | 1.001 | 0.999 | 1.000 | 0.0 | 202.0 | 186.4 | 172.1 |
| **canonical, no meetings** | **0.604** | **0.956** | 0.556 | 14.5 | 202.7 | 176.1 | 141.6 |
| half the step | 0.626 | 0.953 | 0.573 | 14.2 | 202.6 | 175.8 | 141.7 |
| twice the bits | 0.604 | 0.952 | 0.552 | 14.1 | 202.5 | 175.8 | 142.5 |
| canonical, no push, no meetings | 0.293 | 1.838 | 0.956 | 272.6 | 240.5 | 195.3 | 149.4 |
| **alt, meetings** | **1.001** | **0.999** | 1.000 | 0.0 | 207.1 | 192.8 | 179.2 |
| **alt, no meetings** | **0.624** | **0.964** | 0.583 | 19.3 | 208.1 | 182.5 | 140.9 |

Errors in the fit as given: 3 per cent of the whole flat pull at the 11 places, 1.5 / 3.7 / 15 per cent in the plane. Chi-square is over 14 places with 2 free numbers. The no-push row is not described by the two shapes (chi-square 273); its s should not be read alone.

Cold pull over the flat reference at the 14 places (4.4 to 9.4 kpc at 1.1 kpc up; then 8.122, 20, 50 kpc in the plane):

- canonical, meetings: 1.000 at each of the 11; 1.000, 1.000, 0.970
- canonical, no meetings: 0.860 0.834 0.809 0.784 0.757 0.728 0.700 0.675 0.654 0.633 0.612; 1.021, 0.839, 0.596
- alt, meetings: 1.000 at each of the 11; 1.000, 1.001, 0.970
- alt, no meetings: 0.882 0.854 0.827 0.800 0.777 0.751 0.724 0.693 0.667 0.645 0.620; 1.025, 0.842, 0.529

Read once more from the bits themselves by ring sums, without the grid solver, at eight moments (7, 8, ... 13 and 13.79 Gyr): canonical with meetings, mean s 1.011, a 0.992 (single moments 0.94 to 1.06); without meetings, mean s 0.615, a 0.951 (single moments 0.57 to 0.66).

## s at each whole billion years (mean over the 0.1 Gyr before it)

| Gyr | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|
| canonical, meetings: s | 0.980 | 1.001 | 1.004 | 1.011 | 1.005 | 1.004 | 1.002 | 0.998 | 1.003 | 1.001 |
| a | 1.004 | 1.000 | 0.995 | 0.994 | 0.998 | 0.998 | 0.998 | 1.002 | 0.998 | 1.000 |
| V 8.122 | 202.5 | 201.9 | 202.0 | 201.9 | 202.0 | 201.9 | 201.9 | 201.9 | 201.9 | 201.9 |
| V 20 | 186.3 | 186.3 | 185.0 | 184.9 | 185.6 | 185.7 | 185.7 | 186.5 | 185.8 | 185.9 |
| canonical, no meetings: s | 0.576 | 0.665 | 0.599 | 0.611 | 0.565 | 0.643 | 0.616 | 0.596 | 0.616 | 0.625 |
| a | 0.966 | 0.964 | 0.970 | 0.963 | 0.970 | 0.955 | 0.955 | 0.953 | 0.950 | 0.962 |
| V 8.122 | 202.5 | 202.8 | 202.4 | 202.5 | 202.8 | 202.3 | 202.8 | 202.4 | 202.3 | 202.8 |
| V 20 | 178.5 | 177.4 | 179.0 | 178.2 | 177.7 | 177.3 | 176.2 | 176.2 | 175.7 | 176.2 |
| alt, meetings: s | 0.995 | 1.004 | 1.001 | 0.998 | 0.997 | 1.002 | 1.004 | 1.003 | 1.000 | 0.999 |
| alt, no meetings: s | 0.573 | 0.570 | 0.588 | 0.607 | 0.589 | 0.651 | 0.612 | 0.599 | 0.636 | 0.613 |

With meetings (canonical) s is 0.39 (a 0.90, poor fit, chi-square 25) over 3.0 to 3.1 Gyr and 1.04 to 1.06 (a 0.95 to 0.96) over 3.3 to 3.6 Gyr.

## The cold bits near the Sun's distance, last 1 billion years

| run | median height, turned bits, abs(R-8) < 1, z < 8 | random speed up and down, calm, z < 3 | random speed in and out | mean in/out speed |
|---|---|---|---|---|
| canonical, meetings | 2.02 kpc (2.13 other random numbers, 2.20 half the step, 2.01 twice the bits, 2.01 finer cells) | 0.1 km/s | 0.2 km/s | 0.0 |
| canonical, no meetings | 2.33 kpc (2.39 half the step, 2.32 twice the bits) | 34.7 km/s | 35.7 km/s | 0.1 |
| alt, meetings | 2.03 kpc | 0.1 km/s | 0.1 km/s | -0.1 |
| alt, no meetings | 2.31 kpc | 32.2 km/s | 32.1 km/s | -0.2 |

The flat state laid down at rest has the same median height (1.99 to 2.06 kpc): in the flat law most cold matter within 8 kpc of the plane there is not in a thin sheet. About 420 bits sit in that ring (canonical), 480 (alt). At 20 kpc with meetings (canonical): 0.4 km/s up and down, 0.5 in and out; without: 44 and 37. Calm share 1.000 in every run: no pair met faster than 900 km/s. Share of bits that have turned round: 0.475 at 4 Gyr, then 0.603, 0.719, 0.824, 0.916, 0.996 at 9 Gyr, 1.000 at 10 Gyr. Meetings counted: 7.4e6 (canonical), 9.3e6 (alt). Cold mass at 13.79 Gyr inside 8 / 20 / 50 / 100 / 200 kpc, canonical with meetings: 2.62e10 / 9.63e10 / 2.77e11 / 5.88e11 / 8.91e11 Msun; without: 2.63e10 / 8.19e10 / 1.37e11 / 3.01e11 / 6.37e11.

## What is approximate, or a choice of mine

1. The supply is the shells inside 1.15 x 20 x the ordinary mass, as told. All of it has turned round by 9 to 10 Gyr, so nothing new turns round in the last 4 Gyr. The file's outer shells were not used, and a case where matter goes on turning round until today was not run.
2. The weights smooth over about one cell (0.3 x 0.2 kpc). The pulls of the run and of FLAT are read with the same smoothing; ROUND is by formula. In the plane at 8.122 kpc the grid's ordinary pull is 2 per cent above the ring sum (about 1 per cent with cells half as wide). That adds about 1 km/s to the speeds there, for the run and the flat reference alike.
3. A bit is a ring of 2.2e7 Msun; smaller lumps are not followed. Everything is even round the axis and mirrored in the plane: no bars, arms, warps or satellites.
4. The push is sourced by calm bits only, less the whole mean density given, and is taken as settled at every moment.
5. The threshold's smoothing factor E/sqrt(E^2 + 0.0015^2) is kept above the threshold too.
6. The mass inside r used for the sideways speed at turning round counts the cold matter with its share of ordinary matter, the galaxy, and the even ordinary background.
7. Each bit takes its shell's own radius and speed (about 10 bits a shell in the inner part), direction at random.
8. Only the round part of the fields is kept at the outer edge.
9. Energy books were kept only in the runs without expansion.
10. Without meetings, s moves by 0.02 with half the step and by less than 0.001 with twice the bits. No finer grid was run for it. For alt, none of the rows with a changed step, grid or bits was run.
11. One growth only (supply 20, growth 1). FDS1's other three were not run here.

Data (not committed): _external_data/fds1b/. Build: clang -O3 -mcpu=native -o fds1b fds1b.c -framework Accelerate.

Termination line: FDS1B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
