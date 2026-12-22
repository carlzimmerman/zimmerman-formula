# MGP1 blind second program: report
Written from FROZEN_CRITERIA.md alone. No other file of the lane, no git log or show output, none of CLF4, LGF1, WFI2, RBS1, LVM1 was opened. (The session's automatic git status listed the last few commit subjects; one names MGP1 and quotes forecast speeds of 0.57 to 0.83 of the simulated ones and a power of 4 to 5 errors. So I was NOT blind to the range of the first program's forecast p. I saw no real-pair result.)

## A. Real pairs, main row (rings 50-100-200-350-500 kpc)
| ring | N | s km/s | floor share |
|---|---|---|---|
| 50-100 | 207 | 194.7 +- 14.3 | 0.064 |
| 100-200 | 354 | 190.3 +- 8.8 | 0.041 |
| 200-350 | 450 | 182.8 +- 9.0 | 0.125 |
| 350-500 | 399 | 152.5 +- 9.5 | 0.255 |

1,410 pairs (1,529 before the unmeasured-target rule). The criteria quote 218, 386, 512, 477 = 1,593 "seen before freezing". I do NOT reproduce that count and did not find out why. Median z 0.098.

## B. Simulated pairs and D (500 bootstrap draws, both sides)
| ring | N per line of sight | s sim | floor | D | error of ln D |
|---|---|---|---|---|---|
| 50-100 | 249 | 204.8 +- 8.5 | 0.036 | 0.951 | 0.084 |
| 100-200 | 322 | 200.1 +- 6.7 | 0.075 | 0.951 | 0.057 |
| 200-350 | 330 | 191.0 +- 7.6 | 0.153 | 0.957 | 0.063 |
| 350-500 | 301 | 197.6 +- 8.4 | 0.239 | 0.772 | 0.076 |

Other draw of unmeasured galaxies: D 0.985, 0.924, 0.966, 0.810.

## C. Replay p, main (9,044 lone true pairs, 12 directions each)
No push over start: 1.076, 1.072, 0.992, 0.958 (check d passes). Reversal returns the start (worst 3e-12 Mpc).

| case | p ring 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| mu 0 canonical | 0.589 | 0.583 | 0.727 | 0.870 |
| mu 0.95 canonical | 0.601 | 0.605 | 0.731 | 0.866 |
| mu 3.5 canonical | 0.727 | 0.729 | 0.840 | 0.910 |
| mu 0.76 alt | 0.593 | 0.592 | 0.729 | 0.867 |
| m = 3, mu 0 | 0.572 | 0.565 | 0.730 | 0.856 |
| m = 3, mu 0.95 | 0.569 | 0.600 | 0.742 | 0.852 |

Pair-sampling error of p: 0.03, 0.02, 0.02, 0.03 (moves S by about 0.34; the rules do not include it).

## D. Grade, main data row
| case | S | ln A | word on this row alone | S without the outer ring |
|---|---|---|---|---|
| no push | 2.19 | -0.08 | ALLOWED | 0.38 |
| mu 0 canonical | 6.03 | +0.26 | RULED OUT | 3.80 |
| mu 0.95 canonical | 5.68 | +0.25 | RULED OUT | 3.53 |
| mu 3.5 canonical | 4.10 | +0.12 | STRAINED | 2.16 |
| mu 0.76 alt | 5.87 | +0.26 | RULED OUT | 3.69 |
| m = 3, mu 0 | 6.22 | +0.28 | RULED OUT | 4.11 |
| m = 3, mu 0.95 | 5.83 | +0.26 | RULED OUT | 3.84 |

Other voting rows (the weakest counts; 60 bootstrap draws, so S good to about 0.1):
| row | no push | mu 0 can | mu 0.95 can | mu 3.5 can | mu 0.76 alt |
|---|---|---|---|---|---|
| |dv| < 1500 (same p) | 2.17 | 6.07 | 5.71 | 4.11 | 5.90 |
| third galaxy 0.6 dex (same p) | 1.79 | 5.30 | **4.96** | 3.54 | 5.14 |
| z < 0.10 (same p) | 2.00 | 5.37 | 5.07 | 3.77 | 5.24 |
| both redshifts from DESI | 2.40 | 6.04 | 5.67 | 4.07 | 5.86 |
| backward, then forward | - | 5.27 | 5.00 | 3.49 | not run |

Reading: with the weakest row, mu 0 is RULED OUT (5.27); mu 0.95 canonical sits on the line (4.96 to 5.00, so STRAINED or RULED OUT by noise); mu 3.5 is STRAINED. That is FLOOR, not NO ROOM. The row "clock on stars 0.5 Gyr late" was not run.

## E. Attacks, worst first
1. **The outer ring makes the difference between STRAINED and RULED OUT.** It is the ring where the simulation itself misses the data (152 against 198 km/s, D = 0.77, 3.4 bootstrap errors), and where p is nearest 1. The push slows the inner pairs most; the data are low only outside, so the simulation's own miss is charged to the push. Rings 1 to 3 alone: 3.80 (mu 0), 3.53 (0.95), 2.16 (3.5). Only 30 per cent of the simulated pairs in that ring are within 1 Mpc in depth and 19 per cent are more than 4 Mpc apart, a quarter of the pairs sit in the floor, and width and floor trade off. "RULED OUT" there is not a clean statement about falling pairs.
2. **Is the simulation a fair stand-in?** Giving galaxies their star mass by peak halo mass instead of the simulation's own star masses changes the outer width from 198 to 174: D = 1.03, 0.96, 0.99, 0.88, no push S 1.36, mu 0 5.78, mu 0.95 5.40, mu 3.5 3.66. So a stand-in that fits the data better keeps mu 0 and 0.95 above 5 on the main row, and the 0.05 per ring for "everything else" is too small in the outer ring (that swap alone moves it by 0.13).
3. **The verdict near 5 is inside the test's own scatter.** p sampling 0.34 in S; seed of unmeasured galaxies 0.2 (5.79 / 5.46); history 0.7. In 2,000 made-up samples with NO push, mu 0 reads S >= 5 in 57 per cent and mu 0.95 in 44 per cent (median 5.16 and 4.84). The test's natural strength is about 5, so a pass over 5 is partly luck. A world with mu 0 reads "no push ALLOWED" in 1 per cent, so it is not a weak test for soft clocks; for mu 3.5 it is (36 per cent).
4. **Replay without friction or merging.** A rough drag (Chandrasekhar form, factor 2.5, in both runs) gives p 0.564, 0.529, 0.638, 0.747 and S 5.82 at mu 0; 5.16 at 0.95. Taking out pairs that came within 30 kpc as well: 6.82 and 6.38. Without drag, taking out pairs that came within 50 kpc in their own run: 5.89 and 5.42. Taking out, from both runs, those within 100 kpc in the no-push run: 5.18 and 5.29. So pairs that would have merged matter (18 per cent come within 50 kpc in 4.2 Gyr) but do not rescue mu 0: range 5.2 to 6.8.
5. **Can the held halo stay held?** The cap matters: median m of a galaxy falls from 8.7 far out to 4.1 at 50-100 kpc. Without the cap p is 0.42, 0.48, 0.71, 0.83 and S 8.4; with m = 1, S 4.02. The verdict is "RULED OUT if halos of m of about 3 or more stay whole for 4.2 Gyr"; if pairs strip each other down to m about 1 it becomes STRAINED. The replay resets m to its full value when a pair separates again; a stripped halo might not regrow. This is a gap in the model, not in the data.
6. **History.** Always soft (speeds scaled): S 4.81 (mu 0), 3.96 (0.95), 3.87 (3.5), all below the voting history, and there ln A is +0.48 and +0.39 (3 to 4 times its allowed error). "4.2 Gyr since z 0.5" is not right for my median pair at z 0.098: with H0 70 it is about 3.75 Gyr. With 3.8 Gyr S at mu 0 is 5.52.
7. **Halo outside its edge.** Letting the NFW run on past the virial radius: 5.81 and 5.42.
8. **Counts, not used by the test.** The push would leave only 0.72, 0.59, 0.66, 0.79 as many pairs per ring as no push. Fibre collisions touch ring 1 (55 arcsec is about 100 kpc at z 0.1), so this needs care, but it could be a second handle.
9. **Sky split.** Ring 3 is 159 in the northern half by declination and 205 in the southern half; the other rings agree. Red pairs 206, 195, 194, 164; pairs with a blue member 180, 184, 171, 142.

## Choices where the rules were unclear or I differ
- "Lone": projected 1 Mpc physical, 1500 km/s from either member's own redshift. Unmeasured = any flag other than 0 or -1, brighter or equal in r. Survey edges and masks not corrected. In the simulation "as bright" is replaced by star mass, through the whole depth of the box.
- The 15 km/s error is on dv. Sizes use H0 70 for DESI and h 0.678 for the simulation, not harmonised (3 per cent in R).
- Gaussian and floor are cut at |dv| = 1000 before scaling; the Gaussian is centred on 0.
- Weights: one set for all rings, from the whole main sample. Simulation bootstrap resamples 3D pairs, so the three lines of sight move together.
- Halo mass is in Msun/h: mass and radius then give 85 times the critical density in comoving units, as expected for this simulation. I divided by 0.678.
- NFW cut at the virial radius; Q never below 0; no separate point mass for the ordinary matter; 1 kpc softening.
- Main p: both members' m capped by the partner's Q(<d); no cap for "m = 3 everywhere".
- "Nearest galaxy of its size": within 0.5 dex and inside 10.6 to 11.4, mutual. Starting speeds include the Hubble flow.

## Not checked
Stars 0.5 Gyr late; soft since z 0.25; mu 0.5, 2, 6.3, 10; alt backward row; halved star masses; checks 7a (Kepler orbits), 7b, 7f, 7g, 7i; coverage of the errors (planted widths of 170 and 250 with a 15 per cent floor came back as 168 and 252); cosmic variance beyond one box; mask edges; why my pair count is 11 per cent lower.
