# R2, red team on the settling cloud: NOT KILLED, NOT ESTABLISHED. The answer is (c) open
Ordinary effects at published size do not make the gain: 0 of 24 simulated samples reach it in any of the three sets (COMPUTED). Pushed all one way they need about twice their size, and then the action's own field wins too, which the real sets A and B exclude.
But the real gains are also larger than the rule itself would give if it were true (0 of 24 in each set), and on set A a plain dip with the same outer cloud does better.

Information only. No gate word moves. kappa = 1/2 stays FITTED. Nothing was fitted to the real speeds of sets B and X. The committed test is reproduced: +30.6 / +32.8 / +19.3.

## 1. Can ordinary effects make the gain? (clean sample, gain over the round relation, mean and range; `r2_words.out`)
| truth | A (real +31) | B (real +33) | X (real +19) | reach the real gain, A B X | action over round, A B X (real -63, -27, 0) |
|---|---|---|---|---|---|
| round relation | -9 (-19 to -2) | -9 (-20 to +2) | -9 (-19 to +1) | 0 0 0 of 24 | -41, -26, -32 |
| round + published effects | -5 (-20 to +11) | -5 (-20 to +8) | +1 (-11 to +17) | 0 0 0 of 24 | -43, -25, +9 |
| round + pushed effects | +10 (-3 to +21) | +16 (0 to +32) | +11 (+2 to +23) | 0 0 3 of 24 | -3, +17, +32 |
| same x 1.5 | +14 | +28 | +20 | 0 1 7 of 12 | +18, +39, +61 |
| same x 2 | +20 | +36 | +25 | 2 8 9 of 12 | +31, +56, +81 |
| same x 3 | +29 | +50 | +35 | 5 12 11 of 12 | +55, +81, +108 |
| round + aimed mix x 1 | +2 | +6 | +9 | 0 0 1 of 12 | -37, -16, +4 |
| aimed mix x 4 | +23 | +29 | +27 | 5 3 9 of 12 | -41, -4, +48 |
| action's field | -18 | -1 | -15 | 0 0 0 of 16 | +42, +38, +35 |
| action + published effects | -10 (-24 to +6) | +3 (-9 to +14) | -4 (-15 to +9) | 0 0 0 of 16 | +20, +24, +54 |
| **the rule itself** | +12 (+2 to +19) | +9 (-1 to +19) | +9 (-1 to +18) | 0 0 0 of 24 | -47, -17, -35 |

- Published = molecular gas 7 %, helium, full gas layer, gas beyond the last point, dispersion 16 to 6 km/s, line of sight, stars 1.5 x thicker (a test range), half the beam left in, and at random: bars 20 %, warps, streaming, gradient scatter .05, distance and inclination.
- Pushed = only what raises the rule: no molecular gas, mass-to-light gradient of the reversed sign in every galaxy, bars in 60 % of discs all lowering the speed by 10 %. Neither of the last two is published for all discs. Without both: -4, +3, +1.
- Aimed = chosen after the first table to raise the rule and keep the action down (molecular gas, gas beyond, line of sight, thicker stars, one-sided bars).
- All three real gains together: never at size 1. One common factor: about 2 for the sum of the three (81 against 83; A alone needs 3 or more, B 1.8, X 1.5). Published signs only: a factor of 6 still gives -5, +3, +6.
- **Cross-check.** At the factors that fake the gain the action beats the round relation. Samples that match both real numbers: pushed x 1.5, 2 and 3: 0 of 12 in every set; aimed x 4: 2, 1, 0 of 12.
- Real set A with the fixed effects as a template (`r2_parts_A.out`): published +6.8, pushed +7.5, pushed x 2 -31. The rule on top of the published ones still gains 26 more.
- The rule's size, if free, is 2.0 +- 0.5 on B. Its simulated gain is a third to a half of the real one. The shape may be about right, the size is not (ARGUED).

## 2. Which part carries it? (set A, clean / inside / beyond; without the three best in brackets for clean)
| | real | true round, simulated clean | true rule, simulated clean |
|---|---|---|---|
| full rule | +30.6 (+15.9) / +13.3 / +11.3 | -9 | +12 |
| action inside, round relation outside | -4.2 (-14.5) / +7.9 / -12.0 | -13 | -6 |
| round relation inside, round cloud outside | +14.6 (-5.4) / -1.6 / +17.1 | -14 | +1 |
| 10 % dip at half a length, round relation outside | +18.0 (+7.3) / +17.4 / +0.1 | -15 | -9 |
| **10 % dip, round cloud outside** | **+39.6 (+20.7)** / +21.5 / +17.3 | -22 | -1 |

Neither half works alone. The action's field is not needed inside: a dip does better by 9. The dip's depth, place and width were set by hand from set A's own leftover, so this is a description, not a rival law.
Frozen rule, gain by radius in disc lengths (whitened points, inner first; `r2_gal.out`). A gains mostly at 2 to 4 lengths, B inside 2: the halves agree on the sum, not on the place.

| | 0-.35 | .35-.7 | .7-1 | 1-2 | 2-4 | 4-7 | >7 | rest |
|---|---|---|---|---|---|---|---|---|
| A | +1.5 | +1.3 | +3.1 | +5.1 | +11.7 | +2.4 | +0.4 | +4.9 |
| B | +7.1 | +1.5 | +5.4 | +8.7 | +2.0 | +4.2 | +0.8 | +3.1 |
| X | -1.9 | +3.3 | +0.4 | +2.4 | +3.8 | +4.1 | +3.9 | +3.4 |

## 3. Problem galaxies (`r2_flags.out`; every galaxy in `parts/parts_gal.json`)
- **A, gains**: UGC 731 +9.9 and UGC 7524 +2.5, the two examples of the paper on kinematically lopsided galaxies (astro-ph/9811424; 1103.4928 calls UGC 731 symmetric); UGC 191 +2.2; NGC 3726 +2.2 (bar, warp, 1605.01638); UGC 5414 +2.1 (Tully-Fisher distance 16 against 9.4 Mpc). **Losses**: UGC 2259 -2.5 (H-alpha curve 5 to 10 km/s above HI, astro-ph/0411001), IC 2574 -1.3, NGC 3877 -1.2.
- **B, gains**: F583-1 +9.5 (no fault found); NGC 2976 +4.7 (bar, the corrected curve rises more steeply, astro-ph/0703688; inclination +- 10 deg); NGC 5585 +4.2 (strong warp; bar signature, inclination 36 or 51.5 deg, 0805.0976; distance 5.7 against 7.1 Mpc); F568-3 +3.4, F574-1 +2.5, UGC 11557 +2.5 (inclination +- 10 deg). **Losses**: UGC 4325 -3.2 (distance 12.4 against 9.6), NGC 4100 -1.3, UGC 7261 -1.1.
- **X, gains**: D631-7 +4.8, DDO 154 +3.6 (slow dwarfs), UGC 9037 +4.2 (non-circular flows, 1407.1744), UGC 128 +3.0, NGC 300 +2.4 (inclination +- 10 deg). **Losses**: NGC 5371 -3.4 (poor fit in this kind of law, 1603.02685), NGC 2998 -3.1, UGC 634 -2.2.
- Catalogue flags do not carry the gain. Barred discs (S4G) gain less than the rest in all sets. Large inclination error: +11.9 of 32.8 in B from 11 discs. Slow dwarfs: +12.1 of 19.3 in X from 9. Lopsided: +16.3 of 30.6 in A from 7, of which UGC 731 is 9.9. No flag repeats across sets.
- "No fault found" is not "clean": the search was quick and used abstracts and search summaries.

## 4. Fair chance level of +32.8 on B
- The choice among 12 members was made on A and costs nothing on B. Only the three finalists count.
- The galaxies' own gains with random signs: 0.5 % (A 0.1 %, not evidence, it was searched; X 4 %). Times three finalists: **about 1.5 %**.
- Simulated mean (-5) with the real scatter: 0.08 %. Best of 12 on A, then tried on B, published effects, 144 pairs of 12 and 12 samples: highest +11, none at +32.8. With the pushed effects 48 % reach it.
- The real scatter per galaxy is 1.8 against 0.9 to 1.1 simulated: real curves hold more than the noise model does. So the random-sign number is the honest one.
- With the pushed effects 0.04 wins on A in 10 of 12 samples; the real winner is 0.02.

## 5. Where it stands
**(c) Open.** Chance is unlikely (1.5 %) and no listed effect at published size does it. Yet the gain is two to three times what the rule predicts, comes from different radii in A and B, falls to +14.4 without three galaxies, and a plain dip does as well inside. The data support "a deficit inside and a slightly falling outer curve", not orbital time.
**One measurement:** two-dimensional velocity fields and stellar mass maps at a tenth of a disc length, for unbarred discs of similar disc length whose orbits at half a length take well under and well over 290 Myr. The rule puts the deficit only in the fast ones; an ordinary dip follows the disc length in both (ARGUED).

## Limits
Effects enter as first-order changes of ln V; factors above 1 are formal. Pushed and aimed mixes were chosen by looking at single effects (`r2_single.out`). Set X has no beam correction in the test. Unmodelled: lopsided discs, dust, errors shared by one survey. Tries on real set A: `../parts/trials_R2.tsv`.
