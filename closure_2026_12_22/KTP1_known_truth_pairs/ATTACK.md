# KTP1 attack: one real fault, in row R4. With it the grader says FLOOR GONE; mended, FLOOR STANDS holds on both footings

2026-12-22; first text 22:15 EST, before `ktp1_grade.out` existed; brought up to date 22:23, after it and amendment A4. By a reader who had everything. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Scores come from my own copy of the score on the lane's new worlds (three kicks main, two kicks rows); the grader's first output has the same numbers. Scripts and outputs: `_external_data/ktp1_attack/`.

## Verdict

| | canonical | alt |
|---|---|---|
| As first graded | FLOOR GONE (R4 reads 4.50 / 4.17 / 4.60) | FLOOR GONE (R4 4.12 / 4.55 / 4.17) |
| R4 mended to the frozen text | **FLOOR STANDS** (weakest 6.33 / 6.20 / 5.54) | **FLOOR STANDS** (weakest 6.44 / 6.28 / 5.73) |

Three numbers = mu_K 0, the window, 2. **The first line must not be used: it is a slip in the program.** The second is firm at 0 and the window and should be marked **narrow at 2**, as WGH1's was. It hangs on one outside number, the lensing weight of all pairs.
The grader (22:19) did say FLOOR GONE. Amendment A4 mends the line; its formula is the right one (checked by hand against mine and the blind program's). The mend came after the word was seen; what makes it fair is that the frozen text and the blind program both had the true escape speed before.

## 1. Row R4 uses the wrong escape speed (decides the word)
The criteria take a galaxy out when it is slower than "its escape speed". `ktp1_move2.c`, `merge_near`, tests v^2 < 2 G M(<d) / (d + 5). That counts only the mass inside d. The escape speed of the halo the lane uses (concentration 9, mass out to 6 radii) is 1.9 times higher at a tenth of the halo radius, 2.4 at a twentieth, 3.5 at a fiftieth.
- **Test:** only that line changed, the lane's own mover, same start, same kick. Taken out in the twin: 35,687 galaxies instead of 12,595; the blind program had 35,645. Twin speeds 275, 250, 215, 186 km/s (blind 287, 250, 217, 193) instead of 214, 186, 181, 175.
- **R4 with the true escape speed:** P .602 .672 .708 .890 at mu_K 0, .641 .640 .645 .775 at 2 (canonical); .625 .681 .705 .930 and .648 .612 .648 .783 (alt). **S 6.55 / 6.38 / 6.44 (canonical), 6.56 / 7.04 / 6.65 (alt).** One kick, five mock skies. All other rows read 5.54 or more.
- **Why the slip pulls S down:** the slow world is judged by the full pull, which its galaxies do not feel. So it loses its slowest galaxies (16,300 against 12,600), which are the signal.
- **Is the word at the mercy of the merging rule? No.** The lane's low threshold, but with the pull the galaxy really feels in it: 9,293 taken out, S 6.84 (canonical 0) and 6.86 (alt 0). Both consistent rules pass.
- Even mended, R4 is a poor row: its twin (275 km/s) no longer looks like the simulated sky (178), because it takes out galaxies which the simulation says survived. It should not carry a word in either direction.

Nothing else wrong was found in the mover: signs, factors of a, the held limit (unsoftened, summed as a vector), near and far shares, the margin of the pair list, the late start of R2. P of the main worlds agrees with the blind program within 0.03 in every ring at 0 and 2. The half step now agrees within 0.01. Twin and exact return now agree (176 to 181 against 178 km/s in the nearest ring). In the grader, twin per row, P, S and the order of the words follow the text.

## 2. The weight carries the verdict
Weakest row, R4 left out:

| weight | canonical 0 / window / 2 | alt 0 / window / 2 |
|---|---|---|
| all pairs, 0.876 +- 0.127 | 6.33 / 6.20 / 5.54 | 6.44 / 6.28 / 5.73 |
| old sky, 0.73 +- 0.15 | 6.08 / 5.81 / 5.37 | 6.17 / 5.96 / 5.54 |
| near pairs, the ones timed, 0.93 +- 0.22 | 5.01 / 4.56 / 4.34 | 5.03 / 4.90 / 4.40 |
| fresh sky, 1.20 +- 0.23 | 4.66 / 4.17 / 3.93 | 4.68 / 4.55 / 4.00 |

- Near pairs alone would give FLOOR LOWERED TO 0, on the line; the fresh sky alone FLOOR GONE.
- **Using all pairs is fair, but it is an assumption:** that the simulation's halos are off by the same factor near and far. The three distance groups agree (chi-square 0.18 for 2). Old and fresh differ by 1.7 errors.
- What the near pairs lack is precision, not a low value: 0.93 with the error of all pairs still gives 5.4 or more everywhere.
- **How much room:** at 0.876 the total error may grow to 0.22 / 0.185 / 0.16 (canonical, mu_K 0 / window / 2) and 0.225 / 0.21 / 0.175 (alt). So a hidden near-far difference of about 0.18 / 0.13 / 0.10 and 0.19 / 0.17 / 0.12 is allowed. At error 0.127 the word at 2 turns above a weight of 1.08 (canonical) and 1.14 (alt); at 0 above 1.39 and 1.43.

## 3. The box error: the blind report counts it twice
Its 4.97 and 5.03 at mu_K 2 add P's box error on top of the error of D. But D is already divided by the simulated sky of the same box, and the twin moves with that sky. The score needs the error of (simulated speed x P) once. 27 blocks left out in turn, with the correlations between rings:

| | as graded | added on top | counted once |
|---|---|---|---|
| main, 0 (canonical / alt) | 7.16 / 7.47 | 6.34 / 6.50 | 7.14 / 7.47 |
| main, 2 | 6.38 / 6.71 | 5.84 / 6.10 | 6.39 / 6.62 |
| **R5, 2** | 5.66 / 5.69 | 5.35 / 5.39 | **5.50 / 5.60** |

(One kick, five seeds, main data row.) **No word changes,** done either way. The blind report's 4.97 also borrows the main row's box error for R5; R5's own is smaller (0.05, 0.03, 0.03, 0.04 in ln P). R1 to R3 have no block test; they start at 6.18 or more at mu_K 2, the largest loss seen is 1.0 when added on top.

## 4. Satellites: the floor needs them, and the real sky seems to have them
- With no satellites at all S at mu_K 0 is 3.96 / 3.99: the floor would be gone. With a quarter of the odds it is 6.35 / 6.56 (main) and at mu_K 2 5.13 / 5.21 (R5). With half: 6.83 / 7.08 and 5.34 / 5.40. More satellites raise it. (Share moved in the simulated sky, the twin and the slow world alike.)
- DESI's own group finder puts a satellite in 92, 88, 73, 43 per cent of the real pairs, near to far. Its decision, learned from the real pairs and put on the simulated ones: 91, 87, 72, 43. Truth in the simulation: 95, 85, 62, 28. **Weak test:** the finder looks at distance, speed and mass, which already agree.

## 5. Pairs that merged before redshift 0.19
At mu_K 0 to bring S to 5 the slow sky would have to hold 0.24 to 0.26 extra pairs for each pair counted, all moving at full speed; at 0.8 of full speed 0.7 to 0.8. The blind X45 row, which keeps them, has fewer pairs in every ring than its twin and reads 6.82 there. So this door is open at mu_K 2 only (4.97 / 5.14, no vote). X45 on alt at mu_K 0 was not run.

## 6. The slow fall is switched on late
This helps the soft clock. Galaxies still carry speed from before. In the two-body replay P at mu_K 0 falls with time: .59 .67 .83 .92 after 2 Gyr, .56 .61 .74 .88 after 3.8, .56 .54 .61 .79 after 8. A longer slow fall is ruled out harder. Against it stand only the missing merged pairs (5) and halos that never felt the slow fall while growing, which nobody here can test.

## 7. Named by nobody so far, or only in passing
- **The number of close pairs leans the other way.** Real over simulated pairs, widest ring = 1, fibre losses put back: 0.69, 0.79, 0.95 (+- 0.06). The slow worlds give 0.68, 0.61, 0.80 (mu_K 0) and 0.68, 0.63, 0.79 (2); no slow fall gives 1. Chi-square for three rings: 39 without slow fall, 14 to 15 with it, 4 to 9 for R5. **It cannot vote:** the merging rule alone moves the same counts by more (0.30, 0.55, 0.86 in the twin of the mended R4). But nobody should write that every property of these pairs speaks against a slow fall.
- **S = 5 is not five standard errors.** It is a chi-square of 25 for four degrees of freedom, about 4.1; 5.54 is about 4.6. The lines are as frozen; the wording "standard errors" in MGP1 and WGH1 is too strong.
- **Heavier halos change P.** The best fit under slow fall wants halos 1.65 to 1.8 times as heavy, and P is then up to a tenth higher in the inner rings (replay). S falls by up to 0.5: 5.54 / 5.80 (main, 2), 5.50 / 5.56 (R5, 2, forward replay). No word changes.
- **Halos stripped to the weight of the stars** (held m = 1 for every galaxy; the law does not say so): about 5.2 / 5.3 at mu_K 0, 4.2 / 4.4 at 2. An estimate from the replay's ratio, not a box run.

## 8. Is the word too weak?
No. The method test is clean: a true slow fall is never read as ruled out (0 of 100 in all six worlds), and the 10 km/s row reads 6.5 or more. At 0 and the window it is about as firm as WGH1's own (6.2 to 6.4 here, 5.95 to 6.6 there), at 2 a little firmer (5.54 / 5.73 against 5.2 / 5.4). It does not reach beyond 2: the blind program's data rows at 3.5 read 4.96 / 4.87.

## What I could not check
The mended R4 has one kick here; a second is the lane's. MGP1's D and WGH1's weight were taken as given. The satellite share of the real sky has no independent measurement here.

KTP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
