# SYN25, blind repeat: what I got

Second program, written from FROZEN_CRITERIA_SYN25.md alone. Sections 1 to 5 were fixed (hash in `parts/numbers_fixed.sha256`) before I opened the main lane's pages. When I made this folder I saw the names of two files of the main lane (`syn25_shells.c`, `syn25_shells.py`) and a folder `lean`; I did not open them. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.

**In short.** Round shells: only 2 of my 12 cells settle on each footing, alpha 3 from starts A and C. At alpha 1 none does. In most misses the inner halo comes back to the law, and too much charge has been thrown out of the outer part. Drift at alpha 1, canonical: **26.8 km/s** (three runs), which MATCHES 32 +- 4.

## 1. Round shells (part 2), ordinary matter 2e10

Pull over the law's, in dex, mean over the last of 8 Gyr. 4,000 shells, step 0.1 Myr.

**Canonical.** Edge 69.7 kpc; radii for A, B, C: 2.0, 3.2, 5.2, 8.3, 13.4, 21.5, 34.6, 55.7 kpc. Start D has twice the charge, so its own resting edge is 135.2 kpc; radii 2.0, 3.5, 6.3, 11.1, 19.6, 34.6, 61.2, 108.2 kpc.

| alpha | start | settles | r1 | r2 | r3 | r4 | r5 | r6 | r7 | r8 | largest swing |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.3 | A | no | +0.000 | +0.000 | +0.000 | +0.000 | -0.001 | -0.053 | -0.244 | -0.437 | 0.014 |
| 0.3 | B | no | +0.000 | +0.000 | +0.000 | +0.000 | -0.157 | -0.336 | -0.523 | -0.713 | 0.018 |
| 0.3 | C | no | +0.000 | +0.000 | +0.000 | -0.001 | +0.000 | -0.032 | -0.220 | -0.415 | 0.010 |
| 0.3 | D | no | +0.000 | -0.001 | +0.000 | -0.001 | -0.089 | -0.319 | -0.552 | -0.778 | 0.021 |
| 1 | A | no | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | -0.002 | +0.012 | -0.178 | 0.022 |
| 1 | B | no | -0.002 | -0.001 | +0.000 | +0.000 | -0.114 | -0.296 | -0.485 | -0.679 | 0.009 |
| 1 | C | no | -0.001 | +0.000 | +0.000 | +0.000 | +0.000 | +0.002 | +0.008 | -0.156 | 0.015 |
| 1 | D | no | +0.000 | +0.001 | -0.001 | +0.000 | -0.010 | -0.235 | -0.469 | -0.694 | 0.019 |
| 3 | A | **yes** | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | -0.001 | -0.001 | -0.003 | 0.022 |
| 3 | B | no | -0.089 | -0.157 | -0.247 | -0.363 | -0.504 | -0.666 | -0.843 | -1.030 | 0.000 |
| 3 | C | **yes** | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | -0.001 | -0.005 | -0.001 | 0.022 |
| 3 | D | no | -0.051 | -0.147 | -0.271 | -0.429 | -0.617 | -0.829 | -1.055 | -1.290 | 0.000 |

**Alt.** Edge 63.5 kpc (D 123.2); radii 2.0, 3.2, 5.0, 8.0, 12.7, 20.2, 32.0, 50.8 kpc; D 2.0, 3.5, 6.1, 10.6, 18.5, 32.4, 56.5, 98.5 kpc.

| alpha | start | settles | r1 | r2 | r3 | r4 | r5 | r6 | r7 | r8 | largest swing |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.3 | A | no | -0.001 | +0.000 | +0.000 | +0.000 | +0.000 | -0.052 | -0.239 | -0.430 | 0.011 |
| 0.3 | B | no | +0.000 | +0.000 | +0.000 | -0.003 | -0.162 | -0.338 | -0.522 | -0.710 | 0.017 |
| 0.3 | C | no | +0.000 | -0.001 | +0.000 | -0.001 | +0.002 | -0.032 | -0.218 | -0.408 | 0.011 |
| 0.3 | D | no | +0.000 | +0.000 | +0.000 | +0.000 | -0.096 | -0.320 | -0.548 | -0.776 | 0.009 |
| 1 | A | no | -0.001 | +0.000 | +0.000 | +0.000 | +0.000 | +0.001 | +0.003 | -0.173 | 0.030 |
| 1 | B | no | +0.000 | +0.001 | +0.000 | +0.000 | -0.125 | -0.304 | -0.489 | -0.678 | 0.006 |
| 1 | C | no | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | -0.001 | +0.003 | -0.150 | 0.030 |
| 1 | D | no | -0.001 | -0.001 | -0.001 | +0.001 | -0.013 | -0.239 | -0.466 | -0.692 | 0.013 |
| 3 | A | **yes** | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | +0.015 | +0.004 | 0.031 |
| 3 | B | no | -0.111 | -0.180 | -0.270 | -0.385 | -0.523 | -0.681 | -0.852 | -1.034 | 0.000 |
| 3 | C | **yes** | +0.000 | +0.000 | +0.000 | +0.000 | +0.000 | +0.001 | +0.021 | +0.007 | 0.026 |
| 3 | D | no | -0.072 | -0.170 | -0.294 | -0.451 | -0.636 | -0.843 | -1.063 | -1.292 | 0.000 |

- For D I read "resting edge" as the edge of the charge the cell holds. With the edge of the undoubled charge (69.7, so out to 55.8 kpc) D still misses: it is already 0.23 dex low or worse near 40 kpc.
- **Why it misses.** The hot start blows charge out in the first 1 to 2 Gyr. It does not come back in 8 Gyr. The friction acts against the local mean motion, so it cools the crossing of streams but does nothing against a common outflow.
- Alpha 1, starts A and C, miss at one radius only, the outermost (-0.18 and -0.16), and creep back by about 0.01 per Gyr or less at the end.
- Alpha 3 from B and D is the worst of all. From B the pull near the edge is 1.03 dex low, which is ordinary matter alone: practically all the held charge is gone.

## 2. Checks of part 2

| check | result |
|---|---|
| halo at rest stays within 0.01 dex for 8 Gyr, alpha 0 and 1 | PASS (0.000) |
| swing time, P5's formula for a point mass, within 3 per cent | **FAILS as written** at 5 and 10 kpc (0.950, 0.961 of it), passes at 20 and 30 (0.975, 0.982), spoiled by shells crossing at 40. The formula is for a point mass; here the matter is spread out. With the slope of the Hernquist pull put in, the expected ratios are 0.948, 0.958, 0.971, 0.979: agreement within half a per cent |
| energy with the friction's loss, within 2 per cent | PASS, worst 0.06 per cent |
| push cut by 10 per cent (canonical, alpha 1, A) | cannot serve as sabotage, since that cell does not settle anyway. It moves the pull up by as much as 0.12 dex at 40 kpc, where the uncut run is within 0.012. Not run on a cell that settles |
| friction on inward motion only (same cell) | worse: -0.63 at the outermost radius |
| half the step; 3 times wider averaging; twice the shells; other random start | same words, changes of at most 0.02 dex |
| cap | reached in at most 0.04 per cent of all shell steps over 8 Gyr, but in about 10 per cent in the first 20 Myr of B at alpha 3 |
| cap at 0.8 in place of 0.97 (B at 1 and 3, D at 3) | the words stay "no"; numbers move by up to 0.26 dex. My energy sum is written for 0.97, so it does not close for these rows |

## 3. The drift (part 3), alpha 1, canonical

Fields, galaxies, stars, fits and search from my SYN24 programs. Held charge (62.4 in the Milky Way, 6.0 in the Clouds, 1e10 Msun) starts at rest on the law of the galaxy's own spread-out matter. Its innermost part (4 kpc, 0.83; Clouds 3 kpc, 0.29) is tied to the disc. Push by the quasi-linear form. Friction towards the mean speed in cells (50 shells, 8 x 16 in angle).

| run | start distance, sideways speed | end: outward, sideways | main fit | plain | line of sight |
|---|---|---|---|---|---|
| 1 | 244.0, 75.4 | 63.2, 312.0 | 26.9 | 20.7 | 28.2 |
| 2 | 249.9, 74.3 | 64.2, 314.9 | 26.6 | 20.8 | 28.0 |
| 3 | 248.1, 74.5 | 64.2, 313.9 | 26.8 | 20.5 | 28.1 |
| **mean** | | 63.9, 313.6 (wanted 68.2, 312.7) | **26.8** | 20.7 | 28.1 |

Against 32 +- 4 with the forecast error 4.1: 0.9 errors, **MATCHES**. Plain fit 2.0 errors, right on the line. Line of sight 0.7. By distance (run 1): 15 km/s at 40 to 50 kpc, 43 at 80 to 120.

The held halo keeps its shape: its 10, 50 and 90 per cent radii go from 8.4, 31.4, 80.1 to 8.4, 31.1, 77.8 kpc; a little spreads past R_3 (99 per cent radius 97 to 102).

## 4. Checks of part 3

| check | result |
|---|---|
| lone Milky Way, 3 Gyr | PASS: drift 0.0, mass inside 20, 50, 100, 200 kpc 0.992, 1.000, 1.008, 1.000. The drift is zero by build (mirror pairs), so only the masses test anything |
| momentum, centre of mass within 3 per cent | PASS: 0.25 and 0.09 per cent |
| half the step | PASS: 26.8 against 26.9 |
| a quarter of the tracers | PASS: 25.8 against 26.9, but that run ends at 49 km/s outward, not 63 |
| cap | never used outside the tied core and inside 100 kpc |
| whole halo free on round orbits | 31.6 and 29.5, mean 30.5; SYN23's free end 27.6, my SYN24 value 28.1. So the start on round orbits adds about 2 to 3 km/s |

## 5. What I object to, and what I left out

1. **Part 3 does not test what part 2 finds.** Its halo starts cold and at rest on the law. Part 2 says a hot halo of a smaller galaxy does not get there at alpha 1. The drift says the equation carries a halo that is already in place. It does not say the equation puts it there.
2. **The equation has no solution where D is above a0.** Starts B and D begin there. The cap then sets how hard the charge is thrown out, so those cells test the cap as well as the equation.
3. The plain fit sits on the line of STRAINED. By the page's rule a turn there makes the word FRAGILE.
4. The settling line is strict on the outermost radius. Alpha 1 from A and C is on the law within 0.012 dex at seven of eight radii.
5. Left out: ordinary matter 1e9 and 1e11, alpha 0, 0.1 and 10, alt for part 3, other alphas for part 3. One random start per cell, except one check. The free-end comparison has two runs.
6. A programming fault was found and mended on the way: shells packed at one place gave a not-a-number (canonical, alpha 3, B). I rewrote the density there with a floor and ran canonical alpha 3 A, B, D again; A and D did not change. The first, broken B row is still in `parts/shells.jsonl`; the later row counts.

Programs: `ho_shell.c`, `ho_shell.py`, `ho_swing.py`, `ho_run.py`, `ho_search.py`. Numbers: `parts/`.

## 6. Added after I opened the main lane's pages (not blind; sections 1 to 5 are unchanged, so the page's own hash in `parts/numbers_fixed.sha256` fits only the text above this line)

| line of agreement | result |
|---|---|
| same cells settle in at least 10 of 12 | 12 of 12 on canonical and 12 of 12 on alt, **but start D is not the same start in the two programs** (below). On A, B, C alone: 9 of 9 on each footing |
| drift within 5 km/s | 26.8 against 27.6 at alpha 1, canonical: agrees. Whole halo free: 30.5 against 30.7 |

For A, B and C the numbers at the eight radii differ by at most 0.04 dex.

**Start D has two readings.** The page says "at the law's radii with twice the charge". The main lane put the doubled charge at the resting radii of the doubled charge. That halo is at rest in size, only hot. I kept the shells where the single charge rests and doubled each one, so the halo is overfull. In mine the field is above a0 inside about 6 kpc for 2e10. My late runs (`ho_shell_after.py`, `parts/after.jsonl`; E is the main lane's reading):

| ordinary matter 2e10 | canonical | alt |
|---|---|---|
| main lane's reading, alpha 1 | no | not run |
| main lane's reading, alpha 3 | no, by a hair (-0.103 at the outermost radius; main lane -0.110) | yes, by a hair (-0.095; main lane -0.103, no) |
| main lane's reading, alpha 10 | yes | not run |
| my reading, alpha 10 | no (-1.29) | no (-1.30) |

With my reading at alpha 10 the galaxies of 1e9 and 1e11 miss too, on both footings, by 1.2 to 1.5 dex at the outermost radius: nearly all the held charge is thrown out. So the best alpha settles 6 of 12 in place of 9, the lowest count that still reads IT SETTLES IN PART. For those three cells I ran D only; that A and C settle for the other two galaxies is the main lane's number.

**What this says.** The word does not change, but it stands on its lowest line under my reading. A halo that is squeezed or overfull so that its field passes a0 in the middle is outside the equation, and the program then throws the charge out. More friction does not help. The section 5 remark that D begins above a0 holds for my reading only.
