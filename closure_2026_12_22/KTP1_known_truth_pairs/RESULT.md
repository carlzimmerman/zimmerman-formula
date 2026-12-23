# KTP1 result: FLOOR STANDS on both footings. A sky in which the slow fall is really planted looks as MGP1 and WGH1 said it would

2026-12-22. Criteria: `FROZEN_CRITERIA.md` (844209eae6; ed2a8e2656 before the push, the name the other files use), committed alone. Four amendments, each committed alone before the runs it names; the last one (A4) was **not blind**. Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## In plain words

Lone pairs of galaxies in DESI move as fast as ordinary halos say. A soft clock, the price of one way out for form B, would make them fall slowly. MGP1 and WGH1 ruled out clocks up to a stiffness of 2 per Mpc with that. But their forecast treated each pair as if it were alone in the universe, and their own test of the method used that same forecast. So nobody had checked the forecast itself.

This lane did. It put the slow fall into all 257,879 simulated galaxies at once, let them move together for 3.8 billion years, and looked at the outcome with MGP1's own selection.

- **The forecast was good enough.** Pairs slow down by about as much as the lone-pair replay said: less in the nearest ring, more in the two middle ones.
- **The real pairs still do not show it.** Clocks of stiffness 0 to 2 per Mpc stay ruled out on both footings.
- **A planted slow fall comes back.** In 200 made-up samples per planted world, the true stiffness was never ruled out by the rule that gives the word (weakest row), and in at most 4 per cent by the main row alone.
- **A second program, written blind from the criteria, gives the same word.**
- **It is narrow at 2, and it hangs on two outside things:** the lensing weight of the pairs, and (added 2026-12-23) how fast the galaxies move whose halo the simulation lost.

| Weakest voting row (line 5 = ruled out) | Canonical | Blind | Alt | Blind |
|---|---|---|---|---|
| **Word** | **FLOOR STANDS** | FLOOR STANDS | **FLOOR STANDS** | FLOOR STANDS |
| mu_K 0 | 6.33 | 6.20 | 6.44 | 6.44 |
| Window (0.95 / 0.76) | 6.20 | 6.28 | 6.28 | 6.56 |
| 2 | **5.54** | 5.66 | **5.73** | 5.72 |
| 3.5 (no vote, main world only) | 4.98 strained | 4.96 | 4.91 strained | 4.87 |

Not [FRAGILE] by the frozen marks: no draw of the kicks and no comparison with the exact return crosses 5. **Narrow at 2** all the same.
The score is a chi-square of four numbers, not a count of standard errors: 5 is about 4.1 standard errors, 5.54 about 4.6, 6.33 about 5.5. MGP1 and WGH1 called the scores standard errors; that was too strong.

## Added 2026-12-23: the word leans on galaxies whose halo the simulation lost

**The frozen word is not withdrawn, but quote it with this beside it.** Lanes OPR12 and LHL1 found a fault in the simulated sky that this lane, MGP1 and WGH1 all compare with. In 35, 14, 5 and 3 per cent of the pairs, near to far, one galaxy has lost its halo in the simulation, and its speed comes from a recipe: about half of its neighbours' speed. This lane did not see it. Here is this lane's own grade again with that mended (`ktp1_mended.py/.out`; after the fact, no vote, one program, no world moved again).

Weakest row at mu_K 2, the number that decides (line 5), canonical / alt:

| Simulated sky | WGH1's weight, as frozen | Both skies' weight, 0.878 +- 0.111 (WGH2) |
|---|---|---|
| As it is | 5.54 / 5.73 | 5.87 / 6.06 |
| Lost galaxies as fast as a gas simulation has them | 4.52, 4.75 / 4.65, 4.90 | **4.81, 5.05 / 4.95, 5.21** |
| As slow as DESI's faint companions suggest | 5.28, 5.21 / 5.45, 5.44 | 5.61, 5.52 / 5.78, 5.75 |
| Pairs with a lost galaxy left out, also of the planted skies | 3.83 / 3.74 | 4.08 / 3.99 |

Two numbers for one footing: P as planted, then P changed as LHL1's replay changes it. Other speeds and counts that LHL1 allows give 4.37 to 5.44 (canonical, both weights) and 4.50 to 5.64 (alt); they are all in the output.

- **At 2 per Mpc the floor is then on its line,** and only by the weakest row, R5. The main row stays at 5.75 or more in every sky, and with the gas simulation's speeds every other row reads 5.34 or more.
- **At 0 it stands in every sky** (5.19 or more), so by the frozen rule it is never GONE. At the window it reads 5.11 or more while the pairs are kept; with them left out and WGH1's weight, 4.79 / 4.94.
- **Which sky is right cannot be told today** (LHL1: CANNOT TELL). Leaving the pairs out goes too far, since the real sky does hold such galaxies.
- LHL1 gives 4.5 / 4.7 for the mended sky. It took the change from the replay's main row and set it on this lane's number; the direct count above falls less.
- The new sky of WGH2 weighs lone pairs at 0.883 +- 0.185, the same as WGH1. That makes the floor a little firmer in the sky as it is, and takes weight from the "fresh sky alone" line below.
- Not done: planted worlds that start with mended speeds, and a blind repeat of this count.

## The first grade said the opposite

**The grader first said FLOOR GONE on both footings** (22:18, `ktp1_grade_R4_first.out`). One row did it: R4, where close galaxies merge (4.50 / 4.17 / 4.60 canonical, 4.12 / 4.55 / 4.17 alt). Every other row read 5.54 or more.
The cause was a mistake of mine. The criteria take out a galaxy that is slower than the escape speed of the heavier one. My program counted only the mass inside the galaxy's place, which gives half the true speed or less.
- The blind program had the right escape speed, from the criteria alone.
- The attack reader named the line before the grade was printed.
- **The mend (A4) was made after the word had been seen.** With it R4 reads 6.76 / 6.41 / 6.34 and 6.51 / 6.99 / 6.50. The mended rule takes 35,687 galaxies out of the sky without slow fall, the blind program 35,645, the wrong one 12,595.
- The attack reader also tried the low threshold with the pull a galaxy really feels under slow fall: 6.84 and 6.86 at mu_K 0. So the word does not hang on where the threshold lies, but on treating it consistently.

## The slow fall in the planted sky

P = speed with slow fall over speed without, rings 50-100-200-350-500 kpc.

| | This lane | Blind | MGP1's replay |
|---|---|---|---|
| Canonical, 0 | .69 .59 .68 .89 | .68 .59 .70 .87 | .57 .62 .73 .86 |
| Canonical, 0.95 | .65 .60 .65 .75 | .65 .59 .65 .75 | .59 .64 .73 .85 |
| Canonical, 2 | .71 .60 .65 .74 | .72 .60 .66 .74 | .64 .68 .78 .85 |
| Alt, 0 | .67 .59 .66 .89 | .67 .58 .68 .88 | .56 .61 .73 .87 |
| Alt, 0.76 | .66 .55 .65 .78 | .64 .56 .67 .77 | .57 .62 .74 .85 |
| Alt, 2 | .72 .59 .64 .73 | .69 .60 .65 .73 | .63 .68 .77 .85 |

Scatter between kicks 0.002 to 0.016. The two programs agree within 0.026 in the main worlds. Of 18 other rows at 0 and 2 (`ktp1_compare.out`), R4 at mu_K 0 misses the agreed 0.05 by a hair in the widest ring (0.050 and 0.052; the blind row has one kick). It reads above 6 in both.

All voting rows at mu_K 2, canonical: main 6.46, z < 0.10 5.97, third galaxy 6.34, narrower speeds 6.19, DESI redshifts only 6.05, R1 6.18, R2 6.61, R3 6.81, R4 6.34, **R5 5.54**. Alt: the same order, R5 5.73. The 10 km/s kick votes by A1 and reads 6.51 and 6.65. The weakest row, R5, lets the slow fall run forward from redshift 0.19 only.

## Does the method find what was planted?

200 made-up samples per world, scored with MGP1's published forecast.

| World | The truth reads (median) | Ruled out, main row | Ruled out, weakest row (gives the word) | 3 or more, main / weakest |
|---|---|---|---|---|
| Canonical 0 | 2.2 | 0 | 0 | 15 / 9 per cent |
| Canonical 0.95 | 2.4 | 0 | 0 | 27 / 18 |
| Canonical 2 | 3.0 | 2 of 200 | 0 | 48 / 7 |
| Alt 0 | 2.4 | 1 of 200 | 0 | 20 / 16 |
| Alt 0.76 | 2.5 | 0 | 0 | 23 / 8 |
| Alt 2 | 3.3 | **8 of 200** | 0 | 57 / 11 |

The line for UNSAFE is 5 per cent: **safe, also by the main row alone** (4 per cent at worst). The blind program finds 3 per cent at worst. At the line of 3 the main row misleads in up to half of the samples: "strained" from the replay alone means little.
Without slow fall, mu_K 2 reads 5 or more in 15 (canonical) and 20 (alt) of 100 samples with the published forecast, in 76 and 84 with this lane's P.

## Where it can still be wrong

1. **The weight decides.** WGH1's weight of all pairs is 0.876 +- 0.127.

| Weight | Canonical 0 / 0.95 / 2 | Alt 0 / 0.76 / 2 | Word |
|---|---|---|---|
| All pairs | 6.33 / 6.20 / 5.54 | 6.44 / 6.28 / 5.73 | stands |
| Old sky, 0.73 +- 0.15 | 6.08 / 5.81 / 5.37 | 6.17 / 5.96 / 5.54 | stands |
| Only the near pairs, 0.93 +- 0.22 | 5.01 / 4.56 / 4.34 | 5.03 / 4.90 / 4.40 | lowered to 0, on the line |
| Fresh sky, 1.20 +- 0.23 | 4.66 / 4.17 / 3.93 | 4.68 / 4.55 / 4.00 | **gone** |

   Old and fresh sky differ by 1.7 errors. Using all pairs assumes that the simulation's halos are off by the same factor near and far; the three distance groups agree. At mu_K 2 the word turns if the weight is above 1.08 (canonical) or 1.14 (alt). **More sky with lensing is what could still open this floor.**
2. **It rests on satellites.** In the simulated sky 96, 85, 62 and 27 per cent of the pairs, near to far, hold a galaxy that sits inside another's halo. Those slow down strongly; pairs of two centrals hardly do beyond 100 kpc (P 1.00, .89, 1.05 at mu_K 0). With no satellites at all the floor would be gone (about 4.0); with half the odds it stands. DESI's group finder gives the real pairs the same share, but that test is weak.
3. **Merged pairs are missing.** Under slow fall some pairs that merged before redshift 0.19 would still be there. The blind program's row for it, without a vote, reads 4.97 (canonical) and 5.14 (alt) at mu_K 2, and 6.82 at 0 (canonical).
4. **The number of close pairs leans the other way.** The attack reader finds 0.69, 0.79 and 0.95 of the simulated number in the real sky; slow-fall worlds give about 0.68, 0.61, 0.80. It cannot vote, because the merging rule moves these numbers more than the slow fall does. But nobody should write that everything about these pairs speaks against a slow fall.
5. **A universe grown with a soft clock from the start is not made here.** Halos and smooth matter are those of the simulation.
6. The error of P from the finite box, counted once, takes R5 at mu_K 2 to 5.50 / 5.60. The blind report's 4.97 / 5.03 counts it twice (`ATTACK.md`, 3).

## Checks

All on the final programs: (a) 99 of 100 lone pairs agree with MGP1's replay within 0.5 per cent; (b) 100.0 per cent of the mock pairs return; (c) half the step moves P by 0.008 at most (0.02 allowed); (d) mu_K 1000 gives P 0.992 to 1.006; (e) simulated speeds 178 182 178 175 km/s against MGP1's 182 186 176 171. Slow fall turned round: P 1.28 to 1.62, as it must.

**Withdrawn:** A1 and A2 say that small galaxies forget their start under any disturbance and heat up. That was my time step, too long for close pairs (A3). With short steps a kicked sky and an untouched one give the same speeds (178 186 177 175 against 178 182 178 175 km/s).

**Not run:** mu_K 6.3, reach 8 Mpc (R6), rows R1 to R5 at 3.5, the method test at 3.5.

## What follows

- **For OPR5 and CLF5:** they may lean on the pairs' floor of 2 per Mpc, with "narrow at 2", "hangs on the lensing weight" and (added 2026-12-23) "on its line if the lost galaxies are as fast as a gas simulation says" beside it. The planted answer comes back, so CLF5 inherits no fault from the forecast.
- **For part A1 of CLR1_closing_rule:** FLOOR STANDS. Alone it shuts nothing.
- **For form B:** this way out stays closed as far as these pairs reach. No evidence for or against anything stiffer than 2.

## What was expected

Written before the first run: P nearer to 1 than the replay in the two inner rings (0.65): true in the nearest, false in the second. FLOOR STANDS 0.4, LOWERED 0.35, GONE 0.2.

Files: `ktp1_move2.c`, `ktp1_lib.py`, `ktp1_run.py`, `ktp1_grade.py` (`ktp1_checks.out`, `ktp1_grade.out/.json`), `ktp1_check.py`, `ktp1_central.py`, `ktp1_compare.py`, `ktp1_mended.py`; `blind/REPORT.md`; `ATTACK.md`. The first mover `ktp1_move.c` and its checks are kept for the record.

KTP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
