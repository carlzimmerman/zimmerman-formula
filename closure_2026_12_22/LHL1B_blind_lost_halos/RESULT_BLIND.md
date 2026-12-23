# LHL1B, blind second program: how fast do the simulation's lost galaxies really move?

2026-12-23. Written blind from LHL1's frozen criteria; no other file of that lane was opened. My choices were written in `PLAN.md` before any speed was printed. Information only. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## Answer

**CANNOT TELL, on both footings.** Simba and the DESI sky give different t: +1.51 against -0.13, 3.7 joint errors apart, where the line is 2. Inside Simba, class P and class A also differ, by 2.7 errors.

t = 0 is the recipe's speed. t = 1 is as fast as the other satellites at the same place.

| t, with its error | q main | q = 1 | q half |
|---|---|---|---|
| Source S, class P (main class: its error is below 0.35) | **+1.51 +- 0.29** | +1.40 +- 0.19 | +1.81 +- 0.54 |
| Source S, class A | **+0.64 +- 0.15** | +0.76 +- 0.10 | +0.55 +- 0.26 |
| Source C, DESI's faint companions | **-0.13 (-0.43 to +0.24)** | +0.25 (-0.03 to +0.58) | -0.90 (-1.46 to -0.34) |

Class A against C with q main is 2.1 errors, so taking A as the main class would give the same word.

What the sources saw:
- **Simba, speed over the pull's circular speed, inner to outer bin.** Class P 0.89 0.82 0.72 0.66 (68, 72, 170, 202 satellites). Class A 0.89 0.79 0.72 0.66 (246, 373, 696, 924).
- **UM's satellites that kept their halo.** Class P 0.78 0.73 0.65 0.65. Class A 0.89 0.78 0.69 0.64.
- **UM's lost ones.** Class P 0.44 0.39 0.36 0.37. Class A 0.50 0.44 0.40 0.37.
- **DESI.** ln speed at 50 to 120 kpc less ln speed at 200 to 400 kpc is +0.052 +- 0.016. With the shape term (+0.024 +- 0.030) taken off it is +0.028. UM with q main gives +0.044 at t = 0, +0.104 at 0.8 and +0.123 at 1.2.

## Checks

| check | result |
|---|---|
| Radii of Simba | comoving kpc; mass and radius agree to 1e-4 at 200, 500 and 2500 once multiplied by 0.8389 |
| (a) OPR12's stored scores within 0.1 | **as it is: PASS (0.06). Raised speeds: FAIL (0.35). Left out: FAIL (0.51)** |
| (b) planted t = 0.60 | PASS in all six cases. Back come 0.61, 0.60, 0.62 (P: q main, 1, half) and 0.57, 0.58, 0.55 (A). The rooms' scatter is the larger error every time and is the one used |
| (c) outer bin, Simba over UM | PASS: P 1.03 +- 0.03, A 1.06 +- 0.01. A passes only through the 7 per cent line; it is 4 errors off |
| (d) numbers per volume, Simba over UM, inner to outer bin | P: all lost ones kept 0.59 0.54 0.88 0.91, q main 0.80 0.58 0.89 0.91, none kept 1.33 0.85 1.06 0.99. A: 0.62 0.63 0.73 0.74, 0.82 0.68 0.74 0.74, 1.46 1.01 0.92 0.83 |
| (d) first bin left out | t = +1.95 for P, +0.79 for A (q main). No vote |
| (e) wrong twin | caught: misses by up to 1.55 |

**Why (a) fails.** The two skies themselves are the same to the last digit, and so are the moved pairs. Only the random lines of sight differ: OPR12 re-orders its list of pairs, so the same seed gives other directions. With its own directions the stored left-out scores come back exactly (`lhl1b_whyfail.out`). I tested this for the left-out sky only; for raised speeds I assume the same cause. By the letter the check has failed. What it shows is that these scores carry a noise of up to 0.5 from the choice of directions alone.

## Scores

W1: below 3 OPEN AGAIN, 3 to 5 ONLY STRAINED. W2: from 5 FLOOR STANDS, below it FLOOR LOWERED.

| row | t | W1 canonical | W1 alt | W2 canonical | W2 alt |
|---|---|---|---|---|---|
| **best t (class P)** | 1.51 | 1.62 OPEN | 2.49 OPEN | 4.56 LOWERED | 4.72 LOWERED |
| t less its error | 1.22 | 1.84 OPEN | 2.73 OPEN | 4.66 LOWERED | 4.81 LOWERED |
| t plus its error | 1.80 | 1.34 OPEN | 2.28 OPEN | 4.49 LOWERED | 4.65 LOWERED |
| q = 1, own t | 1.40 | 2.10 OPEN | 2.92 OPEN | 4.77 LOWERED | 4.93 LOWERED |
| q half, own t | 1.81 | 1.06 OPEN | 2.10 OPEN | 4.34 LOWERED | 4.50 LOWERED |
| t of the other class (A) | 0.64 | 2.24 OPEN | 3.03 STRAINED | 4.92 LOWERED | 5.08 STANDS |
| t of source C | -0.13 | 3.00 STRAINED | 3.64 STRAINED | 5.39 STANDS | 5.58 STANDS |

**Word per footing: canonical CANNOT TELL, alt CANNOT TELL.** Without that line both would be HANGS ON THE LOST GALAXIES. On canonical only source C turns the words, and its W1 sits on the line (3.00). On alt class A turns them too, by 0.03 and 0.08, less than the noise of the directions.

Beside, no vote:

| | best t | t of class A | t of source C |
|---|---|---|---|
| W1 with standing clusters, canonical / alt | 4.47 / 4.82 | 4.72 / 5.08 | 5.13 / 5.46 |
| OPR11's threshold clock, canonical / alt | 1.22 / 0.68 | 1.81 / 0.79 | 2.24 / 1.99 |

The threshold clock stays OPEN in every row (here at y0 0.10 and 0.13 only). Stiffness 0 and 3.5 were not run, for time.

## Weakest points

1. **t above 1 in class P is not about lost galaxies.** It asks the lost ones to move faster than their neighbours. The reason is that UM's own surviving satellites of nearly equal partners are slower than Simba's (0.78 against 0.89 in the first bin, 0.65 against 0.72 in the third). The fit has only one knob, so it puts the whole difference on the lost ones. I would not quote 1.5 as a speed. Class A, where the surviving satellites agree in the first bin, gives 0.64.
2. **A common offset.** Simba is 5 to 7 per cent faster than UM in nearly every bin, also where few galaxies are lost. The fit uses up the whole 5 per cent allowance (factor 1.05 to 1.07). With the factor held at 1, t is 1.93 (P) and 1.12 (A); with it free, 1.38 and 0.60.
3. **Source C has little grip.** From t = 0 to t = 1.2 its number moves by 0.08, and its error is 0.036, mostly the assumed 0.03 for shape. Without the shape term t is +0.10. q and t trade against each other: +0.25 at q = 1 and -0.90 at q half. It was not given a known-truth test. It also looks at faint companions, not at pairs of equals.
4. **q is borrowed.** It was measured round hosts below log star mass 11.2, and I used it for every host. The lost galaxies of class P sit in halos near 10^13.4, where WFI15 prints about 0.2.
5. **Class P has 68 and 72 satellites in the two bins that matter,** from one box. Its t in hosts above and below 11.2 agrees (1.63 and 1.40).
6. **Simba is not the truth.** Its finder may miss galaxies near centres. It has 0.54 to 0.59 of UM's number in the two inner bins of class P.

## Faults I see in the rules

- The rules let t run to 2 but do not say what t above 1 means. A second number for the surviving satellites' speed would have been needed.
- "If P and A then differ by more than two errors": it is unclear whether this holds also when P is the main class. Here it makes no difference.
- The line of 0.1 in check (a) is tighter than the scores' own noise from the random directions. Words within about 0.3 of a line should not be read as different.
- The 7 per cent in check (c) lets a 4-error offset pass.
- C is not independent of q, although it is used as a check on t alone.

## My departures

- The plan's t grid for the scores starts at 0. Source C's -0.13 (and three rows without vote) are read a little outside it.
- For W1 only stiffness 3.5 and 5 were run. At 6.3, 8 and 10 the light alone gives 2.99, 3.83, 4.23 (canonical) and 3.64, 3.52, 4.17 (alt), and OPR12's own total at 6.3 to 10 is 4.2 or more in the sky as it is and 3.7 or more with raised speeds. So they cannot be the least in any voting row.
- Replacing Simba's mean galaxy velocity by that of its lowest-potential particle was tried after the fact and is unusable (one particle's own motion swamps it).

Files: `lhl1b_s.out`, `lhl1b_c.out`, `lhl1b_score.out`, `lhl1b_whyfail.out`; after the fact, no vote: `lhl1b_after.out`, `lhl1b_after2.out`. Programs beside them; big files in `_external_data/lhl1b/`.

Termination line: LHL1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
