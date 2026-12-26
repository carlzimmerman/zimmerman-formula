# HOD1 result: a dark energy whose slow parts pass each other without loss stays partly up. Alt: HOLDS IT UP, FRAGILE, borne out by a blind second program, and every fit is a strained one. Canonical: DOES NOT HOLD

2026-12-25. [Page](FROZEN_CRITERIA.md) 703b348ad8 (alone, before the programs), [addendum A](ADDENDUM_A.md) fda780fcd8 (alone), [departures](DEPARTURES.md), numbers in [`hod1_grade.out`](hod1_grade.out) and [`hod1_compare.out`](hod1_compare.out), every run in [`inputs/runs.txt`](inputs/runs.txt). Blind second program: [HOD1B](../HOD1B_blind_floor/RESULT_BLIND.md). **Adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 FITTED; the floor's number, K, q and w_b by hand. Footings canonical / alt, never pooled.

**The question.** In a growing flat galaxy the calm charge lies down on the disc ([FDS1](../../closure_2026_12_24/FDS1_flat_disc_run_forward/RESULT.md)) and the Milky Way speaks against that. What could hold it up without losing the law in round galaxies?

## The words, by the page

| form of the floor | canonical | alt |
|---|---|---|
| **F**, a fixed speed | DOES NOT HOLD | HOLDS IT UP, LOSES THE LAW (small galaxies leave it) |
| **Y**, w_c^2 = lam y | DOES NOT HOLD | **HOLDS IT UP** at 0.1 and 0.2, FRAGILE |
| **S**, w_c = C y / w_b | DOES NOT HOLD | **HOLDS IT UP** at 2, FRAGILE |

Canonical fails at every one of 19 values on the first growth (best chi-square 60.6, worst miss 3.3 errors or more), so the other growths were not run (D6).

## Alt, the four growths

Share: 0 round, 1 flat. Chi-square of one Milky Way with free ordinary matter, 46 numbers; all entries are STRAINED unless marked x (FAILS). The fluid without a floor has 65.5, an ordinary halo 39.4.

| supply, growth | Y 0.1 | Y 0.2 | Y 0.4 | Y 0.8 | S 2 | S 3 | S 4 |
|---|---|---|---|---|---|---|---|
| 20, 1 | 0.92, 61.5 | 0.83, 59.0 | 0.72, 55.5 | 0.64, 53.7 | 0.87, 59.8 | 0.74, 55.8 | 0.71, 55.4 |
| 20, 0.5 | 0.89, 60.8 | 0.79, 57.2 | 0.67, 54.8 | 0.60, 52.7 | 0.78, 57.0 | 0.69, 54.8 | 0.62, 53.5 |
| 60, 1 | 0.89, 61.6 | 0.76, 56.7 | 0.63, 54.7 x | 0.53, 57.3 x | 0.73, 55.6 | 0.60, 54.6 x | 0.57, 55.6 x |
| 60, 0.5 | 0.84, 59.1 | 0.72, 56.3 | 0.59, 52.8 x | 0.53, 55.0 x | 0.61, 53.3 | 0.56, 54.1 x | 0.49, 52.8 x |
| passes | **4** | **4** | 2 | 2 | **4** | 2 | 2 |

Round galaxies stay on the law (1e8 to 1e11 Msun, within 0.06 dex) at all of these values.

**The window is narrow.** With a lower floor the charge lies too flat. With a higher one it holds itself up sideways too, the inward pull goes, and the speed at 20 kpc comes out too low.

## Attempts to break it (alt, supply 20, growth 1)

| row | Y 0.2 | S 2 |
|---|---|---|
| step halved | 59.2 | 59.9 |
| bits doubled | 58.8 | 59.4 |
| grid finer | 58.8 | 59.5 |
| a third of the meetings | 59.9 | 58.9 |
| ordinary matter late | 57.4 | 56.8 |
| below the floor they bounce | 58.8 | 59.8 |
| Monari's speed alone | 59.4 | 59.9 |
| **bulge 0.70 +- 0.1** | **65.1 FAILS** | **66.0 FAILS** |

All others STRAINED. The share moves by no more than 0.03 with step, bits and grid. The light bulge turns the word at every value that holds (Y 0.1 too: 67.6), and an ordinary halo has 38.9 there, so this counts against the floor and not against the data. For Y 0.1 the other rows were not run.

## The blind second program (alt, S 2)

Lines fixed in its [brief](../HOD1B_blind_floor/BRIEF.md): shares within 0.15, strengths within 0.05; it bears out the word if at least 3 of 4 growths fall on the same side.

| supply, growth | first program | second program | |
|---|---|---|---|
| 20, 1 | 0.868, 0.999; 59.8 STRAINED | 0.852, 1.000; 59.7 STRAINED | AGREE |
| 20, 0.5 | 0.775, 1.003; 57.0 STRAINED | 0.767, 1.003; 56.7 STRAINED | AGREE |
| 60, 1 | 0.726, 0.997; 55.6 STRAINED | 0.722, 1.005; 55.9 STRAINED | AGREE |
| 60, 0.5 | 0.610, 0.990; 53.3 STRAINED | 0.629, 0.992; 54.2 **FAILS** | AGREE |

**AGREE in 4 of 4, the same side of the line in 3 of 4: it BEARS OUT the word.** Shares differ by 0.02 at most, pulls by about 1 per cent. The split in the last row is the line itself: the speed at 20 kpc is 2.96 errors too low in the first program and 3.02 in the second, line 3. So S 2 passes in 4 of 4 or in 3 of 4; the page asks for 3. Y was not run by the second program.

## Part A: what the hold must do

- **The room.** A share of 0.3 at full strength is a fit without strain on alt (44.3) and strained on canonical (47.8). Losing 5 to 10 per cent of the pull costs as much as lying a third flat.
- **The force.** To rest at a share of 0.3 the charge needs an upward hold of about half the ordinary matter's own downward pull at the Sun, 1.2 kpc up, and next to none sideways: a random speed of 42 km/s.
- **The bill.** Stirring it to that speed is RULED OUT BY POWER: 346 / 458 times what gravity hands over, 1.8 / 2.4 times all supernovae.
- **Laws that look only at the place** are no way out: six theorems in Lean ([lean](lean/)), the altered one refused. They cover three families of laws (D4), not every law one could write.

## Known answers

All pass on both footings: no floor gives FDS1 back (1.000); the ratio method gives MWF1's 67.4 / 65.5; round matter in the flat program follows the round program within 0.013 dex; a floor above every speed gives FDS1's run without meetings; the uniform gas follows the textbook within 1.6 per cent in the flat program and 0.4 in the round one (14 cases, [`hod1_gas.out`](hod1_gas.out)). **The gas check was recorded only after all runs had been read (D8)**; it changed nothing.

## What it means

- **It is a real effect.** Two programs written apart give the same answer to about 1 per cent, and it does not depend on step, bits or grid.
- **It is a weak one.** The charge still lies 60 to 90 per cent flat, all fits are strained, and a light bulge breaks them where an ordinary halo fits without strain.
- **It holds on one footing only,** in a narrow window of a number put in by hand. Nothing in the theory gives that number.
- Beside [HOD2](../HOD2_a_jelly_run_forward/RESULT.md) (charge that keeps its shape): that one fits better where it works, but its numbers have not settled and it needs the meetings to be frequent.
- One galaxy and round galaxies only. Clusters, satellites and meeting halos have not been tried with a floor.

**Expected beforehand:** S HOLDS IT UP 0.35; Y 0.15; anything on both footings 0.3 (it did not).

Termination line: HOD1; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
