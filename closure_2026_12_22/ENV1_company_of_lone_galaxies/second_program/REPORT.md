**A_in STANDS [FRAGILE], A_out STANDS [FRAGILE].** Around real lone galaxies stands about as much company as in the simulation: A_in = 1.02 +- 0.04 (0.3 to 1 Mpc), A_out = 1.03 +- 0.08 (1 to 3 Mpc). A_in says less than it seems to, see "Biggest doubt".

ENV1, blind second program, 2026-12-22. Written from `FROZEN_CRITERIA.md` sections 3 to 7; the first program, its commits and `brc4_surround.out` were not read. Programs and controls committed first (15a6f5d073), real counts after. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. No footing enters these counts.

## Values

| | A_in | A_out |
|---|---|---|
| **main, floor 10.0**, z 0.05 to 0.111, lenses 8,960 / 10,761 / 3,930 | **1.019 +- 0.042 STANDS** | **1.034 +- 0.081 STANDS** |
| by lens bin 10-10.5 / 10.5-11 / 11-11.5 | 1.05 +- 0.04, 1.08 +- 0.06, 0.69 +- 0.10 | 1.09 +- 0.13, 1.03 +- 0.09, 1.00 +- 0.09 |
| other floor 10.4, z to 0.167, lenses 10,634 / 30,325 / 12,091 | 1.026 +- 0.028 STANDS | 0.987 +- 0.065 STANDS |
| by lens bin | 1.14 +- 0.06, 1.04 +- 0.03, 0.33 +- 0.08 | 1.08 +- 0.12, 0.98 +- 0.08, 0.96 +- 0.06 |

Ring by ring, floor 10.0 (edges 0.3, 0.5, 0.7, 1, 1.4, 2, 3, 4, 5 Mpc): 0.92, 1.01, 1.07, 1.06, 1.04, 1.02, 1.03, 1.04, each +- 0.04 to 0.10. Satellites among the simulated lone lenses: 2.0, 2.6, 3.4 per cent.

## FRAGILE rows (floor 10.0 / floor 10.4)

| row | A_in | A_out |
|---|---|---|
| window 2000 km/s | 0.96 +- 0.06 / 0.98 +- 0.05 | **1.04 +- 0.12 CANNOT TELL** / 1.00 +- 0.09 |
| plain counts | 0.98 +- 0.03 / 0.97 +- 0.03 | 1.04 +- 0.06 / 1.01 +- 0.05 |
| box masses +0.05 dex | 0.84 +- 0.04 / 0.83 +- 0.02 | 0.90 +- 0.07 / 0.87 +- 0.06 |
| box masses -0.05 dex | 1.06 +- 0.04 / 1.16 +- 0.03 | 1.17 +- 0.09 / 1.14 +- 0.07 |
| no thinning, weights on the sky | 1.04 +- 0.04 / 1.04 +- 0.03 | 1.12 +- 0.09 / 1.06 +- 0.07 |
| lenses with DESI redshifts only | 0.98 +- 0.04 / 1.01 +- 0.03 | 1.02 +- 0.08 / 0.96 +- 0.06 |
| sky north | 1.06 +- 0.05 / 1.04 +- 0.03 | 1.06 +- 0.09 / 1.01 +- 0.07 |
| sky south (16 per cent of the targets) | **0.74 +- 0.06 LESS COMPANY** / 0.92 +- 0.05 | 0.84 +- 0.07 / 0.86 +- 0.06 |
| lines of sight x, y, z | 1.02, 1.01, 1.02 / 1.03, 1.03, 1.04 | 1.03, 1.02, 1.05 / 0.99, 0.99, 1.01 |
| box velocities left out | 1.02 +- 0.04 / 1.03 +- 0.03 | 1.15 +- 0.09 / 1.10 +- 0.07 |

Cells not in bold give STANDS. One row turns each word at floor 10.0, none at floor 10.4. The A_out row fails by its error, not its value.

## Controls
Eight mock surveys cut from the box: tiled light cone, DESI's footprint and flux limit, redshift misses as crowded as DESI's, missed targets given a neighbour's redshift. Means:

| | floor 10.0 A_in, A_out | floor 10.4 A_in, A_out |
|---|---|---|
| 1, should be 1 | 0.970 +- 0.004, 0.991 +- 0.012 **PASS** | 0.961 +- 0.004, 0.948 +- 0.005 **FAIL by 0.002** |
| 2, half the excess, should be 0.5 | 0.494, 0.493 **PASS** | 0.489, 0.472 **PASS** |
| 3, random places, should be 0 | 0.002 +- 0.015, 0.002 +- 0.008 **PASS** | -0.026 +- 0.013, 0.009 +- 0.002: inside 2 errors of one survey (0.029, 0.012), **outside** 2 errors of the mean of eight |
| 5, Mpc/h read as Mpc | 0.466, 0.828, caught, exit 1 | 0.462, 0.781, caught |

- Control 3 on the real sky, even places against the program's random places, weighted: floor 10.0 -0.038 +- 0.030 inside, -0.007 +- 0.013 outside; floor 10.4 -0.016 +- 0.036, 0.003 +- 0.014. In plain counts inside at floor 10.0 it is -0.037 +- 0.011, 3.3 errors.
- Control 4, all galaxies, no loneliness rule: floor 10.0 A_in 0.87 +- 0.07, A_out 1.02 +- 0.08; floor 10.4 0.80 +- 0.05, 0.98 +- 0.06. Inside 0.8 to 1.25 (the 0.80 is 0.803), so no division is asked for. The mocks themselves give 0.89, 0.94 and 0.87, 0.93 here, because DESI misses more of the true neighbours than of all targets; against them the sky reads 0.98, 1.09 and 0.93, 1.06. Main divided by control 4, for the record: 1.17, 1.01 and 1.28, 1.01.
- Between mocks A scatters by 0.01 (in) and 0.035 (out), less than half of the errors quoted. All mocks come from one box, so this is a lower bound.

## Choices I made
1. **Main floor 10.0**, fixed before the real counts. A lens is used only where galaxies of half its mass are complete too, or the rule could not be checked.
2. **The box is seen at the lenses' own redshift** (radii, window), clustering held fixed in comoving size. Left at 0.186, control 1 gives A_in 0.79: at z 0.09 the same surroundings are simply more spread out.
3. **One Hubble constant (70) for radii and volumes on both sides.** With 67.8 for the box, as section 3 says, control 1 gives A_in 0.940 and fails by 0.01 (`b_controls_first_form.out`).
   **2 and 3 depart from the letter of section 3.** By the letter: A_in 0.815 +- 0.036, A_out 1.004 +- 0.087 (floor 10.4: 0.869, 0.959). The words are the same, but A_in is then close to the line. If the first program follows the letter, this is where we differ.
4. The completeness clause is copied in the box: a missed neighbour carries the lens's redshift with a chance of 0.37 to 0.23, falling with distance (`b_clause.npy`, read off the mocks). Without it A_out is 0.99.
5. "Measured" means flag 0 or -1, also in the clause (LIP1 counted flag 0 only). Unmeasured galaxies still veto. LIP1's cuts on satellites and brightness are not used.
6. Random places are measured galaxies of any kind at redshifts at least 0.02 away, ten per lens. Survey edges from far targets. Flag -1 masses moved with MSS1's published coefficients.
7. Halo weight: mean halo mass of all box galaxies of that star mass, satellites with their own. Box lenses take the sky's spread of masses inside each bin. A = ratio of the sums over the rings of a range; joining weights from the errors, fixed for all draws.
8. 80 patches, 27 cells, 300 draws.

Choices 2, 3, 4, the random places and a repair of control 2 (moved galaxies first crowded round the random places: 0.557) came **after** a control had failed or a mock had shown the fault, and **before** any real count.

## Biggest doubt
**A_in as frozen mostly measures the rule, not the company.** The rule forbids every neighbour above half the lens's mass, so inside 1 Mpc the excess over random places is negative in the two lighter bins, which carry 89 per cent of the weight. There A = 1.05 means slightly LESS matter than in the box, not more. In the one bin where the excess is positive, 11 to 11.5, the sky has less: 0.69 +- 0.10 (floor 10.4: 0.33 +- 0.08, a small difference of large numbers).

Counting only neighbours that the rule allows, against random galaxies of the same kind (own row, no word asked): A_in 0.96 +- 0.05 at floor 10.0 (mocks 0.94) and 0.87 +- 0.03 at floor 10.4 (no valid mock value), and closest in, 0.3 to 0.5 Mpc, 0.88 +- 0.05 and 0.78 +- 0.04. So **real lone galaxies may have somewhat fewer small companions close in, by up to about 20 per cent, and the joined A_in hides it.** Missed redshifts explain part of that: the mocks read low here too. Beyond 1 Mpc this row gives 1.05 +- 0.07 and 0.99 +- 0.05, and the problem does not arise.

For section 8: multiply A_in into a surrounding term only with its sign in mind.

Smaller doubts: the box's star masses matter most (0.05 dex moves A by 0.05 to 0.20); the south is low in every cell, and small; the clause's chances rest on my mocks.

## Not done
Section 8. No check of the mock surveys against DESI beyond the number of targets (10 per cent too many), share measured and median redshift. The allowed-neighbour row has no mock value at floor 10.4 (a division by zero, repaired later, not rerun).

## Files
`b_lib.py`, `b_rows.py` (code), `b_prep.py`, `b_mock.py SEED`, `b_controls.py` (clause; SEED FLOOR; two SEED FLOOR; join; mutate; desi3), `b_real.py FLOOR`, and their outputs. Mock catalogues are not in git (`cache/`).

Termination line: ENV1 blind second program; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
