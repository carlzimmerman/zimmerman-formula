# ENV2: the two programs agree. The gate's "isolated" lenses are mostly not alone; whether that changes their light bending CANNOT be told

2026-12-22. Main program: `RESULT.md`. Second program, written blind from `FROZEN_CRITERIA.md` (72185a4c23): `second_program/REPORT.md`. Information only: adopts nothing, moves no gate word; the gate, its data and its masses are untouched. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

**Words, both programs: CANNOT TELL in all three ranges** (middle one FRAGILE).

| | main | second |
|---|---|---|
| lenses with a forbidden neighbour seen | 0.850 +- 0.002 | 0.851 +- 0.002 |
| any galaxy of like mass and redshift | 0.871 | 0.871 |
| R, none seen over all, 0.05 to 0.4 Mpc | 0.58 +- 0.31 | 0.97 +- 0.23 |
| R, 0.4 to 1.1 Mpc | 0.97 +- 0.41 | 0.22 +- 0.46 |
| R, 1.1 to 2.6 Mpc | no usable ratio | no usable ratio |
| light bending beyond 1.1 Mpc: lenses with a DESI redshift, those without | 0.03 +- 0.09, 1.94 +- 0.13 Msun/pc^2 | 0.20 +- 0.10, 2.34 +- 0.16 of the whole list's |

Section 6 (main program only, so it carries no agreed word): form B NO POWER; law alone, counted lumps and the larger of the two CANNOT TELL.

## Not new: this repeats work of 3 and 4 December
The criteria of this lane say that nobody had tested whether the lists are truly isolated. **That is wrong; the lead missed it.**
- **KSI1** (`../../closure_2026_12_03/KSI1_kids_spectroscopic_isolation/RESULT.md`) had already found, with DESI redshifts, that 81 per cent of the matched central lenses have such a neighbour (within 1000 km/s), and that the gap at 0.5 to 1.1 Mpc is not there in the lenses DESI measured. Its own correction says that a long tube is several times larger than the published 3 Mpc sphere, so the share is no measure of how often the published rule fails. The same holds here.
- **CFG519** had found 22 per cent satellites among these lenses with GAMA's groups; this lane's simulation has 24 per cent.
- **KIL1**, a published note (10.5281/zenodo.24848133), sums these up and quotes the makers of the lens list, who warn of it themselves.

What this lane adds:
1. The count on all of DESI's tracers, two to three times as many lenses, by three separate programs, with the chance share beside it.
2. **Where KSI1's missing gap went.** KSI1 left footprint, brightness and redshift open. In the same field and at like distances, the lenses DESI did NOT measure carry nearly all of the light bending beyond 1.1 Mpc. It is a matter of which lenses DESI could reach. Brightness and crowding on the sky explain part of it, not all.
3. The split by company with real distances, which cannot tell.

## A third count, by the lead (`env2_lead_count.py`, own code)
The gate's own published list, 57,620 lenses with a DESI redshift:

| share with a neighbour above a tenth of the lens's mass | gate lenses | any galaxy | same place, redshift of another lens |
|---|---|---|---|
| **3 Mpc, 500 km/s (the frozen cut)** | **0.81** | 0.90 | 0.40 |
| 3 Mpc, 200 km/s | 0.70 | 0.82 | 0.22 |
| 1 Mpc, 500 km/s | 0.43 | 0.60 | 0.09 |
| 0.5 Mpc, 500 km/s | 0.25 | 0.39 | 0.03 |
| 1 Mpc, 500 km/s, and heavier than the lens | 0.31 | 0.43 | 0.05 |

- For this list the second program has 0.811, the main one 0.845. The first try gave 0.73, because it left out masked galaxies and those without one of the two mass estimates. Those are real neighbours; with them it is 0.81.
- **How to read it.** The frozen cut is a tube about 7 Mpc deep each way. In 40 of 100 cases an unrelated galaxy would fall in it. So 85 per cent is right as a count under the rule, but it does not mean that 85 per cent sit in groups.
- **The label does something, not enough.** Close in it lowers the share from 0.60 to 0.43. That is far from isolation, and 3 in 10 lenses have a HEAVIER galaxy within 1 Mpc.
- In the simulation 96 of 100 ordinary galaxies have such a neighbour inside a true sphere of 3 Mpc. Being alone by this rule is very rare. No survey list of this size can consist of such galaxies.

## What it means
1. **The gate's lenses must be modelled with their surroundings** (known since KSY1 and KIL1). A model of a lone lens is a model of the wrong thing. The gate's form B model already counts neighbours, and NWT31R and BRC4 put simulated ones in; still nothing passes.
2. **No theory is rescued.** Neither program can say whether the company makes the miss.
3. **The far light bending depends strongly on where a lens sits in the sky.** Lenses that DESI skipped carry nearly all of it. The mean of the list is a small number between large ones of both signs (the second program finds -2.7 to +5.0 from the emptiest fifth to the fullest). A model has to match how the list was picked, or the comparison beyond 1 Mpc says little.
4. **Do not use "lenses with a DESI redshift" as a stand-in for the list.** They are a different sample.
5. Whether the gate should keep this list is Carl's decision. This lane only reports.

## Checks by the lead
- Main program: the count, the split, both grades and MUTATE run again from a clean copy, starting from its stored shear sums: identical. The shear sums themselves were not made again.
- Second program: read, commits checked, not run again.
- No private strings, nothing outside the lane folder.

Termination line: ENV2 comparison; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
