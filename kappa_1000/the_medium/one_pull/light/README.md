# The two-phase clock against the light round lone galaxies (26 December 2026)

**FAILS, on both footings and for both cold shares, in two programs. The light round lone galaxies does fall off, but it stays above zero out to 1 Mpc. The clock says it should drop below zero beyond about 440 kpc, because dark energy's push turns its pull outward there. The clock as written is ruled out by light.**

Lines fixed before any predicted light: [LINE_LIGHT.md](LINE_LIGHT.md). The measured light was known beforehand ([WLS1](../../../../closure_2026_12_23/WLS1_where_light_stops/RESULT.md), used as stored, not measured again). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The numbers

Light over the law's (its extra mass run on to 1 Mpc), 213,405 lone star-forming galaxies, canonical:

| rings, kpc | 45-65 | 65-95 | 95-140 | 140-205 | 205-300 | 300-440 | 440-650 | 650-1,000 |
|---|---|---|---|---|---|---|---|---|
| **measured** | 1.04 +- 0.13 | 1.16 +- 0.12 | 1.02 +- 0.13 | 1.27 +- 0.13 | 0.90 +- 0.16 | 0.63 +- 0.12 | **0.39 +- 0.15** | **0.31 +- 0.13** |
| clock, cold 5.41, program one | 1.00 | 1.00 | 1.02 | 1.05 | 1.08 | 0.55 | **-0.51** | **-0.20** |
| the same, edge put right | 1.00 | 1.00 | 1.02 | 1.06 | 1.13 | 0.68 | **-0.80** | **-1.18** |
| program two | 1.00 | 1.01 | 1.02 | 1.06 | 1.12 | 0.80 | **-0.57** | **-1.08** |
| clock, cold 29, program one | 1.00 | 1.00 | 1.02 | 1.07 | 1.14 | 0.81 | **-0.64** | **-2.14** |
| the same, edge put right | 1.00 | 1.01 | 1.03 | 1.08 | 1.19 | 0.92 | **-0.44** | **-2.07** |
| program two | 1.00 | 1.01 | 1.03 | 1.07 | 1.16 | 0.96 | **-0.21** | **-2.12** |

| | far over near, light 0.40 +- 0.07 | off by | rings, chi-square for 7 | word |
|---|---|---|---|---|
| law to 1 Mpc | 1.00 | -5.8 errors | 37.7 | FAILS |
| ordinary halo, same spin | 0.56 | -1.7 | 6.9 | fits |
| **clock, cold 5.41** (gives the word) | -0.06 | +5.5 | 50.7 | **FAILS**, FRAGILE by the letter |
| the same, edge put right | -0.47 | +9.9 | 138.1 | FAILS, no row changes it |
| program two | -0.33 | +8.4 | 120.3 | FAILS |
| **clock, cold 29** (gives the word) | -0.73 | +12.1 | 204.4 | **FAILS**, no row changes it |
| the same, edge put right | -0.60 | +11.0 | 191.2 | FAILS, no row changes it |
| program two | -0.55 | +10.5 | 193.0 | FAILS |

Alt gives the same words throughout. Lines: 3 errors, or chi-square 21.8.

## What is right and what is wrong in it

- **Inside 300 kpc it is fine.** There the clock gives the law's light, and the light agrees.
- **The push alone starts the fall in about the right place** (the ring at 300 to 440 kpc is met at the smaller share), **but it does not stop at zero.** Between the radius where the push wins and the end of the resting zone the pull is outward. Outward pull bends light the wrong way. Nothing of the kind is seen.
- **Taking the push out does not help:** then the light runs on as the law's does, and that fails too (5.6 errors, chi-square 34.8, the sabotage row).
- The ordinary halo stays better by far. No win for it is claimed beyond what WLS1 already says.

## FRAGILE by the letter, and why I do not lean on it

By the frozen rule the word at the smaller share is FRAGILE: with the resting zone ending 0.8 times as far out it turns into AGREES (chi-square 7.6), and on canonical the lighter galaxies alone read STRAINED (3.0 errors, 21.6). So I looked at where the zone ends (after the reading, `edge.py`):

- The clock comes to rest where falling matter turns round: about 950 kpc at 1e11 Msun and z = 0.2 by free fall alone.
- Program one with its usual 140 clock shells put the edge at 725 kpc, too close in. With 280 shells it is 861, with 480 it is 918. Program two has 1,000.
- So my main reading was too *kind* to the clock. The row "0.8 times" goes further the wrong way. The row "1.25 times" is nearer the truth.
- **With the edge put right (480 shells, `light_fine.out`) every row fails, on both footings and both shares,** the row "0.8 times" too (7.0 errors, chi-square 92.9).

## Limits

- Light is taken to see the whole pull, as WLS1 does for the law. If it saw only the matter, the light would be about nine times too weak (last row of `light_fine.out`).
- Everything is round. A real resting zone has a ragged edge, which would smear the drop. Not tested.
- The runs' own ordinary matter lies spread over 100 kpc and more, not in a disc. With that layout the light comes out too *strong* far out at the smaller share (far over near 1.2), too weak at the larger one. It fails as well.
- One setting of the clock's numbers (lam 10, mu^2 0.1). The edge does not hang on them: 860 to 861 kpc at 1e11 Msun for lam 1 to 100 and mu^2 0.01 to 1 (280 shells).
- Red galaxies were not asked; WLS1 has none.

## Errors on the way

- The coarse edge above. It also touches the last column of [the page before](../README.md) (pull at 1 Mpc, where the resting zone ends), not its lines at 30, 100 and 300 kpc.
- Program two first had the push in the law it compares with (no numbers came out), then counted the law's light twice in the weights of far over near. Both repaired; its chi-squares did not move with the second repair. It is separate code but not a blind check. It uses WLS1's printed rings as if independent.

## What it would take

The light asks for an ending near 164 kpc (134 to 216, WLS1), and a gentle one. This clock's zone ends four to six times farther out for galaxies of 3e10 to 1e11 Msun, because it rests wherever space has stopped stretching. A clock that rests only where matter has settled would be another clock, with one more choice in it. Not written down, not tested. **Written and tested later the same day:** [settled](../settled/README.md). As first written it fails its own lines; with two repairs its light fits, if a galaxy's lump is light enough.

## Files

`runs.py main|early|late|fine` (where the zone ends, uses `../two.c`), `light.py checks|read|fine` (program one, on WLS1's own sums, which live outside git), `second_light.py runs|read` (program two, uses `../second.py`), `edge.py`. The runs themselves (3 MB) stay outside git, in `_external_data/one_pull_light`; a few minutes to make again.
