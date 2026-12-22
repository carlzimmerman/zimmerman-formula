# SYN14 RESULT: RULED OUT BY THE DISCS, canonical and alt, with a rigid or a live halo

| | canonical | alt |
|---|---|---|
| **Frozen word** | **RULED OUT BY THE DISCS** | **RULED OUT BY THE DISCS** |
| bend found over bend forecast, case kindest to the theory (live halo, slope 0.5), n = 8 | -0.008 +- 0.035 | -0.013 +- 0.036 |
| the same, n = 10 | -0.008 +- 0.036 | -0.013 +- 0.036 |
| distance from 0.55, the least the theory allows (n = 8, n = 10) | 15.9, 15.5 errors | 15.8, 15.5 errors |
| second program, written blind (rigid halo, slope 0.5, n = 8) | -0.002 +- 0.007 | -0.002 +- 0.006 |

2026-12-22. Information only; adopts nothing; moves no gate word. Rules `../FROZEN_CRITERIA_SYN14.md` (88efcca47d, alone, first); programs, forecasts and mocks committed before the real fit (a7d11617ae); `DEPARTURES.md` (eleven). kappa = 1/2, 5.41 and L* FITTED. Footings graded apart.
Data: Desmond and Ferreira 2026, arXiv:2610.24618, Zenodo 23343105 (CC BY 4.0), checksums equal the published ones.

## In plain words

In some of our candidate theories, stars and gas feel an extra pull from neighbouring galaxies and the cold dark energy around them does not. A galaxy's flat disc is then tugged sideways inside its own cold halo, and its rim curls up slightly, like a very shallow bowl, on a side we can work out in advance. We worked it out for 3,968 real edge-on discs from their real neighbours and
compared it with the measured shapes. There is no trace of it. The discs allow at most about 8 per cent of the forecast bend.

**What falls:** any law that pulls ordinary matter toward its neighbours but leaves the cold halo around it out: NWT9, NWT26 and the joined action of SYN11, as theories with a cold halo that falls the Newtonian way. The reach limit does not save them, and neither does leaving it out.

**What does not fall:** form B, and every law that pulls both alike, forecasts no bend; so does standard cosmology. The null is no evidence for form B over it. A law with no cold halo inside galaxies at all is not tested here.

## Where it holds (kindest halo, n = 8; canonical / alt)

| discs | bend found over forecast |
|---|---|
| alone on the list | +0.036 +- 0.066 / +0.036 +- 0.064 |
| pairs to groups of 4 | -0.008 +- 0.063 / -0.042 +- 0.066 |
| groups of 5 or more | -0.041 +- 0.057 / -0.040 +- 0.060 |
| i band in place of r | +0.027 +- 0.033 / +0.023 +- 0.036 |
| no close neighbour on the sky | -0.018 +- 0.041 / -0.020 +- 0.041 |
| strongest 1 per cent of forecasts out | +0.018 +- 0.042 / +0.008 +- 0.048 |
| neighbours of unknown brightness left out | -0.017 +- 0.034 / -0.026 +- 0.034 |
| no limit on the reach (no word) | -0.006 +- 0.022 / -0.005 +- 0.022 |

Lone discs alone reject 0.55 by 7.8 / 8.0 errors. SYN12 had let them survive.

## Could a mix-up fake a null?

- **Order and direction of the discs:** the rows match the paper's own halo table to 0.3 arcsec; the disc directions match SGA-2020, a different fit, to 0.3 degrees (99 per cent within 5).
- **A sign wrong at random:** a fit that does not know the sign still rejects 0.55, by 70 in -2 ln L in the kindest case and by 390 with a rigid halo. With a random-sign signal of full size put in, the same fit finds it.
- **A measurement that sees nothing:** w1 repeats between the r and i bands (rank correlation 0.81).
- **A fit that cannot see it:** mocks return 0 and 1 in all 32 cases. The sabotage run (full signal added) reads 1.09 +- 0.04 by the likelihood, the word changes, exit 1. See departure 10 for a flaw in the frozen rule there: SEEN could not have been reached. It had no part here.
- **A halo of the wrong mass** (post hoc): with 0.1 to 3 times the paper's halo the distance from 0.55 stays above 11 errors. At 0.03 times, with a live halo, it is 3.9 / 3.2: strained, not ruled out.
- **No noise model at all** (second program): of 644 discs with a strong and sure forecast, 48.9 +- 2.0 per cent bend the forecast way. Chance is 50.

## The two programs

Written apart, from the same list of neighbours and the same halo table. The pulls have the same direction for 93 per cent of the discs and 99 per cent of the stronger half; sizes 1.09 at the median (1.33 in groups of 5 or more). Its bends per unit pull are 1.21 times mine. Its pulls through my live halo: 0.004 +- 0.021 / 0.002 +- 0.020.

## What could still be wrong

- **The live halo, slope 1 and n = 10 were computed by the first program alone.** The live halo is the kindest case, so the word leans on it; the rigid halo gives 33 errors.
- The neighbour list, its star masses (scatter 0.12 dex) and the unknown depths are shared by both programs. A common error of 1.8 in the pull is already allowed for in 0.55.
- The disc is taken to have settled. A disc shoved within the last several hundred million years would not have.
- 365 / 423 discs whose halo could not hold them are left out; with them in, the null is tighter (+- 0.020 / 0.019).
- The second program's mocks at 0 had a stated error 1.3 times too large, outside the frozen 20 per cent, on the safe side; it did not mend that.
- My rings are softer than the paper's by 15 per cent (its Newton case); that is inside the 0.55.

**Correction to SYN12:** its grid smeared close neighbours, so its pulls for group members were too small by about 2 to 3 at the median. Its warning about group members was right and too mild.

## Files

`syn14_sources.py` neighbours; `syn14_pull.py` and `syn14_pull_test.py` the pull and its checks; `syn14_bend.py` the bend; `syn14_forecast.py`; `syn14_fit.py` (mock, real, mutate); `syn14_extra.py` the mix-up checks; `syn14_compare.py` the two programs; `repeat/` the second program.

Termination line: SYN14; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
