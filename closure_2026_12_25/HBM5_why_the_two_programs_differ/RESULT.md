# HBM5: why the two programs differed on sample C, and the joint number after both were repaired

2026-12-26. Rules: `FROZEN_CRITERIA.md`; changed steps: `DEPARTURES.md`. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

## Words
- **Cause of the gap on sample C: HALF FOUND.** Both programs had a fault. With both repaired the gap on C falls from 0.093 to 0.037 (canonical, limit 0.03, missed) and from 0.105 to 0.027 (alt).
- **HBM4's CONFIRMED stands on both footings**, now between repaired programs and with a smaller gap.
- **LOW on both footings. On canonical it is FRAGILE in both programs**; on alt no row changes it in either.

D = log10 of the pull read over the pull the law gives; 95 per cent ranges with outside errors.

| A + C, 143 galaxies | first program, repaired | second program, repaired | apart (limit 0.06) | apart before |
|---|---|---|---|---|
| canonical | LOW, FRAGILE, **-0.314** [-0.472, -0.149] | LOW, FRAGILE, **-0.322** [-0.470, -0.166] | -0.008 | +0.035 |
| alt | LOW, **-0.352** [-0.510, -0.187] | LOW, **-0.362** [-0.514, -0.202] | -0.010 | +0.032 |

That is 0.48 to 0.49 (canonical) and 0.43 to 0.45 (alt) of the law's pull. These replace HBM3's -0.354 and -0.386 and HBM4's -0.319 and -0.353.

| | first, canonical | second, canonical | first, alt | second, alt |
|---|---|---|---|---|
| A alone, 99 | -0.256 | -0.257 | -0.297 | -0.297 |
| C alone, 44 | -0.372 | -0.409 | -0.412 | -0.439 |
| A + C without the bright | -0.288 | -0.292 | -0.323 | -0.328 |

## The two faults
1. **First program: the chance for a galaxy to be found.** It used the line width at the middle turbulence and rise for every galaxy instead of each galaxy's own. HBM3's criteria said so openly; the size of the effect was not known. At one point of C it cost 2.8 in the summed ln, against a third calculation made straight from the brief; repaired, 0.2. Its line centre and lopsidedness were also summed too coarsely (up to 0.55 in ln L for one galaxy).
2. **Second program: too coarse steps for the brightest lines**, up to 1.27 in ln L for one galaxy (AGC 111869); 0.13 after finer steps. This one moved its joint number by 0.003 on canonical and 0.009 on alt.

The sampler was not the cause: with one common sampler the gap on C stayed. The faults were settled against the third calculation before any refit.

## What changed for the first program
- "Not fragile" is gone on canonical: with every gas disc following the stars the upper end is -0.094, with thin star discs -0.075. The second program gives -0.099 and -0.081. With every gas disc following the stars, both programs end within 0.006 of the line.
- HBM3's stated doubt, a joint lower than both samples, is gone: the joint now lies between A and C.
- The bright galaxies move it by 0.026 on canonical (was 0.050).

## Controls
| | first | second |
|---|---|---|
| 16 planted skies | off +0.003 +- 0.007; truth in the 68 per cent interval in 94 per cent, in the 95 in all. PASS | **not made for the repaired program: owed** |
| other seeds | +0.001 PASS | -0.002 PASS |
| every second node | -0.002 PASS | not made |
| a0 x 10 | -0.472 PASS | -0.479 PASS |

The skies scatter by 0.028 against an own error of 0.047, so the fit's error is if anything too wide. All 129 runs met their line for convergence. Until its skies are made, the repaired second program's number is quoted only beside the first's.

## What is still open
- 0.037 on C, canonical, is not explained. Known differences left alone: 9.6 per cent steps in V sin i and the order of scatter and pressure support in the first program (at most 0.28 in ln L for one galaxy), and a free choice of channel noise.
- **With every gas disc forced to follow the stars, C alone still differs by 0.15 on both footings** (-0.261 and -0.409 canonical, -0.308 and -0.459 alt). Both answers there are very wide (68 per cent: -0.44 to -0.13 and -0.54 to -0.22). A likely reading is two rival solutions with a small difference tipping the balance; that was not tested. The joint for that row agrees to 0.003.
- So C alone is still not to be quoted from one program.
- HBM3's two ordinary halos (-0.32 and -0.22) were read with the unrepaired first program and have not been refitted. They are not to be set beside the new numbers.
- **This tests code, not the shared model.** Tilts from the roundness of the stars, how often gas and stars line up, masses, gas profile, calibration and spectra are common to both. LOW is about the law on ordinary matter alone, and is no win for any side.

## Not blind
Both programs and their numbers were known before. The main joint fits were read while the counted rows were still running; the scorer had been written and committed before and was not changed.

## Files
`score.py` with `out_score.txt` (all rows) and `out_score.json`; `out_fits.txt` and `out_skies.txt` (every run); `out_step1.txt`, `out_ref_*.txt` (sampler and third calculation); `fixed.py`, `repair.c`, `retable.py`, `refit.py`, `all.sh`. Tables: `_external_data/hbm5/` (git-ignored). The third calculation of the chance to be found is `ref_chance.py`; its printout was not kept as a file.

## Addendum, 2026-12-26: the owed skies of the repaired second program. PASS
Rules committed before (`SKIES2_CRITERIA.md`). The same 16 skies as in HBM4, with the repaired tables, canonical.

| | repaired | before, same skies |
|---|---|---|
| middle minus truth, mean | -0.000 +- 0.010 (limit 0.05) | -0.001 |
| at D = 0 / at -0.5 | +0.003 / -0.004 | +0.004 / -0.006 |
| scatter, against the fit's own error | 0.041, 0.041 | 0.043, 0.037 (mean) |
| truth in the 68 per cent interval | 50 per cent (line: 40 to 95) | 50 per cent |
| truth in the 95 per cent interval | all 16 | |

All 16 fits converged. The repair moves a sky's answer by 0.004 (spread over the 16). With the skies' own extra scatter (0.004, below the 0.034 already allowed) every word and range of the second program stays as above. **Its number may now be quoted alone.** Nothing is owed on either program any more.

The skies are made with the program's own model, so they test the fitting, not the model. `sky2.py`, `score2.py`, `all2.sh`, `out_score2.txt`, `out_score2.json`, `out_skies2.txt`.
