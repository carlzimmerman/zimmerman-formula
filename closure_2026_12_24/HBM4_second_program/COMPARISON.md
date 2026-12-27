# HBM4: the comparison, made once by the frozen lines

2026-12-25. Written by the lead after the second writer's result was committed (4a3aab74bc). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

## Verdict: CONFIRMED on both footings. On canonical the word LOW is now FRAGILE.

| A + C, log10 of the pull read over the law's pull | first program (HBM3) | second program | apart (limit 0.06) | comparison |
|---|---|---|---|---|
| canonical | LOW, -0.354 [-0.494, -0.219] | LOW, FRAGILE, -0.319 [-0.471, -0.161] | +0.035 | **CONFIRMED** |
| alt | LOW, -0.386 [-0.534, -0.203] | LOW, -0.353 [-0.502, -0.193] | +0.032 | **CONFIRMED** |

Both programs read about 0.4 to 0.5 of the pull the law gives these galaxies.

## What did not agree
- **HBM3 said "not fragile" on canonical. That is not confirmed.** Two counted rows change the second program's word to REACHES THE LINE: every gas disc following the stars (upper end -0.097, 0.003 past the line) and thin star discs (upper end -0.081). In HBM3 neither did. The canonical word is quoted as LOW, FRAGILE from here on. On alt no row changes the word in either program; the closest, thin star discs, ends at -0.118 in the second.
- **Sample C alone reads lower in the second program**, by 0.105 (canonical) and 0.054 (alt), on the same data. That is about one fit error on canonical. The cause has not been found. C alone is not to be quoted from one program.
- **The joint is higher in the second program in most rows** (canonical 8 of 9, alt all 9), by up to 0.062 (canonical) and 0.074 (alt), both with no pressure support. The frozen line looks at the main row only.
- The joint fit's own error on canonical is 0.047 in the first program and 0.065 in the second.
- HBM3's stated doubt, a joint lower than both samples, is absent in the second program: its joint lies between A and C. Both find that A and C want different alignments of gas and stars.
- Without the bright galaxies: canonical -0.305 and -0.289, alt -0.358 and -0.328. The first program leaves out six, the second seven.

All rows: `../HBM3_turbulence_and_rise_vary/out_hbm4_compare.txt`.

## Was it blind?
Yes, as far as the record shows. Every command the writer ran and everything shown to it was searched: no forbidden folder opened, no word or number of the first program shown. Its notes index held only neutral lines on this measurement. It did hold lines saying that ordinary gas-rich discs turn slowly at the edge, a hint of direction from another sample (`START_NOTE.md`).

## To weigh
- The second writer reran all its joint fits with a longer sampler after seeing first numbers, because two had missed its convergence line. Main-row middles moved by 0.005 and 0.018; no word changed (`DEPARTURES.md` 3).
- The lead's search for leaks printed two lines of the unfinished first run after the comparison program was written and before it was committed. Nothing in it was changed afterwards.
- **This tests the code and the numerics, not the model.** The rules, axis ratios, masses, calibration, gas profile and spectra are shared. If one of those is wrong, both programs are wrong together.
- LOW is about the law on ordinary matter alone. Two ordinary halos, through HBM3's program only, also came out low (-0.32 and -0.22). It is no win for any side.

## Correction, 2026-12-26 (HBM5): both programs had a fault; CONFIRMED stands
The first program used one line width for all galaxies in the chance to be found; the second took too coarse steps for the brightest lines. Both were repaired and refitted, and compared by the same frozen lines.

| A + C | first, repaired | second, repaired | apart (limit 0.06) | comparison |
|---|---|---|---|---|
| canonical | LOW, FRAGILE, -0.314 [-0.472, -0.149] | LOW, FRAGILE, -0.322 [-0.470, -0.166] | -0.008 | **CONFIRMED** |
| alt | LOW, -0.352 [-0.510, -0.187] | LOW, -0.362 [-0.514, -0.202] | -0.010 | **CONFIRMED** |

These replace the numbers above. The cause of the gap on sample C is HALF FOUND: 0.037 is left on canonical, 0.027 on alt. C alone is still not to be quoted from one program. The repaired second program has not been run on planted skies; that is owed. Page: `../../closure_2026_12_25/HBM5_why_the_two_programs_differ/RESULT.md`.

**Added later on 2026-12-26:** the owed planted skies of the repaired second program are made: 16 skies, off -0.000 +- 0.010, truth in the 68 per cent interval in half of them. PASS; no word changes. Its number may be quoted alone.
