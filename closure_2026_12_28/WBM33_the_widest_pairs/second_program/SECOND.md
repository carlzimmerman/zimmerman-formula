# WBM33, second program: what it finds

Written 2026-12-28 from `../FROZEN_CRITERIA.md` and `BRIEF.md`, on the base of WBM20's and WBM21's second programs. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Form B also predicts Newton here, so this is no win of Newton over form B.

**Word: FAVOURS NEWTON, FRAGILE. All seven checks are met.** 772 pairs, read once.

| | canonical | alt |
|---|---|---|
| beta (0 Newton, 1 the law) | 0.11 +- 0.24 | 0.09 +- 0.22 |
| errors from Newton / from the law; the two laws lie apart by | 0.5 / 3.7; 4.2 | 0.4 / 4.2; 4.6 |
| scatter (made-up skies; the fit's own is 0.145 / 0.121) | 0.152 | 0.154 |
| sizes steeper, flatter; their end; masses 3 per cent | 0.128; 0.018; 0.092 | 0.106; 0.015; 0.077 |
| KEEP; hidden orbits; mass ratios; stability | 0.008; 0.003; 0.042; 0.000 | 0.006; 0.002; 0.035; 0.000 |
| errors squared; use of the signs; miss; form | 0.021; 0.044; 0.047; 0.050 | 0.018; 0.037; 0.038; 0.050 |
| SUM | 0.09 +- 0.27 | 0.07 +- 0.24 |
| stretch; log odds of a hidden star; strangers | 0.83 +- 0.14; -0.10 +- 0.22; 1.8 +- 1.9 | the same |
| joined with WBM32 and the older line, no word | 0.15 +- 0.22 | 0.12 +- 0.19 |

- **Rows with another word, 6 of 34, all LEANS NEWTON** (canonical / alt): masses 6 per cent down (0.30 / 0.25), near half (0.22 / 0.18), RUWE 1.05 and over (0.01 / 0.01), heavy half (-0.10 / -0.08), light half (0.23 / 0.19), error under 0.08 (0.10 / 0.08). For all but the first the wider error does it more than the number. No row leans to the boost or says CANNOT TELL.
- **Checks** (canonical / alt). G1: 50 skies a truth and footing, largest miss 0.047 / 0.038. G2: chance 0.19 / 0.21. G3: 0.1 / 0.2. G4: 0.9 / 0.8. G5: 0.3 / 0.3. G6: 1.0 / 0.9. G7: stretch 0.17 under 1.0, log odds 0.20 over the told value. A share of 0.22 has a hidden star (census 0.16); 15 pairs are over 1.7 times circular.
- **Known answers.** Newton comes back as -0.02 / -0.04, the law as 0.95 / 0.98, half the boost as 0.46 (canonical, 24 skies). One sky scatters by 0.12 / 0.11 for Newton and by 0.18 / 0.19 for the law; I use the mean of the two (in squares), as my base did. With the law's alone the law would still lie 3.5 / 3.7 errors away.
- **Rehearsals** (one canonical sky each, read on both footings; all checks met). Newton: -0.08 / -0.06, FAVOURS NEWTON, FRAGILE. **The law: only 0.55 / 0.46, CANNOT TELL**, so the program missed its word there. That sky was a low draw (2.6 of its scatters; SUM gave 0.61 too): the path of the known answers gives the same 0.545, and 12 more law skies gave 1.00 on average, lowest 0.60 (`second33_before_reading.out`).

**Chosen by me, before the reading.** A likelihood without bins instead of 33 cells: exact orbits from 5 million draws a node, put on a fine grid, and for each pair the errors, kicks and the finder's limit folded in by sums, so that no table of a pair comes from few draws. Beta scales the speeds; the small difference in shape between the laws runs with it. Made-up skies draw every orbit anew, not from these tables. Orbit sizes end at 350 thousand au in the main reading (the page gives only 120 and 1,000). **Odds in my base's units: A1 gives exp(-0.30) there, not exp(-0.95); I told -0.30 +- 0.6 and took G7 about it** (about -0.95 it would be met too: 0.85). Kicks come from companions with RUWE under 1.10, the census share from those under 1.40, which is A1's unit in my base. No extra run of the share with separation. Masses from my base's relation (within 1 per cent of the table's). SUM: y from orbits with alpha 0 and 2, 35 per cent free on the number of fast pairs. G2: 27 cells of speed and direction against 300 made-up skies.

**Weak points.** The number hangs on masses (6 per cent move it by 0.19) and on the law of sizes (0.13). One pair lies just outside the finder's limit as I rebuilt it; it was kept. With mass ratios over 0.3 the fit asks for far more hidden stars than told (log odds 1.34), beta 0.20 / 0.17.

**Unclear on the page.** Where the sizes end in the main reading; which units the odds have; whether "scatter" is one number for both truths; whether G5's and G4's errors are the fit's own (I took them, widened to the skies' scatter where that is larger).

**Blindness.** No file or number of the first program was opened. I saw the file names in its data folder. Nothing was changed after the reading.
