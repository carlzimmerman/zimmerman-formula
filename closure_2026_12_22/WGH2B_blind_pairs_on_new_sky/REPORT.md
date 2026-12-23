# WGH2B: blind second program, lone pairs on the DECADE sky

**alpha = 0.924 +- 0.158 (statistical) +- 0.174 (total)** of the simulated pairs' lensing signal. One reading, 2026-12-22, after `frozen_code.sha` was written. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED.

**Error parts:** jackknife 0.158 (bootstrap 0.123, forecast 0.115; the larger counts), calibration 0.028, halo recipes 0.062, extra sources 0.017, source redshifts 0.021.

**Counts:** 27,916,715 sources (30 repeats dropped), 1,554 square degrees usable, 2,773 pairs (345 near, 643 middle, 1,785 far). The criteria count 2,814; the difference is the way usable sky and the eight directions are found, not traced pair by pair.

| Row | alpha | pairs |
|---|---|---|
| two far bins only | 0.905 +- 0.174 | 2773 |
| sources behind z + 0.3 | 0.863 +- 0.152 | 2773 |
| no extra-source step | 0.891 +- 0.151 | 2773 |
| box redshifts | 0.882 +- 0.150 | 2773 |
| own-mass recipe | 0.800 +- 0.135 | 2773 |
| concentration 9 / hosts only | 0.863 +- 0.146 / 0.986 +- 0.169 | 2773 |
| near / middle / far | 0.713 +- 0.242 / 1.319 +- 0.251 / 0.788 +- 0.232 | 345 / 643 / 1785 |
| north / south | 0.987 +- 0.175 / 0.442 +- 0.393 | 2394 / 379 |
| both red / not both red | 1.159 +- 0.178 / 0.550 +- 0.246 | 1410 / 1363 |
| rings within 250 / beyond 160 kpc | 0.948 +- 0.155 / 0.939 +- 0.197 | 2773 |
| pair distance below / above 200 kpc | 1.074 +- 0.209 / 0.824 +- 0.226 | 1055 / 1718 |
| light / heavy half | 0.721 +- 0.349 / 1.070 +- 0.159 | 1386 / 1387 |

Row errors: the larger of the jackknife and 300 bootstrap draws, statistical only.

**Ring profile,** measured over model: 60-100 kpc 1.17 +- 0.29; 100-160 0.67 +- 0.27; 160-250 1.03 +- 0.26; 250-400 0.90 +- 0.24; 400-630 0.89 +- 0.24. Chi-square 31.8 for 32. Ring by ring in `s4.out`.

**Checks** (`s3.out`, `s3e.out`), all before the reading:
- (a) planted model 0.998: PASS. A first run gave 0.971: the true redshifts for the planted signal were drawn half a table step too low. Only the planting was wrong; it was mended before the freeze (`s3_before_fix.out`).
- (b) cross shear -0.09 +- 0.13; chi-square 48.1 for 33, p 0.043: PASS, but not comfortably.
- (c) the extra-source step moves the planted answer by 0.032: PASS. Extra shearless sources thrown in are taken out to within 0.014: PASS.
- (d) random places in place of the pairs 0.07 +- 0.10: PASS.
- KiDS, WGH1's pairs, no random points and no extra-source step: 0.811 +- 0.087, cross 0.065. Units and signs are right. This is not check (e), which asks for 0.02.
- Sign of e2: minus one, from 12,329 single galaxies above 11.2 (no pair members).

**Chosen or simplified:** `PLAN.md`. The main ones: random points within a few degrees of each member; the light that hides sources measured on light galaxies of the same apparent brightness; model weighted by plain pair counts (lensing weights give 0.926); no magnification; subsets use their own noisier extra-source factors.

**How blind:** no program, page or output of the first program or the barred lanes was opened. The criteria page states earlier KiDS weights and its own expectation, and the session's background notes name earlier lanes' verdicts. No number for this measurement was seen.

**Least sure of:** the error. The jackknife is a third larger than the bootstrap and the forecast, and 20 strips measure it only to about 16 per cent. Next, the choice of model: the own-mass recipe lowers alpha by 0.12, more than any choice on the data side.
