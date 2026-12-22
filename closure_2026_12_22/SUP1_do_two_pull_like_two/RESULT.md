# SUP1 RESULT: do two galaxies side by side pull as much as the two added up?

2026-12-22. Criteria 46dd81fda5 (alone, first); programs, checks and amendment A1 ba55f6348f (before the pair's lensing was read); `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**In plain words.** If the extra pull comes from stuff, two galaxies must bend light as much as the first plus the second. If it comes from a square-root law of the ordinary matter, a pair must fall short of the sum by about a quarter. 2,396 lone pairs of equal-size galaxies do not fall short. They read 1.29 +- 0.23 of the sum. That leans against the law, by 2.3 errors, and is what stuff would do. It is a lean, not a verdict.

| | canonical | alt |
|---|---|---|
| **Frozen word** | **LEANS TO ADDING UP** [FRAGILE] | **LEANS TO ADDING UP** [FRAGILE] |
| Q measured | 1.290 +- 0.228 | the same |
| law's forecast | 0.772 | 0.771 |
| simulated universe (halos added up) | 0.967 +- 0.012 | the same |

**FRAGILE:** 10 of the 11 stress rows read CANNOT TELL, 1 keeps the word, none leans the other way. Every row lies above the law's forecast (1.09 to 1.65); they share data, so this is not eleven votes. Lowest: both members above 10^10.8 Msun, 1.09 +- 0.17, 1.9 errors above the law.

**Second program** (own shear estimator, own random points, bootstrap over pairs instead of sky patches; written by the same author after the number was read, so not blind; pair list shared): Q = 1.34, 68 per cent 1.09 to 1.61, 95 per cent 0.94 to 1.88; 0.3 per cent of the draws lie below the law's 0.77.

| ring, kpc | 100-160 | 160-250 | 250-400 | 400-630 | 630-1000 |
|---|---|---|---|---|---|
| pair, Msun/pc^2 | 20.1 +- 7.3 | 28.3 +- 6.8 | 9.1 +- 3.4 | 6.8 +- 2.4 | 4.4 +- 1.8 |
| sum of two singles | 27.2 +- 3.2 | 18.9 +- 2.8 | 9.6 +- 1.5 | 4.7 +- 1.2 | 2.2 +- 0.5 |

## What it means
- **It touches laws that read the whole field of ordinary matter at once,** form B's standing halo in its algebraic form included. Seen from outside, such a law cannot tell two galaxies from one of twice the mass.
- **It does not touch a law that acts once per galaxy** (SYN20's "once per peak"): that adds up by construction. If the lean holds, this is the kind of law that is left. Not computed: balls round centres (BRC).
- **It does not favour the law over dark matter.** Ordinary halos forecast 0.97, 1.4 errors below the reading.
- The signature that dark matter cannot fake, Q well below 1, is not seen.

## Limits
- The two forecasts are only 0.2 apart. To tell them apart at 3 errors the error must fall to about 0.065, a factor 3.5. To exclude the law at 3 errors, if the value stays where it is, 0.17 is enough: about 1.8 times the data.
- Check (b), one half of the singles against the other, reads 0.752 +- 0.104, 2.4 errors off. It passes the frozen line (3) but is not clean; the jackknife error may be too small.
- Rings beyond 400 kpc carry 69 per cent of the weight; within 400 kpc Q = 1.11 +- 0.24, 1.3 errors from the law.
- The law's forecast gives pairs and singles the same gas per star. Shared hot gas round pairs would raise it. Singles with a partner too faint for DESI lower Q by at most about 0.03.
- Shear is not corrected for calibrated source redshifts; that cancels in Q.

## Not new
That halos do not add up in MOND is known theory (Bilek, arXiv:2408.02725), a review names pairs as a test (arXiv:2612.15663), and pairs have been lensed before (arXiv:1811.04940). In two web searches we found no measurement of this ratio; that is not a claim that none exists.

**Files.** `sup1_catalog.py`, `sup1_law.py`, `sup1_sim.py`, `sup1_shear.py`, `sup1_grade.py` (checks, real), `sup1_second.py`, their outputs. Tables outside git: `_external_data/sup1/`.

Termination line: SUP1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
