# OST1 result: other galaxies step against form B's law as much as the Milky Way does. ORDINARY in my run; the independent repeat reads UNUSUAL as the rules stand and ORDINARY once the weighting is mended

22 December 2026. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md). What went differently: [DEPARTURES.md](DEPARTURES.md). Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

[OMW1](../OMW1_one_field_for_the_milky_way/RESULT.md) found one misfit of form B in the Milky Way, a step of about 13 km/s near 12 kpc, and by its rules that BREAKS the fit. Here the same step is measured the same way in 44 SPARC galaxies.
**S** is the jump of ln(measured speed / law) from inside to outside 4.5 disc lengths.

| | canonical | alt |
|---|---|---|
| Milky Way's step | +0.053 +- 0.010 | +0.043 +- 0.010 |
| width of the steps of 44 other galaxies | 0.035 (0.031 to 0.040) | 0.035 (0.031 to 0.040) |
| their middle (the law's own tilt) | +0.001 +- 0.006, LEVEL | -0.005 +- 0.006, LEVEL |
| **my run** | **ORDINARY**, p 0.16; no variant moves it (0.08 to 0.27) | **ORDINARY**, p 0.19; none moves it (0.09 to 0.29) |
| **repeat, listed errors bare** | **UNUSUAL**, p 0.017, CONTESTED, FRAGILE | **UNUSUAL**, p 0.022, CONTESTED, FRAGILE |
| repeat, mended (three ways: 1 per cent added, bias undone, step and star mass fitted together) | ORDINARY, p 0.06 to 0.15 | ORDINARY, p 0.07 to 0.16 |

**So the lane's word is ORDINARY, NOT REPEATED AS WRITTEN.**

## Why the two runs differ

The rules do not say how points are weighted while a galaxy's star mass is fitted. My program adds 4 per cent to every speed error there; that was committed before any real step was seen, but it is not in the rules. The repeat took the listed errors bare.
- With bare errors (some below 1 per cent) the fit drives star masses far outside their prior (3 to 5 galaxies beyond three errors, none expected) and swallows real steps: a planted width of 0.035 comes back as 0.023.
- The test of the test ([ost1_why.out](ost1_why.out), post hoc): make samples in which the Milky Way IS an ordinary galaxy. Bare errors call it UNUSUAL or worse 18 times in 100, the 4 per cent version 5 to 7 times. It should be 5.
- The word turns between 1 and 2 per cent added on canonical and at 1 per cent on alt. With star masses not fitted at all both programs say ORDINARY (p 0.24 / 0.25 in both).

I trust ORDINARY. The repeat's author puts it at about 75 per cent.

## The plain count

Of the 17 best-measured galaxies (error of a step below 0.015) **4 (canonical) / 5 (alt) step at least as much as ours**: UGC 128, UGC 6787, UGC 9133, NGC 7331, and on alt NGC 5907. Two go up like ours, the others down.
Looking for the largest step at any place, 32 / 37 of 53 galaxies have one at least as large.

## OMW1's fit again, with the spread of other galaxies on the disc rows

| | canonical | alt |
|---|---|---|
| OMW1 as frozen (stays as it is) | BREAKS, 78.7 for 30 | BREAKS, 61.0 |
| **with other galaxies' spread** | **ONE FIELD FITS**, 28.1 (p 0.56) | **ONE FIELD FITS**, 26.9 (p 0.63) |
| the same with half that spread | ONE FIELD FITS, 42.0 (p 0.07) | ONE FIELD FITS, 38.4 (p 0.14) |
| against the ordinary halo with the same errors | LEVEL WITH IT | LEVEL WITH IT |
| repeat | ONE FIELD FITS, 26.9, LEVEL | ONE FIELD FITS, 25.7, LEVEL |

Star mass x1.03 / x0.95 of the census. Here both runs agree without reserve.

## What it means, and what not

- Form B follows the Milky Way from 8 to 220 kpc **as well as it follows other galaxies**. The step near 12 kpc is no special mark against it.
- **It is no evidence for form B.** Wider errors make any smooth curve fit. The ordinary halo does as well, and leaves steps of the same width (0.033) in the same galaxies.
- **The step is still not explained,** here or elsewhere. Smoothing the galaxies' own matter does not change the width (0.038), so lumps in the listed gas and stars are not what makes the steps. Arms, warps, gas that does not move in circles, and errors nobody listed are all left.
- The law has no common tilt at this place: the middle step is zero to 0.6 per cent. That is a real, if modest, success of the law's shape.

## What speaks against ORDINARY

- The 16 galaxies with middling errors (0.015 to 0.03) show no spread at all; on them alone p is 0.001 / 0.002. The width comes from the best-measured galaxies, a handful of which have listed errors under 1 per cent that may be too small. If those five steps are measuring faults, ours is rarer than it looks.
- With the adopted reading RM-v for the Milky Way p is 0.08 / 0.09 (repeat 0.004 / 0.004 with bare errors).
- Other galaxies' curves are averages round the ring, ours is seen from inside along a few directions, and 11.5 kpc was picked after seeing the data. Both make ours look rarer than it is, so they work for ORDINARY (with 3.6 per cent for one line of sight p is 0.32 / 0.35).
- 44 galaxies.

Checks: K1 to K4 pass in both runs, M1 to M3 do what they should in both. Files: `ost1.py`, `ost1_why.py` with outputs; the repeat in [BLIND](BLIND/).
