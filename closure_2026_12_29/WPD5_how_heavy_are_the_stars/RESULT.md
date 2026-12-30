# WPD5 result: eclipsing binaries BACK our mass formula. Close pairs CANNOT SHOW that it is too heavy

2026-12-29. [Rules](FROZEN_CRITERIA.md) and [program](close.py) committed first (e1d55703c2), one [departure](DEPARTURES.md). **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED. Cold dark energy, never a particle.

## A. Close pairs with hidden stars left free: CANNOT SHOW IT

| | pairs | highest true mass the pairs allow, over our formula |
|---|---|---|
| **bright: both stars M_G 3.5 to 7** | 2,381 | **1.02** |
| rows on errors and mass scatter | | 1.02 to 1.04 |
| law of orbit sizes flatter / steeper | | **0.97 / 1.09** |
| 8 arcsec or more; near half; far half | 392; 1,190; 1,191 | 1.12; 1.07; 1.07 |
| faint: both 7 to 11.1 (beside, no word) | 6,956 | 1.09 (1.04 to 1.17) |

The limit was right on 239 of 240 fresh made-up skies for bright and on 235 of 240 for faint. The word needs a ceiling under 1. It is not.

**The hint, seen afterwards, no word** (`afterwards.out`): when the masses are right, made-up bright pairs give a ceiling of 1.04 to 1.14 as the usual answer, and only 5 of 240 as low as 1.02. Masses 2 to 10 per cent under the formula would give 1.02 as the usual answer, the more hidden stars the lower. That is the side of [Gaia's binaries](../../closure_2026_12_02/BMS1_binary_mass_scale_and_veto/RESULT.md) (7 to 13 per cent). **But the law of orbit sizes moves the ceiling by 0.05 to 0.07 either way,** as much as the hint itself. The hint can not carry anything.

**From part A alone** nothing changes for WPD3 and WPD4. Part B does bear on them, below.

## B. Eclipsing binaries: BACKS THE FORMULA

Added the same day, once Carl had the catalogue. [Program](eclipsing.py) committed before it was run (ecea43c082). The rules were frozen before anyone here saw the table; the program was written after it had arrived. DEBCat, J. Southworth, Keele: 374 systems, of which 168 stars in 103 systems pass the rules.

| M_G | stars | true mass / our formula, ln | Gaia's double-lined binaries (BMS1), ln |
|---|---|---|---|
| 3.5 to 4 | 48 | -0.020 +- 0.010 | -0.143 +- 0.039 |
| 4 to 5 | 64 | -0.037 +- 0.012 | -0.118 +- 0.021 |
| 5 to 6 | 23 | -0.040 +- 0.021 | -0.077 +- 0.019 |
| 6 to 7 | 11 | +0.008 +- 0.042 | -0.098 +- 0.027 |
| 7 to 8 | 16 | +0.079 +- 0.021 | -0.001 +- 0.026 |
| 8 to 8.5 | 6 | +0.075 +- 0.008 | +0.090 +- 0.024 |
| **mean factor of the 772 widest pairs** | | **1.009 +- 0.011** | **0.951** |

The word needs over 0.985. Rows: log g over 4.2 gives 1.008, periods over 2 days 1.009 +- 0.027. The formula is 2 to 4 per cent too heavy for stars like the Sun and up to 8 per cent too light for the faint ones, and that cancels in these pairs. The Sun says the same: the formula gives it 1.04.

**WPD3's test once with this scale, shown without a word:** ceiling **1.20** times Newton's pull, misfit **28.6 / 37.7** (line 9). With the formula it was 1.21 and 26.9 / 35.6; with Gaia's binaries 1.29 and 13.7 / 21.7. The law asks for about 1.33 / 1.40.

## What changes
- **The softer reading of WPD3 loses most of its ground.** It rested on Gaia's binaries alone. The eclipsing ones, whose masses are better measured, do not follow them. **Quote 1.20 to 1.21, and name 1.29 as what Gaia's own binaries would give.**
- Part A's hint of masses 2 to 10 per cent lighter for bright stars fits the 2 to 4 per cent seen here. It does not need Gaia's 7 to 13.
- WPD4 was not run with this scale; the rules did not ask for it. The mean scale is within 1 per cent of the formula's, so its first column (our formula) is the nearer one.
- No new vote: the same pairs. Newton is what form B predicts here, so this is no win for it.

## Limits
- **Why Gaia's binaries weigh less** was open here. Answered later the same day: the poorly measured ones do, the well-measured ones agree with this page ([WPD6](../WPD6_why_gaias_binaries_weigh_less/RESULT.md)). **Corrected the same day: that explanation does not hold, the cause is open, and with a set that had been left out the joined number is 3.8 / 4.5 (3.0 to 4.5 by choices); see the top of WPD6's page.**
- M_G here comes from listed luminosities and temperatures, not from Gaia's own light. A shift in the temperature scale moves it. The error of 0.011 holds scatter only, not that.
- Small stars in close eclipsing pairs are often puffed up and cool, which can make them look too heavy for their light. That touches the bins fainter than M_G 7, where many periods are short. The row on periods has only 7 stars from 7 to 8 and one fainter.
- A lot chosen by eclipses is not the stars of wide pairs. No star fainter than M_G 8.5 is tested.
- Beside, not in the rules: with missing luminosities filled in from radius and temperature (208 stars) the mean is 1.006.
- Checked for damage (`check_b.out`): one system, CD-27 2812, has swapped columns in the catalogue; the limits on temperature drop it.

Files: `line_bright.out`, `line_faint.out`, `read_bright.out`, `read_faint.out`, `afterwards.py`, `afterwards.out`; part B: `eclipsing.py`, `check_b.out`, `read_b.out`, `wpd3_b.out`. The catalogue stays outside the repository.
