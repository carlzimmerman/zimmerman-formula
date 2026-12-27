# WBM27 result: companions near their star are heavier than the old rule, not enough for a word; the wide-pair reading becomes 0.30 / 0.24 of the law's boost and still LEANS NEWTON

2026-12-26. Rules first (7f64c1da90). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; **form B predicts Newton for wide pairs, so Newton is no win for it.** No motion of a wide pair was read.

## 1. The count

Near the Sun (70 pc) Gaia DR4 shows many companions as stars of their own. Stars of 0.4 to 1.0 suns; S is the share of companions (a tenth of the star's mass and up) with over half its mass.

| separation, au | companions | S by the law q^g | g | second program, blind |
|---|---|---|---|---|
| **25 to 100** | 376 | **0.56 +- 0.11** (counts alone 0.03) | -0.12 | 0.56; counted 0.55 +- 0.10 |
| 100 to 200 | 699 | 0.49 +- 0.02 | -0.38 | 0.49 |
| 200 to 500 | 939 | 0.43 +- 0.02 | -0.57 | 0.42 |
| 500 to 1,000 | 563 | 0.44 +- 0.02 | -0.55 | 0.43 |

**Word: CANNOT TELL, FRAGILE** (both programs). The old rule foretold 0.35 (1.9 errors away; 2.1 in the second program), [WBM23](../WBM23_how_heavy_are_the_hidden_stars/RESULT.md)'s one law 0.59 (0.3 away). Most of the error is the row that makes companions 10 per cent heavier or lighter, which I had put into the rules, and the 70 companions 2 arcsec or more away (0.43).

- **Close companions are heavier than far ones:** S falls by 0.11 from 25-100 to 100-500 au, 3.5 errors by the counts alone. A fault in the masses would move both much alike; if one counts it as if it struck each by itself, 0.9 errors are left (second program).
- **The old rule was at its limit.** Its slope of -0.9 sat on the edge its fit was allowed (WBM20) and nobody had noticed. Here even 100 to 500 au asks for -0.50 +- 0.06 (0.23 with the masses).
- Stars of 0.2 to 0.4 suns have heavier companions still (0.79 +- 0.03).

**Checks.** K1 passes (planted laws back within 0.006). K3 passes (1.2 errors). **K2 fails** in both programs: the simple law does not describe the counts (chance 0.001): too few at 0.1 to 0.3, too many at 0.3 to 0.5. The rules then ask for a direct count. No star here shows a companion under 0.17 of its mass, so it can only be made over 0.2: **0.60 +- 0.07, where the old rule foretells 0.47 and WBM23's 0.65.** (My first two versions of that count failed their own test and were thrown away, see `wbm27_count.py`.)

**A trap for others:** under 1.2 arcsec Gaia lists 10 to 100 times more neighbours "at another distance" than chance allows. Those are companions with wrong distances. A count that asks for equal distances loses them.

## 2. What it does to the reading

WBM23 had put one law on all separations. Now three zones: under 30 au WBM23's own row (g +0.62), 30 to 100 au -0.12, over 100 au -0.50. 24 made-up skies for each truth and footing, no real pair read:

| share of the law's boost (0 Newton, 1 the law) | canonical | alt | errors from Newton | from the law |
|---|---|---|---|---|
| WBM21 A1 as it stands | 0.26 +- 0.29 | 0.21 +- 0.25 | 0.9 / 0.9 | 2.6 / 3.2 |
| WBM23, one law everywhere | 0.34 +- 0.25 | 0.28 +- 0.22 | 1.3 / 1.3 | 2.7 / 3.3 |
| **way 1, three zones** | **0.30 +- 0.25** | **0.24 +- 0.22** | 1.2 / 1.1 | 2.8 / 3.5 |
| way 2, three zones | 0.28 +- 0.27 | 0.22 +- 0.23 | 1.1 / 0.9 | 2.7 / 3.3 |
| way 1 and WBM24's step | 0.35 +- 0.25 | 0.29 +- 0.22 | 1.4 / 1.3 | 2.6 / 3.3 |

**LEANS NEWTON in every line.** This replaces WBM23's line under A1. It is **not a new vote**: the pairs are A1's, and A1 was made after the fact. The weights themselves now add only 0.01 to the error; what is left is the number of pairs, how many tight companions slip through (WBM24), and how the hidden stars are sorted.

## 3. What can still fool it

Companions that are double themselves look heavier. Under 30 au the law rests on 59 companions of older surveys. The stars counted here are any stars; those of our wide pairs all have a distant partner, and may have other companions. Guess beforehand: S 0.46, BETWEEN, 0.31 / 0.26. The reading was right, the word was not.

## 4. Files

`wbm27_sight.py` (how close Gaia shows a second star, `sight.out`), `wbm27_pairs.py`, `wbm27_read.py` (`known.out`, `read.out`), `wbm27_count.py` (`count.out`), `wbm27_sky.py` (`law.out`, `sum.out`), `queue27.sh`; `second_program/SECOND.md`.
