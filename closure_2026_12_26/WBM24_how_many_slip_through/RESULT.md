# WBM24 result: known tight companions show how hidden stars leave our lists. The first count failed a check; the corrected one gives KEEP' = 0.62 +- 0.19, above the 0.25 we had used

2026-12-26. Rules first (1c28ac560e; addendum A1, 6a4a8b3e99). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. The question

The wide-pair reading needs the share of companions at 3 to 100 au that are still in our lists although Gaia's marks do not show them, beyond what our model says. It was set to 0.25 by hand. Here it is counted on companions that others found: systems of the Multiple Star Catalog with a wide partner 2 to 30 thousand au away, without those that were found by Gaia's own signs.

## 2. The answer

- **First count: NOT MEASURED.** 0.13 +- 0.09, but only 33 per cent of the control pairs were in the list where 40 were asked for.
- **Corrected count (addendum A1): KEEP' = 0.62 +- 0.19, all checks met.** Of 317 known tight companions 126 pass the rules of the pair finder, and 17 of those carry no mark.
- The correction was made after the first count was seen. It is one, not a choice among several.

| companions | KEEP' |
|---|---|
| all, 3 to 100 au | 0.62 +- 0.19 |
| 3 to 10 / 10 to 30 / 30 to 100 au | 1.59 +- 0.98 / 0.46 +- 0.22 / 0.53 +- 0.21 |
| nearer than 75 pc / farther | 1.28 +- 0.65 / **0.38 +- 0.14** |
| second way (check K4') | 0.23 +- 0.15 |

**Our own stars are farther still (middle near 250 pc), so the row for far stars is the one closest to them, and it does not contradict 0.25.** The second way lies 1.6 errors below the first. What can be said is that the old number was not too high.

## 3. What was learned

- **Our guess at the reason for the losses was wrong for these stars.** The rules page of WBM20 guessed that Gaia gives many blended stars no parallax. In our star table stars with a tight companion are as common as the controls (302 of 352; 75 of 95).
- **They go at the motion rule.** The pair finder asks for a motion that a bound pair can have. 25 per cent of the stars with a tight companion pass it, 79 per cent of the controls (both among those that pass all other rules). The hidden star swings its host, and the wide pair looks unbound.
- **The model foresaw that, but too mildly.** It lets 47 per cent of the tight ones pass and 97 per cent of the controls: a ratio of 0.48, seen 0.32 +- 0.06, 2.9 errors lower. So real hidden stars kick harder than told, at least for these bright, near stars. [WBM23](../WBM23_how_heavy_are_the_hidden_stars/FROZEN_CRITERIA.md) finds the same from their weights.
- **A wide-pair list that keeps only slow pairs has thrown out most of its hidden companions, and with them pairs that are fast for good reason.** The made-up skies must carry the same rule. Ours do.

## 4. What it does to the reading

KEEP' lies beyond the rows on record (0.10, 0.25, 0.40). By the rules the nearest one is given, as a limit: with 0.40 the share of the law's boost is 0.31 / 0.26 (canonical / alt) in place of 0.26 / 0.21. The word does not change by this alone. The old error piece is kept, because the two ways of counting do not agree well enough to make it smaller. The line together with WBM23 is on that page.

## 5. Limits

- 17 stars decide it. The catalogue's stars are nearer and brighter than ours.
- The test class (companions at 300 to 2,000 au) could hardly fail: one star was expected there.
- The frozen page said that no real speed would be read. The diagnosis and A1 count how many of these catalogue pairs pass the motion rule. No reading was made with it.
- V magnitudes stand for G, since stars outside the list have no G at hand.

## 6. Files

`wbm24_count.py` (`count.out`), `wbm24_why.py` (`why.out`), `wbm24_a1.py` (`a1.out`). Star tables stay outside the repository.
