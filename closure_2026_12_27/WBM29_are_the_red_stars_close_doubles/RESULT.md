# WBM29 result: by the rules CANNOT TELL, because half of the bright stars have aged. Found afterwards: among those that have not, the too red ones are close doubles, about 2 in 100, not 10

2026-12-27. Rules first (6a8cdb7633). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. One program. No motion of a pair was read; this is about hidden stars, not gravity.

## 1. The word: CANNOT TELL

Bright stars (6,864, one of a pair each) in three classes by the scatter of their own line-of-sight speed. t = share that is too red the way a close companion makes a star red.

| | quiet (5,731) | middle (860) | noisy (273) | all bright |
|---|---|---|---|---|
| **t** | **0.116 +- 0.115** | 0.108 +- 0.028 | 0.813 +- 0.079 | 0.142 |

Nearly all of the error of the first number is the spread of the rows: 0.05 to 0.28. The three lists alone give 0.00, 0.50 and 0.46. No row changes the word.

- **C1, the sign works:** passed. Noisy stars are far redder than quiet ones, by 5 errors with the rows counted (9 without).
- **C2, the program:** passed. Planted 0 and 0.10 come back 0.003 and 0.105.
- **C3:** passed. One t for all gives 0.102 and phi 0.55, WBM26's numbers.
- **My guess** was 0.04 for the quiet ones. The main number says 0.12, the clean stars below 0.00. Wrong either way.

## 2. Found afterwards, no vote: why, and what the clean stars say

**Ageing.** A star that has begun to leave the main sequence is redder than its brightness allows, and its fainter partner is not. The model books that as a companion. For quiet bright stars t is 0.95 (the edge of what the fit allows) above MG 3.5, 0.36 at 3.5 to 4, 0.13 at 4 to 4.5, and **0.000 beyond 4.5**.

**Bright stars beyond MG 4.5, which have not aged (1,492):**

| quiet (1,251) | middle (210) | noisy (31) | all |
|---|---|---|---|
| **0.000, below 0.01** (0.01 costs 5.8 in ln L) | 0.028 +- 0.021 | 0.81 +- 0.11 | **0.021 +- 0.005** |

**So there the red stars are close doubles.** None of the quiet ones is too red, 8 in 10 of the noisy ones are. That is the clean separation the lane was made for, on a cut chosen after the fact.

**The sign has the right size.** 114 double-lined stars with a measured light ratio (Gaia) are seen 0.159 too red where the model asks for 0.140; the middle of seen minus expected is 0.004 +- 0.007, the slope 0.99 +- 0.11.

**What it does to the count of hidden stars.** phi is how many of A1's hidden stars the colours see (1 all, 0 none). Pairs with both stars at MG 4.5 to 8, three-zone weights, canonical (alt gives the same fitted rows; the held row was run on canonical only):

| | near (830 pairs) | far (4,291) | never used (2,404) |
|---|---|---|---|
| t fitted | 0.025 +- 0.007 | 0.061 +- 0.006 | 0.094 +- 0.009 |
| phi with it | 0.18 +- 0.22 | 0.32 +- 0.10 | 0.18 +- 0.05 |
| phi with t held at 0.021 | 0.30 +- 0.23 | 0.94 +- 0.09 | 0.65 +- 0.05 |
| what holding t costs in ln L | 0.1 | 46 | 66 |

- **The near list agrees with the bright stars** (0.025 against 0.021). There the colours see fewer hidden stars than A1 asks for: 2 to 4 errors short of all of them, on 830 pairs. If t is 0.011 instead, phi is 0.65.
- **In the farther lists something more reddens stars.** Close doubles do not become three times as common with distance. This extra redness follows neither the noisy speeds nor A1's chances. Dust and blended light are the suspects; not tested. phi there runs from 0.2 to 0.9 with what one assumes, so **the far lists' colours cannot count A1's hidden stars.**

## 3. What it changes

- **WBM26's 10 per cent was no count of companions.** It was close doubles (about 2 in 100), aged stars, and something that grows with distance. Its phi of about a half falls with it as a number for the whole sample.
- **What stays of the doubt about A1:** in the near, clean pairs the colours still see fewer hidden stars than the motions ask for. If that is right, A1 takes off too much and our 0.3 of the boost would be too low. It is a hint on 830 pairs, found after the fact.
- Nothing is read again. The line stays 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost, LEANS NEWTON, FRAGILE.

**What it cannot say.** Light companions (under about 0.45 of the star's mass) do not redden a star; phi rests on the heavier ones and the assumed shape of the rest. 31 noisy stars carry the "8 in 10". Pairs that Gaia solved as doubles are not in the lists, so 2 in 100 is what is left after that, not the share among all stars.

## 4. Files

`wbm29.py` (prep, parts, made, read), `wbm29_after.py` (all of section 2), `read.out`, `made_0.out`, `made_1.out`, `after*.out`, `prep_counts.out`, `wbm29.json`. Star tables stay outside the repository. To run: `prep`, then `queue29.sh`, then `read`; WBM26's weights must be there.
