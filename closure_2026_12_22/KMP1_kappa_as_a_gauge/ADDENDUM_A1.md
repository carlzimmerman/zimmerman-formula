# KMP1 addendum A1: the controls failed as frozen; what is changed before the real count

2026-12-22. Written and committed before any real miss was counted by place. Only shuffled and made-up misses were seen (`kmp1_check_first.out`, `kmp1_check.out`).

**What failed.** Section 7 asked for a planted field of 0.05 dex to be found in 18 of 20 and a planted tilt of 0.04 dex in 18 of 20. Found: 12 and 15. By the letter: CANNOT TELL at those sizes, and that stays so.

**Why.** (1) A single disc scatters by 0.30 dex in the reading, with long tails, more than the hand estimate took. (2) A flaw: the misses are lopsided, so after the robust fit their mean is not zero and every step of separation carried a constant that only added noise.

**Changes.** (1) The mean miss is taken out within each group of like distance and camera, the same groups the shuffles use. (2) The program names the size it finds in at least 54 of 60 trials; the lane speaks only of patterns that large: **0.06 dex for neighbours (15 per cent in kappa), 0.07 dex for a tilt (17 per cent)**. If the committed check gives a larger size, the larger one counts.

**Not changed.** Discs, cuts, steps, pass lines, the cut at 3 spreads (2.5 would do better on made-up data and stays variant v6), words. SAME EVERYWHERE now means: no pattern of the sizes just named. Limits are printed as before.

**A slip in the rules.** Section 3 of the questions says log(1 + number) with number already over its mean, so a mean place reads log 2, not 0. It is counted as written; the plain log of the number over its mean (with half a galaxy added) stands beside it, without a word.
