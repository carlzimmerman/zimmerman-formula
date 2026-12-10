# KSD1 departures

## D1 (committed alone, after the criteria commit 4710d6c3c3, before any graded number was seen)

**What.** The frozen C_N reads Lambda_N = 2 G M_b(<r) / [r (w^2 + c_K^2)] >= 1. Read alone it contradicts the frozen
input A6 (KFR1 limits: a body slower than c_K carries its hedgehog at every radius) and the frozen MUTATE m1 (c_K ->
1000 km/s "every body subsonic: the criterion grants binaries, Pal 4 and the Sun an own clock"): a larger c_K makes
Lambda_N smaller, not larger. So the criterion is applied as A6 + C_N:

- **own clock at every radius if Mach = w / c_K < 1** (A6, the subsonic branch);
- otherwise own clock at r iff Lambda_N(r) >= 1 (A3, A4, the hypersonic capture radius), C_E as the generous tier.

**Why.** The criteria list A6 as an input and freeze m1 on its subsonic reading; the formula omitted that branch. Found
while writing the dSph script; the card run in progress uses c_K 0.834 / 0.895 km/s, where every moving body is
hypersonic (Mach >= 56 for Pal 4 at 50 km/s) and every v = 0 body has Mach 0 with Lambda_N -> 2 G M / (r c_K^2), so
no main-run object changes branch. The card script gets the Mach test before MUTATE m1 is run.

**Effect on words.** None expected in the main run (stated before the numbers); m1 becomes able to bite as frozen.
