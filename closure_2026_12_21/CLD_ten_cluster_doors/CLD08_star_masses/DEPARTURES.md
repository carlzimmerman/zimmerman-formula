# CLD08: departures from PLAN.md

"Before" / "after" say whether the number it touches had been seen when the change was made. None of them changes the graded numbers of the parts; 1 changes the words.

1. **The words.** After. PLAN.md's number rule prints (a) OVERCOUNTED and the sum HOLDS (error 0.099 against a line at 0.100). Known answer 2 failed, so neither word is claimed: both are reported as NO POWER. This is the stricter reading, not a rescue.
2. **Known answer 2, centrals.** The first three clusters (Kravtsov) showed that true central galaxies can be absent from the table. The LoCuSS part was then written so that a central below 0.32 of Akino's central relation is replaced by that relation. Before the LoCuSS numbers, after Kravtsov's. It touches
   2 of 8 clusters (A1835, A2204) and moves them up, toward a pass; the check failed all the same.
3. **Known answer 2, positions.** LoCuSS positions were typed from memory, not read from a file. Before.
4. **Known answer 2, coverage.** Kravtsov's three clusters have part of their background ring outside the DESI footprint. Kept, as planned, and disclosed. Before.
5. **`cld08_lost.py`.** After. Written to test the low count as hard as a pass: KiDS galaxies against the table, a count from KiDS photometric redshifts, the leftover of the random positions split into central and satellites, low centrals refilled, light per richness member, the same band as LoCuSS, the Siena atlas.
   No graded number is taken from it.
6. **Mutation.** The planned test has two halves. Below 5 %: met (1.0 %). Zero within 2 errors: missed (3.0 errors). The later split (5) uses a second random set.
7. **Rows.** Three lines were added after the joint fit was seen: the error widened by the known answer's miss, the count raised by that miss, and the star change of (b) + (c) alone per row. `shifts_without_count.json` was added at the same time. `shifts.json` is the planned one.
8. **Curve for the rows outside KiDS.** Drawn through the stored cells at stars x 1 and x 1.5 with the planned curvature; the cell at x 1.78 is used as a check (off by at most 0.005 dex) instead of being fitted. Before.
9. **(c).** PLAN.md prints +0.044; the formula in it, lg(1.18 / 1.07), gives +0.042, which the rows use. Before.
10. **Siena atlas.** Only half done: magnitudes of matched centrals compared, without correcting the atlas for dust in the Milky Way and without redshifts for the brighter atlas galaxies near 24 clusters.
11. A line that wrote a scratch file of central positions was removed from `cld08_count.py` at the end; the rerun output is identical.
