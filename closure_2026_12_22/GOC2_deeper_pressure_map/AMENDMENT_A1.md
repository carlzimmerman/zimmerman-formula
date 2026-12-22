# GOC2 amendment A1, committed alone before any cluster is read from the map

Settled on empty sky and mocks only (`goc2_mask.out`, `goc2_geometry.out`, `goc2_weights.out`, `goc2_checks.out`). No ring mean, stack or share of any cluster has been read. One picture of the map's local scatter, with some catalogue positions marked, was drawn to find the painted-over sources. The word rule, the variations and my guess stay as frozen.

1. **Pixels that count.** The map fades out along its border: its small-scale scatter is a fifth of the usual at 20 arcmin from the nearest empty pixel, 73 % at 60, 97 % at 100. A pixel counts if it lies more than 100 arcmin inside. Painted-over sources show as smooth patches: scatter below 0.55 of the usual over more than 10 square arcmin, widened by 2 arcmin; 170 patches, 0.2 % of the sky. Smaller ones cannot be recognised; the variation without the rings inside 0.5 R500 covers what they could do at a cluster's centre. 1,540 square degrees remain, with **322 graded clusters (164 light, 158 medium)** and **144 heavy ones**. 86 of the graded ones lie south of Dec -61.
2. **Weights of the rings.** The frozen text did not say how the 15 rings are weighted in the fit. GOC1 took their covariance from the resamplings of the clusters themselves. On this map's empty sky that fails: the true scatter of s_out is 1.3 to 1.6 times the quoted error, and a planted 0.76 comes back as 0.83 (heavy: 0.56 as 0.64), because 100 effective clusters (40 heavy) are too few for 15 rings. The weights now come from empty places: 18 per cluster (8 at random, 10 with the whole pattern of clusters turned to other sky), plus a 40 % scatter of every gas shell. Errors still come from 1,000 resamplings of whole clusters. Planted 0.76, 0.41 and 0.30 now come back within 0.01 on 200 mocks (0.76 as 0.79 on the 18 sets alone); the scatter over the 18 sets is 1.1 to 1.3 times the quoted error, where chance allows +- 0.2; clusters that share sky change the error on s_out by less than 5 %. No factor is put on the errors. GOC1's fit used the old weights, so its 0.76 +- 0.08 may be somewhat high and its error too small. Not checked here.
3. **Power.** If gas was lost from the inside (0.41 inside, 0.76 outside), S is expected at **3.7 sigma**, above the 2.5 that NO POWER asks for. The test counts.

| truth (graded sample) | SHORT ONLY INSIDE | UNDECIDED | SHORT OUTSIDE TOO |
|---|---|---|---|
| lost gas: 0.41 inside, 0.76 outside | 65 % | 34 % | 0 % |
| the same, if real errors are 1.5 times larger, as GOC1 found on its map | 26 % | 73 % | 1 % |
| never had it: 0.41, 0.41 | 0 % | 4 % | 95 % |
| the law's own pull: 0.41, 0.30 | 0 % | 0 % | 100 % |

4. **Wording made exact.** "More than 5 sigma off" is GOC1's rule: a ring mean more than 5 robust standard deviations from the stack, in any ring. "The 5 that raise S most" are those whose removal lowers S most. Check 4 compares the size of the heavy clusters' signal in the rings out to 2.25 R500 on both maps, each against one fixed template with its own beam, with the same clusters and weights. Check 5 uses the same resamplings for both halves. "Nothing" in check 6 means within 3 sigma of 0.
5. **Printed, no word:** S of the graded sample less S of the heavy clusters.
