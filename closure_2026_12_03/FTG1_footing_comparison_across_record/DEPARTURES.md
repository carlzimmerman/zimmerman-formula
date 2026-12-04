# FTG1 DEPARTURES (append-only)

Criteria: `FROZEN_CRITERIA.md`, committed alone first (5c4c98b27f).

## D1 (2026-12-03): block B's failing-row test uses the per-probe chi2 sum

Section 4.3 tests each block's better footing for p < 0.01 at its degrees of freedom (B: 49). DR4MJ1 prints J3 only as
Delta (chi2_halo - chi2_formB) at four R0 values and as Bayes factors; it does not print J3's own chi2 for form B. The
script uses the sum of the per-probe profile values chi2_F(C) + chi2_F(K) + chi2_F(O) (17.32 alt, 18.60 canonical) in
its place. At 49 degrees of freedom p is about 1 either way, so no rescale applies and block B's value (+1.447) is the
same under any plausible joint chi2. Block B's Delta chi2 itself is the frozen one (mean over the four printed R0 of
Delta_alt - Delta_canonical).

## Note (not a departure): the 1-D reductions used by the twins

As frozen, the twins reduce block B with D_B from KDR4's total sigma and block D with D_D from the audit output's group z
values, which are printed to one decimal (D_D = 1.606). These are approximations of the two blocks' real separations,
stated in the criteria; the tallies themselves use the lanes' own Delta chi2.
