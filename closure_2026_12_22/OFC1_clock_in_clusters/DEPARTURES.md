# OFC1: what the frozen page left open, and how it was settled before any real D or beta was computed

2026-12-22. Written after checks (a) to (c) on planted clusters and before the first real number. Where there was a choice, the one kinder to the clock.

**A weakness of P1, seen in the checks and not repaired.** Twelve planted NFW halos of concentration 4, with the real gas and stars, give a mean kindest D of only 0.43 +- 0.21 = 2.1 errors (canonical; the alt line is in `ofc1_checks.out`), because the page lets every halo end at 0.3 Mpc, and all twelve take that edge. The same halos with the edge at R500 give 3.3. So **P1 as frozen reads WINDOW even for halos that cannot be standing clocks**, and WINDOW from P1 must not be read as support. The words stay as frozen. Three rows without a vote were added before the real run to show it: edge at R500; edge outside the radius that holds half of the cold mass found inside R200; edge where mu falls in the galaxies' window. P2 does not have this weakness: the same NFW halos would give beta +0.64, 9 errors.

1. **Kindest edge.** "Smallest D, not below 0": if D(R) passes through 0 the edge is the R nearest to 0, D = 0 and mu is read there. If D is positive everywhere, the R of the smallest D. Never negative.
2. **M_c(R) <= 0.** That R is left out. M_c at the core radius <= 0 counts as D = 0.
3. **Errors along the radius.** The files do not say how they go together. Two readings per cluster: one common factor for the whole profile, and errors alike over a factor 2 in radius. The **larger** error of D counts (kind). Mass errors are factors (log-normal), so mass stays positive. P2 uses the second reading, in the real clusters and in the 1,000 samples.
4. **Error of the mean.** The larger of the listed errors and the scatter between clusters, then 0.2 added in quadrature (kind). A cluster's "own error" also contains the common 0.2 (kind); the count without it is printed.
5. **Smaller samples.** "9 of 12" becomes three quarters, rounded up: 9 of 11, 6 of 7.
6. **Gas and stars beyond their last radius** are held at the last value: less ordinary matter, more cold mass outside, smaller D (kind). Row without a vote: gas continued by its last slope.
7. **Gas radii.** The json R500 is the unit, as asked. But the NFW masses stand in both files, and they agree to 0.1 per cent only with the R500 of the file header (json: 1.3 to 3 per cent off for A2029, A2319, A644). So the header value is the true unit there. Row without a vote.
8. **Slope of the cold density.** ln M_c is fitted by a cubic in ln r over a factor 1.5 each side; density and slope come from that one fit. Outermost radius where the density passes the stated value. In planted clusters Q comes back within 1.1 per cent.
9. **Cluster mass in P2** is M500 of the json table, with the listed relative error of the NFW mass there; plain unweighted line of ln Q on ln M500. Row without a vote: M200.
10. **The 1,000 samples of P2.** Twelve planted halos round the real gas and stars share rho = rho1 (exp(psi/s) - 1); the real errors of mass, gas, stars and M500 are laid on. Error of beta = scatter of the 1,000 slopes. The error from the scatter of the real clusters round their own line is printed beside it (it has no vote on the page).
11. **Core mass 20 per cent lower:** the measured mass at the core radius times 0.8, the pull elsewhere untouched (kind). Voted on P1 only, since P2 is read outside the core.
12. **CLASH.** Log-log between the points, pull held inside the first. Errors independent from point to point. The common 0.2 is kept in for lensing too (kind); the number without it is printed. "Disagree" = mean D below 3 errors. Where the last radius is 200 kpc the test has almost no reach; those measured to 600 kpc are printed apart. P2: densities of the shells between points; mass M500 of Umetsu and others 2016, already on disk.
13. **If falling:** speed of free fall from R200 to 100 kpc; time to double = cold mass over inflow.
14. **Sabotage (d):** the real mass profile is replaced by the standing halo of mu 3.2 with the same mass inside R500.

information only; adopts nothing; changes no gate word

**Seen before the real run.** After the programs and the text above were finished, and before the first real number, I read `ADDENDUM_A1.md`, which quotes the blind program's words and mean D. Neither the programs nor any choice above was changed afterwards; the hashes of the commit that holds this file fix them. The addendum's Q1 and Q2 are not computed by these programs.
