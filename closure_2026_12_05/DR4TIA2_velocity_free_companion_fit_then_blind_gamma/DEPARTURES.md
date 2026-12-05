# DR4TIA2 departures (append-only; each entry committed alone before it is used)

POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-05, after the criteria commit 825cdced1c, before any bank mock; two smoke mocks seen)

**Seen:** two smoke mocks of the fit half, run to test the simulator (velocity-free; no sky, no gamma): sf 0 (chi2 1,079) and
the record's central population (sf 1, muP 5.03, sdP 2.28, gq 0, lgain 0; chi2 2,345). At the central population:
RUWE >= 1.4 shares 0.007-0.014 against the real 0.046-0.070; astrometric listing 0.052-0.069 against 0.054-0.181; ipd > 2
0.052-0.072 against 0.005-0.013; S > 3 0.075 against 0.094; ridge >= 0.35 / 0.75: 0.172 / 0.035 against 0.212 / 0.095.

**Why the change:** the listing threshold D_N = 0.182 (H4) sits at a RUWE of about sqrt(1.18) = 1.09, so in the frozen model
nearly every companion that lifts RUWE above 1.4 is also listed, and 74 % of listed stars lose their RUWE (replacement). The
real candidates keep 5-7 % of stars at RUWE >= 1.4 with single-star astrometry and no listing. With one gain factor moving
RUWE and listing together, no population in the family can separate them: the frozen detector ties the listing threshold to a
calibration (H4's, tuned with the central population on field stars) that this lane's own data contradict. Likewise the ipd
rule is the record's H4 rule, which DR4RW1 could not calibrate below 1.5 arcsec (the criteria say so).

**Change (two detector nuisances, priors stated now; the population family is unchanged):**
1. lDN: log10 of a factor on the listing threshold D_N, uniform on [-1, 1.5] (D_N from 0.018 to 5.8), separate from lgain.
2. eps_ipd: the probability that a companion inside the H4 ipd window (0.15 <= rho < 1.2 arcsec, G2 - G < 4) raises
   ipd_frac_multi_peak above 2; uniform on [0, 1] (the frozen rule is eps_ipd = 1).

Everything else in sections 3-5 is unchanged: the sampler now works in 7 dimensions (same round sizes and seeds); the known
answers add lDN = 0, eps_ipd = 1 (KA1) and lDN = 0.5, eps_ipd = 0.3 (KA2) and are judged, as frozen, on sf, muP and gq; the
stage-3 skies use the drawn lDN and eps_ipd with the rest of the detector. In the sensitivity table (section 3) ipd is
reported at eps_ipd = 1 and not counted, and the listing signal uses D_N (lDN = 0) as frozen; the same table is also printed
at the posterior means of lgain and lDN (information). The degeneracies this adds (fraction against gain and threshold;
ipd efficiency against the companions at 0.15-1.2 arcsec) are reported with the posterior.
