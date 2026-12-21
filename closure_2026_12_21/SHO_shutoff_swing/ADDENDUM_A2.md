# SHO addendum A2 (2026-12-21): round 2, registered before any fit

Committed alone, after SHO3 reported (ten candidates, all MISS) and before any number of this round. Trials so far: 10.

## What died, and the premise changed

SHO3's best candidate C2 (detailed balance) has nu = 1/(1 - e^(-sqrt s)), s = gN/a0, kappa = 0.984, too large. The premise
that fixes its number is the Einstein relation (stimulated and spontaneous parts have equal strength). Round 2 changes that
premise only:

    nu(s) = 1 + a / (e^(a sqrt s) - 1),   0 < a <= 2,   Delta = 4 pi^4 / (15 a^3),   kappa = sqrt(30/pi^3) a^(3/2)

a = 1 is C2, a = 2 is C3. Not blind: it was seen after unblinding that kappa = 1/2 needs a = 0.637 and the window 0.47 to
0.71 needs a = 0.611 to 0.804. The number 2/pi = 0.6366 is a coincidence found by solving for a. It is not a candidate.

## M1 (lane SHO7): the family as a test

The same a sets the shape of rotation curves at s of order 1 (nu -> 1/sqrt s + 1 - a/2) and, through the offset reading,
kappa. So (a, a0) fitted to galaxies must satisfy

    a0 / (c sqrt(G rho)) = sqrt(30/pi^3) a^(3/2)          (R1)

with rho the dark-energy density (canonical) or the critical density (alt); footings never pooled. Nothing is tuned: a and
a0 are both measured from the rotation curves, rho from cosmology.

- **Primary statistic:** the fitted (a, log10 a0) with their covariance, stellar mass-to-light, distance and inclination
  marginalised with the usual SPARC priors, galaxies resampled whole. T = log10 of left side minus log10 of right side.
- **Words:** R1-HOLDS if |T| < 2 sigma_T and sigma_T <= 0.05 dex; R1-FAILS if |T| >= 3 sigma_T; else R1-UNDECIDED. sigma_T
  includes a systematic part from the mass-to-light prior centre (0.5 and 0.6 at 3.6 micron) and from the choice of error
  floor.
- HOLDS would not be a derivation of 1/2: nothing fixes a. It would mean one measured number replaces another and the two
  agree, which is a test the offset reading could have failed.
- **Controls:** mocks made with a = 1 and with a = 0.637 must be recovered without bias above 1 sigma; a mutation with a
  wrong exponent in R1 must be caught by the mocks.
- **Second families, declared now, same test, reported beside the primary and never in place of it:**
  F2: nu = (1 - e^(-s^(d/2)))^(-1/d); F3: mu = x/(1+x^n)^(1/n) with n > 2 where Delta is finite, else kappa = 0;
  F4: the simple law with a smooth end, 1 - mu = e^(-(x/X)^2)/(1+x). If families disagree on whether R1 holds, the primary
  word stands and the disagreement is stated in the first line.
- **Shape-free bound:** 1 - mu >= 0 gives Delta >= Delta(x < x_max), so kappa <= sqrt(8 pi / Delta(x < x_max)). Report this
  upper bound on kappa with the largest x_max at which the data themselves constrain 1 - mu.

## M2: what would fix a

Not started. Candidate premises for a are written down only after SHO2 and SHO6 report, in a further addendum.
