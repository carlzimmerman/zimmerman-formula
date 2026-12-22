# MFG1, blind second program: plan

2026-12-22. Committed alone, before any program of this folder and before any number was computed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are
FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), never pooled.

## What was read and what was not

Read: MFG1's `FROZEN_CRITERIA.md` and `mfg_sample_blind.json` (brightness, colour, galaxy mass and size); SSC1's `FROZEN_CRITERIA.md` and `README.md`. Not opened: any program, calibration
file or run of MFG1 or SSC1, and any distance of a cluster from its galaxy's middle.
**Not blind on one point:** the criteria say that in the main program's long simulations a cluster under L goes nearly all the way in when the galaxy has the usual profile, and stops short only
in a galaxy with a flat middle. My stalling rule below was written after reading that. Two brackets (full stalling, none) are carried for this reason.

## Method: slow change of whole orbits, no simulation, no tuned factor

1. **Galaxy.** Stars: Sersic 0.8, deprojected exactly (Abel integral), units of the half-light radius. Total pull g = (gN + sqrt(gN^2 + 4 a0 gN))/2 in all three worlds. In H the halo is the
   mass that gives g - gN with Newton's law.
2. **Speeds of the material** that makes the wake (stars in L and S; stars and halo in H): isotropic phase-space density by Eddington's inversion in the total pull. No Maxwellian.
3. **Friction** at each point of an orbit: Chandrasekhar's integral written as a sum over the directions k of the wake,
   a = -2 G^2 m Int dlnb Int dOmega_k k E(b,k)^2 |dF/du|(k.v), with F the distribution of the material's speed along k. For Newton (E = 1) this is the usual
   formula: only material slower than the cluster counts. S and H use E = 1.
4. **L.** E is the linearised law around the galaxy's own pull, in the QUMOND form that the criteria name: E = nu(y) [1 + K (k.g)^2], K = dln nu/dln y, y = gN/a0. It enters squared: once because
   the cluster bends the stars' paths more strongly, once because the wake pulls back more strongly. Close to the cluster its own field rules and the law is nearly Newton: y is
   then sqrt(y_galaxy^2 + y_cluster(b)^2) and K is reduced by (y_galaxy/y)^2. So E is not one number; it is averaged over the distances b. The AQUAL form 1/[mu (1 + L (k.g)^2)] is compared
   as a check, not used. The own pull of the wake on itself is left out in all worlds.
5. **Orbits.** Energy and angular momentum of a cluster change slowly; both rates are averaged over the radial period on a grid of orbits, and the two equations are followed for 10 Gyr. The final
   projected distance of an orbit is worked out from the time spent at each radius. No random numbers enter the forecast.
6. **Start.** Clusters: projected exponential disc law (Sersic 1) with half of them inside s galaxy half-light radii, isotropic, in balance in the total pull. s in {1, 1.5, 2, 3, 4.5, 6.5}.
7. **Blur.** Averages over the errors of the galaxy's mass and radius (Gaussian in the logarithm, sizes from the sample file; the measured ratio uses the catalogue radius), then the
   centring error of 0.1 catalogue radii along each axis.
8. **Field.** ACS (Georgiev): a square of 202 arcsec centred on the galaxy. WFPC2 (Sharina): three chips of 80 arcsec in an L and one of 36, the galaxy in the middle of chip WF3. The share of a
   circle that lies inside the field weights the forecast. It is never set below 0.02 inside 1.5 times the outermost corner, so that a wrong pointing cannot rule out a cluster by itself.

## Coulomb logarithm, from physics, before any number

ln(Lambda) = 0.5 ln(1 + (bmax/bmin)^2), the integral of b db/(b^2 + bmin^2).
- bmax = the smaller of r and rho/|grad rho| of the material that makes the wake: beyond that the material is not uniform. (The choice of Petts, Gualandris and Read 2015.)
- bmin = the larger of the cluster's half-mass radius, 4 pc, and G m/(v^2 + sigma^2), sigma from the isotropic Jeans equation.
- In L the same integral carries E(b)^2.
- **Brackets:** the whole friction x 0.67 and x 1.5 (the criteria's own variation).

## Middle

- Material faster than the cluster gives nothing (item 3). In the core this already slows the sinking.
- **Stalling.** Where the cluster's tidal radius exceeds its distance from the middle (its own pull rules the core), the friction is multiplied by 1 - w q, with
  q = x^6/(1 + x^6), x = tidal radius / r, and w = 1 - |dln rho/dln r| held between 0 and 1: full stalling where the density of the wake's material is flat, none where it falls as 1/r or faster. The
  tidal radius uses the total pull and, in L, the cluster's strengthened pull. The weight w is a judgement, not a derivation.
- Brackets: w = 1 everywhere (full stalling) and w = 0 (none).
- An orbit whose circular radius falls below 0.01 half-light radii is held there.
- "Reached the middle": the share whose largest true distance from the middle is below 0.15 half-light radii; printed beside it the share seen inside 0.15 after all blurs.

## Known answers (each with its line)

- A1 point mass in a uniform Maxwellian background, Newton: time to lose half its speed against the textbook formula, within 2 per cent.
- A2 circular orbit in a singular isothermal halo with a fixed Coulomb logarithm: time from r to r/4 against 1.17 r^2 vc/(G m ln Lambda), within 3 per cent.
- A3 friction off: the projected distribution made from the orbits returns the exponential that was put in, within 0.01 in the cumulative share, for s = 1, 2 and 4.5.
- A4 Eddington's phase-space density returns the density of the stars and of the halo within 2 per cent between 0.05 and 5 half-light radii, and is nowhere negative there.
- A5 the direction sums of L against a brute-force sum over directions, within 1 per cent; the AQUAL form printed beside it.
- A6 orbit averaging against direct integration of single orbits with the same friction: final mean radius within 10 per cent, or 0.05 half-light radii, for at least 8 of 10 orbits.
- A7 made-up samples of 86 clusters from each world come back: the right world has the best fit more often than either wrong one. Shares are printed; a pair told apart (|D| >= 6, right sign) in less than half
  of the cases is marked LOW POWER.
- **Planted errors.** P1: all material counts, also the fast part: A1 and A2 must fail. P2: orbits are weighted without their radial period: A3 must fail. P3: the masses of the clusters are
  shuffled between them before grading: the made-up samples must lose power.

## Grading, after the distances have been sent

The criteria's section 3 (item 5) and section 4 as written: clusters beyond 0.15 only; best s and stray share c (0 to 0.4 in steps of 0.05, only for clusters fainter than -7.5); chi-square in 3 mass bins and 4
distance bins with an expectation of at least 0.1 per bin, graded with 1,000 made-up samples fitted the same way; D = difference of the best -2 ln L, 1,000 redraws of whole galaxies; the middle as a word of its own.
Variations I can run: friction x 0.67 and x 1.5, stalling full and none, Sersic 0.6 and 1.1, stellar masses x 2 and / 2, radii x 1.25 and / 1.25, hydrogen (1.33 x HI added with the profile
of the stars, a crude choice), no strays, M_V -7 or brighter, tidal index below 1, Georgiev's only, without UGCA 86, a mixture of start sizes, and starts shrinking as mass^-0.2 (information).

## Comparison with the main program, when it is opened

Per footing, three lines, fixed now: (1) each word the same, or not; (2) best start size of each world within one step of the grid, or not; (3) each difference of -2 ln L between two worlds has the same
sign and lies within 4, or not. A mismatch is reported as such; neither program is changed to make them agree.

## Known weak points

Friction is local; the galaxy does not recoil and does not change; clusters do not lose mass or pull on each other; the fields of cluster and galaxy are added in a simple way in L. For KK 221
and Garland, where a cluster has more than a tenth of the stars' mass, none of this is safe. Outside pulls are ignored.
