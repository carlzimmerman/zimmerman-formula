# KWH1B plan: a blind second program for the halos with a core, a gap and a shell

2026-12-22, evening. Committed alone, before any program and any number of this folder. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) apart, never pooled. Cold dark energy, never a particle. No download.

Written from `../KWH1_whole_halo_of_the_soft_clock/FROZEN_CRITERIA.md` (f74a9e5985) alone. In that folder nothing else was opened, nor its data folder. Read as allowed: CLF2, CLF3, CLF5, OFC1, OFC2.

## 1. The equations, my own derivation

Lengths in 1/mu, x = mu r. S = mu |Xi|/a0, u = |grad Xi|/a0, m = G M_b mu^2/a0, h = H_u = J'(u) + s, f = u - h = u/(1+u) - s. Outward S falls by u. Two laws hold everywhere:
- gravity: x^2 g = all mass inside (stars plus charge);
- clock: x^2 f grows by the charge and falls by x^2 eta_S, with eta_S = S W, W = (u1 - max(u, ux))/(u1 - ux) below u1, 0 above, ux = u1^2/(1 + u1).

Charge at rest means u = g. Then the difference of the two says: x^2 h starts at m and grows by x^2 eta_S. No charge: x^2 f only falls. From this:
- **Core** (u above u1, no stiffness): x^2 h = m, so the pull is the law's. The depth has a closed form with one constant C.
- **Gap:** mass fixed at the core's; S and x^2 f are integrated; u may differ from g.
- **Shell:** starts at the first x where u = g again and where resting charge would have positive density; from there S and x^2 h are integrated. Mass inside is x^2 u.
- **Outside:** no charge; the clock dies as exp(-x)/x. One family in the amplitude, integrated inward from x = 30, one table for theta 0.8, one for theta 0. The shell may end only where (x, S, u) lies on that family.
S, u and both fluxes are continuous at every border (no thin layers).

Given m there are two free numbers, the constant C and the radius where the core ends; X follows.

## 2. Choices the page leaves open

1. **Which core.** The page asks for the larger core at the same X. (i) X up to the largest core alone (CLF3's halo): core alone, ending where its charge is X; no shell can beat it, all its charge is in the core. (ii) Above that: core to the edge of the soft part, then gap and shell. I check on several masses that a core which ends before the soft part's edge never gives a larger core at the same X.
2. **Smallest X** is 0 by (i). Grid of X: 0, then steps of about 5 per cent from 0.3 to 150.
3. **Two halos with the same X:** the one with the larger core.
4. **An X that no halo has:** the largest X below it that has one, for that mass only (CLF5's rule). How often this acts is printed.
5. **Negative charge:** a shell in which resting charge would have negative density stops there; nothing beyond it is used. If resting charge has positive density at once at the soft part's edge, the gap has width zero.
6. **Every mass is solved directly,** on CLF5's own mass grid (171 masses per footing and stiffness); nothing is interpolated between masses.
7. **Ring averages are exact.** A thin sphere of charge of radius a has a closed form for its light bending averaged over a ring; the halo is a sum of such spheres (steps of at most 0.5 per cent in radius). So a thin shell cannot fall between sampling points.
8. mu is the value at the lens, as in CLF5's frozen TERM rows.
9. **Clusters:** depth is 0 at the edge R, as in OFC1. S(r;R) = mu/a0 x (sum of the pull from r to R). Resting charge read off: M_q(r;R) = r^2 a0 h(u, S)/G - gas - stars. It must equal (mu a0/G) x sum of r^2 eta_S. Edge for a given mu: where the two agree at R; several edges: smallest A; none from 150 kpc to R200: the end with the smaller mismatch (OFC2). D compares the ratio of the two at 100 kpc with that at R; E is the cold mass left between R and R500; A = largest of D, E, 0. No cold core: D = -5.
   Offset: planted standing halos of the term round each cluster's own gas and stars, central depth such that the pull at R500 is the measured one, OFC1's errors laid on (both readings, 300 draws; the larger mean and the larger spread kept, OFC2), common 0.2. A cluster whose planted halo does not exist or ends outside 150 kpc to R200 gets the mean of the others. C is not squared. C with a common error of 0.3 is printed too.
10. **Light rows:** main; A 1 +- 0.3; no rings inside 84 kpc; none beyond 400 kpc; lone rule 0.6 dex; sources 0.3 behind; scatter 0.25 dex. S^2 = chi-square less the smallest of 6.3, 10 and ordinary halos. The lowest row counts.

## 3. Known answers first

(a) theta 0, halo ending at R_3 with 10 per cent extra pull there: 3.52, 3.35 (1e10), 1.98, 1.89 (1e11) within 2 per cent. (b) Core alone: 53.1, 80.5, 60.0 kpc within 2 per cent. (c) CLF5's main row through my halos and my rings: ONE 6.3 = 5.95 / 6.27, TERM 6.3 = 8.02 / 8.21 within 0.02. (d) The static equation by finite differences in core and shell within 1 per cent; no negative charge. (e) Ring formula against a brute-force projection within 0.1 per cent. (f) Outside: the table against a direct integration. (g) Clusters: theta 0 returns OFC2's A for four clusters within 0.03; a planted halo without errors gives A below 0.03 at its own edge.
Graded numbers are opened only after these are committed.

## 4. What I expect, written now

- One curve of halos: more depth, smaller core, more charge. X without a halo: 0.3 likely near the start of the shell.
- Light, weakest row: near 3 at 6.3 per Mpc and near 4.5 at 10, both footings, better than CLF5's 5.7 / 7.4 and not far from the plain clock's 3.8 / 5.1.
- Clusters: C of 5 or more at both stiffnesses; the term asks for more charge in the core than the plain clock does.

No pairs, no joint count, no words: those are the lead's.

KWH1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
