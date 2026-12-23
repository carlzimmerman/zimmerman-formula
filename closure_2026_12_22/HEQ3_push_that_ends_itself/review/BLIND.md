# HEQ3, second reader, blind step

2026-12-22. Written after reading FROZEN_CRITERIA.md only. Information only. Units a0 = 1, G M(ordinary) = 1, length sqrt(GM/a0). Footings kept apart.
Programs: r1_zone.py, r3_plane.py, r3_sharp3d.py, r3_smooth.py, r4_early.py (outputs beside them).

## Q1. Word: HEALTHY (as the page defines it: second change of J). Two limits below.
- Halo on the law to 5.88: cold charge Q = 5.401. End pull 0.04065, rim 11.759 at beta 7.834e-4.
- Sharp step, by hand: with the charge held, the rim obeys p(E) = beta. The second change is the bulk part plus an edge part with coefficient A |E'|/E = 2/(R (1+E)) in front of (change of xi)^2 at the rim. It is positive for EVERY l, because the pull falls outward there. No fit to l = 0, 1, 2 is needed.
- Lowest numbers, sharp, weight d^3x: l = 0, 1, 2: 0.0275, 0.0641, 0.1181 (inner cut 0.1 to 1). Smooth step e = 0.04, 0.01, 0.0025, 0.000625: l=1 0.0617, 0.0639, 0.0641, 0.0642; l=2 0.1128, 0.1175, 0.1181, 0.1181. They go to the sharp numbers. Betas 1e-4, 3e-3, 1e-2 also positive.
- With the inner cut at 0.02 the l = 0 number is 0.008 and does not depend on beta: it belongs to the point mass at the centre (A goes as r^4 there), not to the rim. An l = 0 number is therefore only meaningful with the cut or a finite body stated.
- The lowest value is NOT a statement about the end layer alone; the layer has K'' < 0 and is carried.
- Is the edge a separate moving thing? NO. xi has no time derivative of its own in the action. It is fixed at each moment by rho through an equation with no time in it. The rim's place follows from rho. But the equation can have more than one answer for one rho, and then the action does not say which is taken.
- Does a minimum of J mean positive energy of motion? YES. Write the action with rho: S = -integral rho (chi_t + phi + v^2/2) + J. So the energy is integral rho v^2/2 + gravity - J at rest over xi. The second change of -J(at rest) in rho is + (d rho)(J'')^-1(d rho): positive when J'' is positive.
- Same line gives a warning: the push energy is MINUS J. The state of lower J has the HIGHER energy. The energy density of a zone is (p(E) - K)/(4 pi G): the "cost" beta counts as negative energy, and a zone at rest has positive total energy, zero push has none. "Pays a fixed energy" is the wrong sign for the energy. And "gets the lower J" must not be read as "is preferred".
- Limits: gravity is not in this test, nor cold charge moving through the rim. HEALTHY here means no wave of negative energy, not "the halo is stable".

## Q2. Word: STUCK AT ZERO (for the exact step)
- J[eta] - J[0] >= integral over {eta not 0} of (beta/(4 pi) - rho |eta|) > 0 if |eta| < beta/(4 pi rho). Holds for any density.
- Only for the exact step. With a smooth step the largest K' is 0.6495 beta/e, so zero push is lost by itself once 4 pi G rho > 0.65 beta a0^2/e. The word hangs on e = 0.
- Size of kick, xi = beta a0^2/(4 pi G rho), as sqrt(xi) (as sqrt(2 xi) multiply by 1.414), beta 7.834e-4: cosmos mean of the cold part today 1899 km/s canonical, 2295 alt; 200 times the mean 134 / 162 km/s; z = 1100 mean 0.052 / 0.063 km/s. So the barrier is not a comfort early: 50 to 60 m/s.
- Zero push has less energy than a zone, so switching on also has to be paid for from outside.

## Q3. Word: JUMPS
Three ways, none a finite element net for xi with a smooth step only.
- (a) Exact, in the plane, linear law, two equal line charges, sharp step (conformal map): joined zone exists up to D/(R1+R2) = [t+(1-t^2) artanh t]/sqrt t, largest 1.3655. Two joined states (one stable, one not) between 1 and 1.3655. Equal J at 1.298. Neck at touching 1.60 R.
- (b) Round halos, full law, SHARP step, rim as the unknown, beta 7.834e-4: equal pair, joined state exists to about 1.09 to 1.10; equal J about 1.08; neck at touching 0.78 R. Pair 10 to 1: joined to about 1.07; equal J about 1.05 (weak: J differences 0.001 to 0.01).
- Separate zones with the sharp step are exact answers for every D > R1 + R2 and end at touching exactly, D = R1 + R2 (at touching, filling a patch of size y gains like E^2 y^2 and costs only beta y^3/R, so touching is unstable at once).
- (c) Smooth step, equal pair, grid 0.35: e = 0.04 (layer e/E = 8 per cent of R1): ONE state at every distance tried (steps 0.02), so the smooth step HIDES the jump. e = 0.02: both states at 1.10. e = 0.01: both at 1.06, 1.08, 1.10. Separate state ends near 1.09 and 1.05, moving to 1.00 as e goes to 0; joined state ends near 1.11, 1.11.
- So: jump from two to one at R1 + R2 when closing, from one to two at about 1.10 (R1 + R2) when parting. By lower J, about 1.08. At the jump on closing the push energy (minus J) goes UP by about 1 per cent of one zone's; the action does not say where that comes from.

## Q4. Word: ON WHEN IT MUST BE OFF (at beta 7.834e-4, both footings)
- rms displacement today 10.05 Mpc/h in three directions (6 per direction). Pull of the cold part only, /a0:
  canonical z = 0, 3, 10, 100, 1100: 0.0094, 0.047, 0.131, 1.22, 15.9. alt: 0.0077, 0.039, 0.108, 1.01, 13.1.
- End pull 0.0407 (beta 7.834e-4), 0.156 (beta 1e-2). At z = 10 the ratio is 3.2 canonical, 2.7 alt. At beta 1e-2 it is 0.84 / 0.69: below, so the word would be QUIET EARLY there.
- Crosses the end pull at z = 2.5 canonical, 3.2 alt (beta 1e-2: 12, 15). Reaches a0 at z = 82 canonical, 99 alt.
- Warning: by Q2 a push that starts at zero stays at zero, so "on" is not derived. What is shown is: IF the push is on, the typical unevenness does not end it. No answer for a pull above a0 holds only in the branch with the push on.

## Lane word: HEALTHY, BUT IT NEEDS A RULE FROM OUTSIDE
The rule: which state the clock is in, that is when the push goes on, and where a jump's energy comes from.
