# Blind second worker: does an outside pull reach inside a galaxy, and how much does it bend the disc?

## Plain words
1. If the clock far around a galaxy falls freely in a UNIFORM outside pull, the pull changes nothing inside: not rotation, not shape, and stars and clock charge do not separate. This is exact, for every mu_K, every J, and any time dependence.
2. If the far clock is held, or resists a share s, only s times the pull is felt. The galaxy then slides through the clock with relative acceleration s g, so there is no true steady state; the static outside-field equation is a snapshot.
3. The weak point is not the symmetry. It is whether the far clock really falls. In the action the neighbour's own clock charge pushes on the far clock. For mu_K = 0 (and up to about 1 per Mpc at these distances) the clock resists the charge's part of the neighbour's pull: about 0.89 of the pull for the galaxy asked about (0.91 on the alt footing). At mu_K = 1e9 per Mpc it resists nothing, but then the standing halo is a rule, not a solution of the action.
4. So "the clock falls between galaxies" and "the action itself makes the standing law" were not found together at one mu_K for a neighbour that carries cold dark energy.

## Task 1: derivation
**Which flow.** With v = -grad sigma, Dv/Dt = -grad phi + grad Xi is an identity (sympy; v = +grad sigma fails). The dynamics are the hold equation, Poisson, conservation of rho_tau, and the baryon equation.

**Symmetry.** Take any path A(t), x = x' + A(t):

    sigma' = sigma + Adot.x' + f(t),   phi' = phi + Addot.x' + fdot - Adot^2/2,   v' = v - Adot
    =>  Xi'(x',t) = Xi(x'+A,t)  and  lap' phi' = lap phi     (theory.out: residuals 0)

Xi itself is unchanged, so J(|grad Xi|), mu_K^2 Xi, the charge, and the stiffness term (built from P, fixed by grad Xi and spatial derivatives) are all unchanged. For a uniform pull phi = phi_in - g_ext.x choose Addot = g_ext: phi' = phi_in. The pull has gone from every equation. It can remain only in the edge condition on Xi:

    far away, in the frame falling with the galaxy:  grad Xi' -> grad Xi_ext = -s g_ext

**(ii) Falling clock, s = 0.** The problem is the isolated one, provided the galaxy and the far clock start with the same velocity. Exact for all mu_K and J.

**(i) Held clock, s = 1.** In the falling frame the far clock accelerates at -g_ext.
- Rotation: the static snapshot is div[mu grad phi] = 4 pi G rho_b with grad phi -> -g_ext far away. The law is weakened where g_ext is comparable with the inside pull.
- Shape: not round, and a disc bends (b at L = 0 below).
- Separation: the stars accelerate at g_ext on average, the held charge does not. They part at relative acceleration g_ext until their mutual pull balances it.
- Conditions: mu_K times size << 1, because Xi = -g.x with mu_K > 0 needs charge mu_K^2 g.x/(4 pi G) growing without bound; slow change; and a body kept from falling through the clock. For a falling body the static equation is approximate.

**(iii) Share s.** Exact: the system depends on g_ext only through s(t) g_ext(t). To first order all effects of case (i) are multiplied by s. For mu_K = 0 the total force on a compact charge is exact too: rho_tau grad Xi is the divergence of a stress (checked for a non-trivial J and mu_K), so the clock charge M_tau feels -s g_ext M_tau relative to the stars, and the whole galaxy falls at g_ext (1 - s M_tau/M). The snapshot field equation is approximate, as in (i).

**Covariant action.** The action is built from g, tau, P, lambda and matter with no fixed background fields, so a change of coordinates changes nothing. If the surroundings are flat space-time (no tides) with an inertial clock (no acceleration, expansion or shear), a uniform pull is only a coordinate choice, and (ii) is exact in the full action, including mu_K, W, F(Pi) and the lambda current. It is not a boost symmetry against a clock left behind: a galaxy moving through the far clock is a different state. What is left is curvature (tides) and the far clock's own acceleration, shear, expansion and relative velocity. For (i) and (iii) the statement "only the far clock's acceleration A_m enters" is also covariant, but the static field equation and the force on the charge are weak-field, slow-motion statements, with corrections of order (V/c)^2 = 2.5e-7. This is an argument from the action's coordinate freedom; no full covariant solution was computed.

## Attack on case (ii)
Neighbour: the same galaxy, its mass ending at 70 kpc (3.66e11 solar masses; baryons 4.1e10 canonical, 3.4e10 alt), pull G M/d^2. If its pull followed the law further out (V^2/d) the pulls would be larger by d/70.

| item | 100 kpc | 200 | 500 | 1000 |
|---|---|---|---|---|
| pull, in a0 (canonical) | 0.055 | 0.014 | 0.0022 | 0.00055 |
| pull / own pull at 17.5 kpc (5 R_d) | 0.12 | 0.031 | 0.0049 | 0.0012 |
| A. tide / own pull at 17.5 kpc | 0.043 | 0.0054 | 3.4e-4 | 4e-5 |
| A. tide / own pull at 70 kpc (edge of the standing clock) | 0.69 | 0.086 | 0.0055 | 7e-4 |
| B. uneven same-way push at 17.5 kpc (next order of the tide), share of the pull | 0.046 | 0.011 | 0.0018 | 5e-4 |
| C. speed a clock at 70 kpc gains against the galaxy, tide times the shorter of 10 Gyr and the fall time | 138 km/s | 49 | 12 | 2 |
| D. (orbital turning rate x 70 kpc / V)^2 | 0.69 | 0.086 | 0.0055 | 7e-4 |
| E. share s resisted, mu_K = 0 or 0.1 per Mpc | 0.89 | 0.89 | 0.89 | 0.88 to 0.89 |
| E. share s, mu_K = 10 per Mpc | 0.65 | 0.36 | 0.036 | 4e-4 |
| E. share s, mu_K = 1e9 per Mpc | 0 | 0 | 0 | 0 |
| E. s times the pull, in a0, mu_K = 0 | 0.048 | 0.012 | 0.0019 | 0.0005 |

- **E, the worst.** Given the charge, Xi obeys div[(1-mu) grad Xi] - mu_K^2 Xi = 4 pi G rho_tau. At mu_K = 0 this is Gauss's law: outside the neighbour (1-mu)|grad Xi| = G M_tau/d^2, whatever the clock there is doing. So grad Xi_ext = 0 cannot be imposed if the outside mass is clock charge; only the baryons' part of the pull is unresisted. With mu_K > 0 the resisted part is (M_tau/M)(1 + mu_K d) exp(-mu_K d) in the linear regime. The same in waves: omega^2 = -4 pi G rho_tau mu_K^2/(k^2 + mu_K^2), so charge falls freely only on scales longer than 1/mu_K. If the neighbour's charge was gathered from around it, its far pull and its far hold are cancelled together.
- **At mu_K = 1e9 per Mpc** E vanishes, but the same equation gives Xi = -4 pi G rho_tau/mu_K^2, tiny, inside the galaxy also. The clock then falls everywhere, and the standing halo is put in by rules 4 and 6. "No outside pull" is then ordinary free fall of stars plus dust; it says nothing about how a standing region answers.
- **F. Relative motion** w of galaxy and far clock: edge term w^2/V^2 = 0.02 at 20 km/s, 0.11 at 50, 0.44 at 100, 1.8 at 200; it crosses 70 kpc in 3.4, 1.4, 0.7, 0.34 Gyr. Safe only for w well below about 50 km/s. The two may start together, but passages, group orbits and mergers do not keep that.
- **G. Overlap.** At 100 kpc the two standing regions (70 + 70 kpc) overlap. One clock cannot stand in both falling frames: (ii) fails there.
- **H. Time dependence.** Of a uniform pull: exactly no effect. Of the tide: only through A, C and D.
- **I. Edge of the standing region.** A uniform pull moves it with the galaxy. Tides distort it by A at 70 kpc. Whether an edge between standing and falling clock is a solution at all is not settled here; rule 6 puts it in by hand.
- **J. Rotation.** A path of any shape, orbits included, is covered. A turning frame is not a symmetry, and v = -grad sigma cannot turn rigidly: size D.
- **K. Crossing streams.** The clock has one velocity per point. After streams cross, the equations stop; size not given.
- **L. Small.** Expansion inside 70 kpc 5e-4 of the own pull (5 km/s); (V/c)^2 2.5e-7.

## Verdicts
- (i) held: **HOLDS WITH CONDITIONS** (a snapshot only, mu_K x size << 1; stars and charge part).
- (ii) falling: **HOLDS WITH CONDITIONS** (exact for a uniform pull and a co-moving falling clock; a real neighbour must be at about 200 kpc or more, w well below 50 km/s, and the far clock must truly fall, which the action denies for a charge-carrying neighbour when mu_K d << 1).
- (iii) share s: **HOLDS WITH CONDITIONS** (only s g_ext enters, exact; the size of the effects comes from the snapshot equation).

## Task 2: algebra
Round body: Theta' = (1-L) g + L g_N and the flux is m Theta' = g_N. Putting g_N = mu g = g^2/(1+g) gives m[(1-L) + L mu] g = mu g, true for every L. The law is the same.

**Stability of empty space.** The equations follow from
E = Int rho Phi + (1/(4 pi (1-L))) [U(|grad Theta|) - L |grad phi_N|^2/2], U' = m Y = F. With phi_N = 0, Theta = (1-L) Phi, and
dF/dY = F'(g)/(1 - L + L F'(g)), F'(g) = g(2+g)/(1+g)^2, between 0 and 1. The energy is positive and convex for every L < 1. At L = 1 it is degenerate: Phi has no energy of its own and is slaved to phi_N (neither stable nor unstable). For L > 1, dY/dg = 1 - L < 0 at small g: wrong sign, unstable. So 0 <= L < 1 stable, L = 1 marginal, L > 1 unstable. Caution: this holds phi_N at 0. If phi_N were a free field that could fluctuate on its own, its term has the wrong sign for every 0 < L < 1. This is the energy of the static equations, not a mode analysis of a full theory.

**Numerics.** e = 1-L, psi = Phi - phi_N, Theta = phi_N + e psi. Then lap psi = div[k grad Theta], k = (1-mu)/(e + L mu): no division by e. For the pull Theta1 = -c z + e chi, div[M grad chi] = -c div[K z-hat], M = 1 - eK. Momentum: the mean of -d(Theta1)/dz over the disc is exactly the outside Y, which fixes c. The rings feel -d(chi)/dz minus its mean, per unit Y. Lifted rings: X = X_N + H_M^-1 A_K X_N. Bend solve and B as in the repeat program.

### b(L, q), bend per unit Y, h = 0.2

| L | q 0.3 | q 1 | q 3 | q 10 |
|---|---|---|---|---|
| 0 | -0.15982 | -0.07173 | -0.03007 | -0.00913 |
| 0.5 | -0.25637 | -0.10315 | -0.03879 | -0.01062 |
| 0.9 | -0.51256 | -0.16414 | -0.05187 | -0.01241 |
| 1 | -0.70848 | -0.19664 | -0.05726 | -0.01301 |

Bend per unit ACTUAL pull at small pull is (1-L) b for L < 1. At L = 1, Y is about g^2, so it goes to zero with the pull.

**Checks.** L = 0 gives the four h = 0.2 values of the repeat REPORT to all printed digits. Cut-off 8 or 14 instead of 12 changes b by at most 0.3 per cent. Response matrix symmetric to about 1e-15; no negative modes. For L = 0.9 and 1 a finer grid (130 x 115) and a box ten times larger (table_b_check2.out) agree to 2 parts in 10,000 or better. L = 0.5 was run on the base grid only.

**All orders, q = 1.** (ring - mean)/Y at R = 0, 1, 2, 3, 5, 8:

| case | flat disc | disc bent by the linear answer (0 = perfect) |
|---|---|---|
| L 0.9 linear | 0.510 0.239 -0.025 -0.280 -0.639 -0.853 | 0 |
| L 0.9, g 0.02 (Y 0.00235) | 0.524 0.245 -0.023 -0.285 -0.660 -0.901 | 0.010 0.007 0.002 -0.005 -0.021 -0.055 |
| L 1 linear | 0.566 0.279 -0.006 -0.308 -0.804 -1.218 | 0 |
| L 1, g 0.02 (Y 0.00039) | 0.581 0.287 -0.003 -0.312 -0.833 -1.305 | 0.010 0.008 0.003 -0.005 -0.027 -0.092 |
| L 1, Y 0.02 (g 0.15) | 0.622 0.314 -0.013 -0.368 -0.883 -0.804 | 0.063 0.046 0.002 -0.059 -0.130 0.061 |

Mean push / g = 1 to 2e-5 in every completed run, so the momentum rule holds. First order is good to about 2 to 7 per cent for g = 0.02, and to about 10 to 20 per cent (a third at R = 8) for Y = 0.02.

## What went wrong or was not done
- The first version of the background solver crawled at round-off (its line search refused good steps). Those runs were stopped and the step rule changed (family.py). table_b_first.out, table_b_check_first.out and finite_L1.out come from before that change; the table rows they finished agree with the later ones. finite_L1.out ends in a stopped run.
- The all-orders check tests the push and the linear bend; no all-orders bend b was solved for.
- Task 1 sizes are estimates. No time-dependent run of the clock near a neighbour, no covariant solution.
- s uses a neighbour whose mass ends at 70 kpc and the linear regime of 1-mu (corrections of order grad Xi/a0, up to about 5 per cent at 100 kpc).
- No excluded file was opened.
- The clock's charge is called cold dark energy. kappa = 1/2 fitted; footings never pooled.
