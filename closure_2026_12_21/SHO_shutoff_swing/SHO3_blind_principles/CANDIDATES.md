# SHO3 candidates: principles for the high-acceleration tail of mu

## Blindness statement (read first)

This list is NOT strictly blind. No file of this repo was opened and no search was run in it before this
file was frozen. But the writer's starting context (an automatically loaded index of earlier results, and
recent commit titles) already stated the fitted value of kappa and a measured range for it, and the lane
instructions gave kappa = sqrt(8 pi / Delta). The wanted Delta could therefore be worked out before the list
was written, and some closed forms below were roughly evaluated in the writer's head while drafting. The
candidates were picked by mechanism; none was added, dropped or altered because of its number. A reader
should still treat the list as "target known, criteria unread", not as blind.

## Common tools

Write s = gN/a0, x = g/a0, s = x mu(x), x = s nu(s), and h = x - s = x (1 - mu), the extra pull in units of a0.

Delta = 2 Int h dx. Where x(s) is increasing, dx = ds + dh, so

    Delta = 2 Int_0^inf h ds + [h^2]_0^inf.                                        (T1)

With h -> 0 at both ends the bracket is zero. Finite Delta needs h to fall faster than 1/x.
If 1 - mu(x) = P(X > x) for a random threshold X >= 0, then Delta = E[X^2].           (T2)

## C1. Unruh / de Sitter temperature difference
Premises: (1) a body with acceleration g in de Sitter space sees T = (hbar/2 pi c k) sqrt(g^2 + b^2), b set by
the horizon; (2) inertia is proportional to the excess of T over its value at g = 0; (3) mu -> 1 at large g;
(4) mu -> x at small x.
Derivation: (2),(3) give g mu = sqrt(g^2 + b^2) - b. Small g: g^2/(2b); (4) forces b = a0/2.
mu = sqrt(1 + 1/(4x^2)) - 1/(2x). Then h = x + 1/2 - sqrt(x^2 + 1/4) -> 1/2.
Delta = 2 Int (x + 1/2 - sqrt(x^2 + 1/4)) dx = INFINITE.
Assumed: inertia linear in T. Free number: none.
Could fail: constant leftover pull a0/2 on the planets; a0 follows the horizon acceleration with redshift.

## C2. Detailed balance (stimulated response) in the source
Premises: (1) the response to a source is mediated by one bosonic mode in equilibrium; (2) detailed balance
(Einstein relation): total response / spontaneous response = 1 + n, n = 1/(e^y - 1); (3) spontaneous response is
Newton's; (4) y is a power of s; (5) the classical limit n -> 1/y is the flat-curve regime nu -> s^(-1/2).
Derivation: (2),(3) nu = 1/(1 - e^(-y)). (5) with (4) forces y = sqrt(s), coefficient one.
With y as parameter: s = y^2, h = y^2/(e^y - 1), x = y^2/(1 - e^(-y)), increasing. h -> 0 at both ends. By T1
Delta = 4 Int_0^inf y^3/(e^y - 1) dy = 4 Gamma(4) zeta(4) = 4 pi^4/15.
Assumed: (1), one mode only; (4). The factor in front of n is fixed by (2). Free number: none.
Could fail: g/gN = 1/(1 - 1/e) at gN = a0; exponentially small Solar System pull, a0 s e^(-sqrt s).

## C3. Fluctuation-dissipation (symmetrised noise)
Premises: (1) the pull follows the symmetrised fluctuation power of one mode; (2) its zero-point part is
Newton's; (3) fluctuation-dissipation: total / zero-point = coth(y); (4) y a power of s; (5) the classical
limit is nu -> s^(-1/2).
Derivation: coth y -> 1/y, so y = sqrt(s), nu = coth sqrt(s). h = y^2 (coth y - 1) = 2 y^2/(e^(2y) - 1).
Delta = 4 Int_0^inf 2 y^3/(e^(2y) - 1) dy = pi^4/30.
Assumed: (1), (4). Free number: none. Differs from C2 only in whether the zero point is counted, so C2 and C3
together show a two-way choice of what "Newton" means.
Could fail: g/gN = coth 1 at gN = a0.

## C4. Two-state polarisable medium
Premises: (1) the medium is made of independent two-state units; (2) the field g biases them, in equilibrium;
(3) mu is the mean polarisation divided by its saturated value; (4) mu -> x.
Derivation: mean of +-1 with weights e^(+-z) is tanh z, z proportional to g; (4) gives z = x. mu = tanh x.
1 - mu = 2/(e^(2x) + 1). Delta = 4 Int_0^inf x/(e^(2x) + 1) dx = pi^2/12.
Assumed: two states, the smallest number (a classical dipole gives a 1/x tail and infinite Delta; spin J in
between is a menu). Free number: none once "two" is granted.
Could fail: mu(1) = tanh 1; transition sharper than x/(1+x).

## C5. Independent increments (loss of memory)
Premises: (1) u(x) = 1 - mu(x) is the chance that a unit has not been switched to the Newtonian state by
acceleration x; (2) adding acceleration acts independently of what was already applied: u(x+y) = u(x) u(y);
(3) u is differentiable at 0 with mu -> x.
Derivation: u(0) = 1 and u'(x) = u'(0) u(x) = -u(x), so u = e^(-x). mu = 1 - e^(-x).
Delta = 2 Int_0^inf x e^(-x) dx = 2 Gamma(2) = 2. (T2: exponential threshold, mean one.)
Assumed: (2), with x and not s as the additive variable. Free number: none.
Could fail: mu(1) = 1 - 1/e; exponentially small Solar System pull.

## C6. Born-Infeld / nonlinearly realised boost
Premises: (1) the static action term is a square root, dJ/dx built from sqrt(1 + x^2), the invariant of a boost
that mixes the field with a fixed direction; (2) mu -> x; (3) mu -> 1.
Derivation: the field momentum is x mu with mu = d/dx sqrt(1 + x^2) = x/sqrt(1 + x^2).
h = x - x^2/sqrt(1 + x^2) -> 1/(2x). Delta = 2 Int h dx = INFINITE (logarithm).
Assumed: identification of mu with the boost velocity. Free number: none.
Could fail: Solar System pull a0^2/(2 g).

## C7. Both bounds saturated (sharp end)
Premises: (1) mu <= 1 (never weaker than Newton) and mu <= x (never more inertia than the scale-invariant law);
(2) at each x the system takes the largest mu allowed.
Derivation: mu = min(x, 1); the law ends at x = 1. Delta = 2 Int_0^1 x (1 - x) dx = 1/3.
Assumed: (2). Free number: none.
Could fail: a kink in rotation curves at g = a0; zero Solar System pull.

## C8. Self-duality by a winding sum
Premises: (1) the response is unchanged in form under gN <-> a0^2/gN: nu(s) = s^(-1/2) nu(1/s); (2) it is a sum
over windings of a Gaussian (heat) kernel on a circle, winding zero being Newton's; (3) windings enter through
n^2 s.
Derivation: nu(s) = Sum_{n in Z} e^(-c n^2 s). Poisson summation gives (1) with unit coefficient only if c = pi.
Both limits then follow. h = s (nu - 1). T1:
Delta = 4 Sum_{n>=1} Int_0^inf s e^(-pi n^2 s) ds = (4/pi^2) zeta(4) = 2 pi^2/45.
Assumed: (2), and that the duality acts on gN; using g instead would give another function. Duality alone does
not fix it: every x/(1 + x^p)^(1/p) is self-dual too. Free number: none.
Could fail: g/gN = pi^(1/4)/Gamma(3/4) at gN = a0.

## C9. One compact dimension (dimensional reduction)
Premises: (1) the field of a mass spreads in three dimensions near it and in two beyond a length L; (2) this is
exact Gauss-law spreading on a circle of length L (image sum); (3) far limit is nu -> s^(-1/2).
Derivation: nu = Sum_{n in Z} (1 + (nL/r)^2)^(-3/2) -> 2r/L; with s^(-1/2) = r/r0, L = 2 r0.
nu(s) = Sum_n (1 + 4 n^2 s)^(-3/2). Large s: nu - 1 -> zeta(3)/(4 s^(3/2)), h -> zeta(3)/(4 sqrt s).
Delta = 2 Int h dx = INFINITE.
Assumed: L tied to the mass (L^2 proportional to M), which is odd. Free number: none.
Could fail: Solar System pull a0 zeta(3)/(4 sqrt s).

## C10. Frozen horizon modes (Debye counting)
Premises: (1) inertia counts thermally active modes on a horizon (equipartition); (2) the modes form a
one-dimensional Debye spectrum, the only dimension giving mu linear in T at low T; (3) T proportional to g.
Derivation: mu = (1/y) Int_0^y t/(e^t - 1) dt, y = k/x. Small x: pi^2/(6y), so k = pi^2/6.
Large x: 1 - mu -> y/4 = pi^2/(24 x), h -> pi^2/24. Delta = INFINITE.
Assumed: (1)-(3). Free number: none. Could fail: constant leftover pull (pi^2/24) a0 on the planets.

## Rejected before freezing (the number would be a choice)
- Duality alone; scale-flow equations d mu/d ln x = beta(mu); spin-J media: whole families.
- Entropy maximisation: result depends on which moment is held fixed (mean or variance).
- Superfluid critical speed, dipolar-medium saturation: need a particle mass or a free potential.
- Energy crossing of the law's branch with Newton's branch: needs a vacuum offset, which is the thing sought.
- Horizon wave-fitting (mu = 1 - b/x): no linear deep regime.

Count: N = 10 candidates; six finite (C2, C3, C4, C5, C7, C8), four infinite (C1, C6, C9, C10).
