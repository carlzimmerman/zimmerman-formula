# SHO9: may the extra pull fall with acceleration in a clock (khronon) theory?

**Answer: no, not at any acceleration that a real background reaches.** A falling extra pull p(x) = x(1 - mu(x)) is unstable at linear order. A constant p is the marginal case. The conclusion was derived two ways (clock-slicing gauge, `sho9a`; ordinary coordinates, `sho9b`), and the kinetic condition was already published (Flanagan 2023, Eq. 43).

Conventions: L = N sqrt(h)[(1-beta)K_ij K^ij - (1+lambda)K^2 + R3 - 2J(Y)], a_i = d_i ln N, signature (-+++), x = g/a0, Y = (a0 x/c^2)^2. A prime on J is d/dY; on mu and p it is d/dx.

## 1. mu
Static, second order: L = 2(dpsi)^2 - 4 dphi.dpsi - 2J - 16 pi G rho phi. The psi equation gives psi = phi. The phi equation gives div[(1 + J') grad phi] = 4 pi G rho. So **mu = 1 + J'(Y)**, plus sign, and dJ/dx = -2 p(x) (a0/c^2)^2.

## 2. Quadratic action on a background of acceleration x
For short waves the background enters only through the lapse term A(theta) k^2 phi^2, where theta is the angle between the wavevector and the background pull:

**A(theta) = 2[ (p/x) sin^2 theta + p'(x) cos^2 theta ]**
**2 - A(theta) = 2[ mu sin^2 theta + (x mu)' cos^2 theta ]**

Solving the shift and the lapse (phi = 2 psi/A) leaves one scalar mode:

L = Z psidot^2 - 2[(2-A)/A] k^2 psi^2, with Z = 2(1-beta)(2+beta+3 lambda)/(beta+lambda)
c_s^2(theta) = (2-A)(beta+lambda) / [A (1-beta)(2+beta+3 lambda)]

| Condition | Across the pull | Along the pull |
|---|---|---|
| No ghost, tensor | beta < 1 | same |
| No ghost, scalar | Z > 0 | same |
| No gradient instability, A > 0 | mu < 1 | p' > 0, i.e. (x mu)' < 1 |
| Static equation elliptic, 2 - A > 0 | mu > 0 | (x mu)' > 0 |

General angles add nothing, since A is a weighted mean of its two end values.

**Case beta + lambda = 0.** The sound speed vanishes and the next order decides. With clock tau = t + pi:

L = [2A/(2-A)] k^2 pidot^2 - 8 pi G rho_ph k^2 pi^2, so omega^2 = 4 pi G rho_ph (2-A)/A

Here rho_ph is the density that would source the extra pull. The no-ghost condition is again A > 0, so p' > 0 is still required. In addition rho_ph >= 0 is needed.

## 3. May p fall?
**Falling (p > 0, p' < 0): no.** A > 0 across the pull and A < 0 along it, so A passes through zero at some angle. Near that angle omega^2 = (4/A - 2)k^2/Z is unboundedly negative on one side. Which side depends on the sign of Z, so no choice of beta, lambda avoids it. With beta + lambda = 0 the same argument holds for either sign of rho_ph (unless it vanishes).

**Constant: marginal.** A = 0 exactly along the pull. There is no growing mode at this order if rho_ph > 0, but radial waves have infinite speed, or lose their kinetic term. The linear theory cannot certify this case as healthy.

**Growth rates.** Example: p = (x/50)^-s, s = 1, so A = -0.04 along the pull; shell x = 50 to 100.

| | Galaxy, 1e11 Msun | Sun |
|---|---|---|
| Radius at x = 50 | 1.67 kpc | 1089 AU |
| Shell width | 489 pc | 319 AU |
| beta+lambda = 0: e-fold time | 1.6 Myr | 2900 yr |
| lambda = 1e-7, wave = shell width | 1.6e5 yr | 0.5 yr |
| lambda = 0.01, wave = shell width | 510 yr | 14 h |
| lambda = 0.01, wave = 1% of shell | 5 yr | 8 min |

- For beta + lambda = 0, outside a mass, the radial rate is sqrt(2(1+s)/s) times the orbital rate. It does not depend on the size of p, so a small extra pull does not help. A gentler fall is faster.
- For lambda > 0 the rate is about c k sqrt(lambda/|A|) and is fastest for the shortest waves.
- Waves near the critical angle grow faster than any of these.

**Does anything stop it?**
- *Mixing with the background gradient:* no. Its relative size is 1/(kR), or g/(k c^2), about 3e-7 at the shell width.
- *Finite region:* no. In a computed shell (beta + lambda = 0, small A) the number of growing modes doubles each time the grid is doubled. The slowest grows at 1.5 to 2.2 times the orbital rate. With p rising there are none.
- *Coupling to stable matter:* no, for rho_ph > 0. One root omega^2 < 0 always remains.
- *Term +L^2 (D_i a^i)^2 with the sign of a positive alpha:* A becomes A + (Lk)^2. Waves with Lk < sqrt|A| still grow. To exclude them L must be about 31 pc for the galaxy shell, or 20 AU for the Sun's. Then A > 2 for Lk > 1.4, which is a new instability, and ordinary gravity is lost for every body smaller than L.
- *The same term with the opposite sign:* A is more negative; worse.
- *Clock term M^2 phi^2 (1/M at least 1 Mpc):* shifts A by about 2e-8 where 0.04 is needed.
- *Not excluded:* higher-derivative terms that switch on only at the accelerations of the fall, with L matched to each region's size, plus curvature-squared terms to repair short waves. That is a different, tuned theory, and it still alters gravity for matter inside the shell.

**Consequence.** If p >= 0 is non-decreasing for all x and positive anywhere, the integral of p diverges, so J has no finite limit at large acceleration. Newton's law can still be recovered: mu -> 1 needs only p/x -> 0, which a constant or slowly rising p satisfies.

## 4. Limiting case
J = -(alpha/2) Y gives A = alpha at all angles, mu = 1 - alpha/2, and c_s^2 = (alpha-2)(beta+lambda)/[alpha(beta-1)(2+beta+3 lambda)]. This is the published formula (Bonetti and Barausse 2015, Eq. 14), healthy only for 0 < alpha < 2 (Blas, Pujolas and Sibiryakov 2011, Eq. 5.8). The second derivation reproduces it to first order in beta, lambda.

## 5. Literature
All opened, except where marked.
- **Flanagan 2023, arXiv:2302.14846.** The closest result, for beta = lambda = 0. His action (42) has the same form as mine. His sufficient conditions (43), f' <= 0 and f'' <= 0, are p >= 0 and p' >= 0 here. He also needs rho_ph >= 0 (48). He notes that (54) cannot hold at all accelerations if f tends to a constant, that solutions "might therefore be unstable" near a0, and that growth would take a dynamical time (footnote 9). He does not prove the instability; section 3 above does, at linear order.
- **Blanchet and Marsat 2011, arXiv:1107.5264.** Requires f to tend to a constant at large a (4.7). That makes the integral of p finite, so p must fall somewhere. No stability analysis of accelerated backgrounds. The 2012 proceedings (arXiv:1205.0400) were read in abstract only.
- **Blanchet and Skordis 2024, arXiv:2404.06584.** Takes J = constant + O(a0/y) at large acceleration (3.26), so p falls about as x^-2. The linear stability analysis is on flat space (section 5). It states that the analysis on more general backgrounds is still to be done (section 6.2).
- **Blanchet and Skordis 2025, arXiv:2507.00912.** J vanishes at high acceleration (4a), with the same consequence. No stability statement on accelerated backgrounds.
- **Bonetti and Barausse 2015, arXiv:1502.05554.** Stability conditions on flat space only. Their large-acceleration choice f ~ alpha a^2 has p rising, which is allowed.
- **Bruneton and Esposito-Farese 2007, arXiv:0705.4043** (first part read, through a text extractor). See 6.

None of these permits a falling p on the basis of an analysis. One published condition forbids it, as a sufficient condition for stability.

## 6. Separate scalar field, L = -F((d phi)^2)
L2 = F' phidot^2 - F' (d_perp phi)^2 - (F' + 2XF'')(d_par phi)^2, and F'(f^2) f = gN, so df/dgN = 1/(F' + 2XF''). No ghost and no radial gradient instability require F' > 0 and F' + 2XF'' > 0. So **the force must rise with gN**. It can level off only as a limit. On a falling branch radial waves grow at about c k. These are conditions (a) and (b) of Bruneton and Esposito-Farese, who note that their family with a force falling inward breaks (b) at large s, except in the constant-force limit. This covers a force that is a function of the local gN only, not density-dependent screening.

## Lean
`SHO9.lean`: 8 theorems, exit 0, standard axioms only. `SHO9_MUTATE.lean`: all 8 altered statements fail. Lean certifies the implications from the formula for A(theta): signs, p non-decreasing, divergent integral, unbounded rates for a falling p, matter coupling, rising scalar force. **It does not certify the derivation of A(theta)**; that rests on `sho9a`, `sho9b` and the match to published results.

## Limits
- Linear analysis on static backgrounds at rest in the clock's frame. How the growth ends is not computed.
- The condition binds only at accelerations that occur. A fall beyond the largest acceleration in nature is untested by this argument.
- Theories with other operators, such as a time derivative of the lapse or terms mixing a_i with K_ij, are not covered.
- The finite-region computation uses |A| << 1 and beta + lambda = 0.
- The literature search was short; absence of a further paper is not shown.

Confidence: about 97% in p' >= 0 as necessary within the stated theory. About 85% that no natural added term removes it.
