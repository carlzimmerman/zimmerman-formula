# SHO34 candidates, round 1

Written before the script. Not blind: kappa = 1/2, the window and the numbers in "known by hand" are known.

## Notation

x = pull/a0, p(x) the extra pull, P(x) = Int_0^x p. The law's static Lagrangian is L = -F(x) a0^2/(8 pi G), F = V - 2P. V is the vacuum constant, kappa^2 = 8 pi/V.
Adopted law: p = x/(1+x), P = x - ln(1+x). Rescaling the metric gives the trace of the law's stress: T = -(4F - x F') = -4V + 8P - 2xp, up to total derivatives.
m = 8 pi G rho_m c^2/a0^2 (all pressureless matter, the cold dark energy included). < > is a spacetime average.

## A. Global constraints

| id | action or constraint | what V becomes |
|---|---|---|
| A1 | S = Int sqrt(-g)[R/2 - Lam - s^4 L(g/s^2)] + sigma(Lam/(s^4 mu^4)), law and matter in L (1309.6562) | V = <2P - xp/2> - <m>/4 |
| A2 | S = eta Int sqrt(-g) L_total + four-form (1703.09715; also the volume-divided action, 0905.0661) | V = <2P - xp> + (<T_m>/2 - <L_m>) |
| A3 | global multiplier on the law alone: eta Int sqrt(-g) F = 0 | V = 2<P>, volume average (K206's neighbour) |
| A4 | the same, weighted with the law's own field energy: eta Int sqrt(-g) x^2 F = 0 | V = 2<P> with weight x^2 |
| A5 | weighted with the cold component: eta Int sqrt(-g) rho_c F = 0 | V = 2<P> with weight rho_c |
| A6 | average over the horizon volume of an empty universe, observers at rest in the static patch: x^2 = (V/3) u^2/(1-u^2), weight 3u^2 du | V = <2P>, a closed equation for V |
| A7 | a0 itself is a global variable: dS/da0 = 0 | <2F - xF'> = 0, V = <2P - xp> |
| A8 | local four-form versions (1505.01492, 1606.04958) | repeat of K279, K303 |
| A9 | A1 to A3 with the average over the whole future | limit of the above |

## B. Logarithms

| id | action | what is asked |
|---|---|---|
| B1 | hidden confining gauge sector, scale Lam = M_P exp(-8 pi^2/(b g^2)), coupled to the square of the pull: L = -X O1 - H, X = g^2/(8 pi G) | sign of the energy, sign of d mu/dx |
| B2 | scale-invariant field chi: L = -Z(ln chi) X - chi^4 (u0 + B ln chi). No constant is allowed | V from the symmetry |
| B3 | phonon of a hidden condensate: L = Lam^4 F(grad theta/Lam) - alpha Lam theta rho_m/M_P (form of 1507.01019), empty energy c_rho Lam^4 | V = c_rho/alpha^6 |
| B4 | field of mass m, m^4 = xi a0^2 M_P^2, energy (m^4/64 pi^2) ln(M_P^2/m^2) | V |
| B5 | J's constant runs: dV/dln(scale) = -b, V = 0 at the Planck acceleration: V = b ln(a_P/a0) | b |
| B6 | horizon entropy S: V = ln S; also a log term in S used as a source | V, size of the source |
| B7 | order-one coupling of the pull itself to a current of the hidden sector, grad Phi . J | the acceleration at which it responds |

## Known by hand before the script (not blind)

- A1: matter term negative. A2 with L_m = 0: negative; with L_m = -rho_m it would be positive and of order the critical density. A6: the bound kappa > 2.17 for a law with level a0. A4: about 1e-6.
- B3: V = 1 at alpha = c_rho = 1, kappa 5.0; alpha^2 = 1/6 gives about 0.34. B4: V about 0.22 xi. B5 with b = 1: 0.42 (SHO26). B6: V about 282, kappa about 0.30.
- B7: response at about c^2 divided by the length hbar c/Lam, far above a0.
- The class proof wanted for B1: a ground-state energy that is a minimum over states and linear in X bends downward, so mu cannot rise.
