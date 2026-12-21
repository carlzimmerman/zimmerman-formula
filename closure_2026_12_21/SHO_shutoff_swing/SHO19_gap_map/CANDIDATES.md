# SHO19 candidates, round 1

Written before any script of this lane computed a kappa. Not edited afterwards; later rounds are in CANDIDATES_R2.md.

**Not blind.** The target, the window and all earlier lanes were read first. While choosing the entries I did rough algebra in my head. What
I expected is stated in each entry. No entry was left out because of its expected value.

Units: accelerations in a0. x = total pull, y = Newtonian pull, mu = y/x, p = x - y. a = a0/c^2. Energy function of the static law
W(x) = V + Int_0^x 2 s mu(s) ds, in units a0^2/(8 pi G); V is the vacuum energy, so kappa^2 = 8 pi/V (canonical, rho = dark energy).
alt = the same a0 divided by c sqrt(G rho_crit) = canonical times sqrt(0.685). For a pure de Sitter state of rate H,
kappa = sqrt(8 pi/3) a0/(c H).

## Regions these entries probe

- **A. One function for both jobs, no constant.** The law's function is also used, unchanged, on the expansion side, and flat empty space is
  exact (V = 0). The dark energy must then come out of the law itself. This removes the zero mode by premise.
- **B. A symmetry that exchanges the vacuum constant with the Newtonian term.** It acts on the constant, so the constant is no longer free.
- **C. Selection by observers.** Lambda varies from place to place, a0 does not; what is seen is typical of places where galaxies form.

## C1 (region A). Torsion-type gravity f(T), same function on both sides
1. L = (c^4/16 pi G) f(T). Static weak field: T = -2 |grad Phi|^2/c^4. Expansion: T = -6 H^2/c^2.
2. f(T) = a^2 F(u), u^2 = |T|/(2 a^2), F(u) = Int_0^u 2 s mu(s) ds with the adopted mu. No constant: F(0) = 0.
3. Empty space expands at the rate that solves the time-time equation: 2 u^2 mu(u) = F(u), u = sqrt 3 H c/a0.
Formula: kappa = sqrt(8 pi/3) sqrt 3/u. Expected: I think there is no solution for a rising mu.
Nearest rows: K608 (f(T) with a free power n), K661, K621. Differs: the function is the measured law itself, nothing is free.

## C2 (region A). Clock theory with the single scalar (grad u)^2
1. The clock's one kinetic scalar is Q = (nabla_m u_n)(nabla^m u^n) = K_ij K^ij - a_i a^i: relative strength of expansion and acceleration
   is fixed at 1 by using one scalar. L = (c^4/16 pi G)[R - 2J], J the adopted function with J(0) = 0.
2. J is continued to the expansion side either evenly, J(-Y) = J(Y), or oddly, J(-Y) = -J(Y).
3. Time-time equation of an empty universe, K_ij K^ij = 3 H^2.
Formula: root u = sqrt 3 H c/a0, kappa as in C1. Expected: the even case is the same equation as C1; the odd case has no solution either.
Nearest rows: K701 (same scalar, stability only), K728 (one aether function, negative side free), K749 (coefficients free). Differs: both the
relative strength and the continuation are fixed, no constant.

## C3 (region B). Inversion symmetry, simplest closed form
1. W is unchanged by x -> b/x up to the weight that keeps Newton: W(x) = (x^2/b) W(b/x). (An exchange of weak and strong field. Weight 2 and the
   factor 1/b follow from asking that the map done twice is nothing and that Newton's x^2 is an image.)
2. Newton at strong field, W -> x^2. Then W(0) = V = b: the vacuum constant is the image of the Newtonian term.
3. Deep law: W = V + (2/3) x^3 + ... Simplest function with both: W = (b^3 + 2 b^2 x^3 + x^6)^(1/3); it is a perfect square only for b = 1.
Formula: kappa^2 = 8 pi/b, with b = 1 from the perfect square: W = (1 + x^3)^(2/3). Seen by hand before writing: kappa = sqrt(8 pi) = 5.01.
Nearest rows: K060 (exchange of two metrics), K733 (duality of force laws), SHO3 C8 (self-dual sum). Differs: the map acts on the energy
including its constant, so it ties V.

## C4 (region B). Inversion symmetry, measured law below the self-dual point
1. and 2. as C3. 3'. W follows the adopted law x/(1+x) from 0 to the self-dual point s = sqrt b; above it the symmetry gives W.
4. W has no corner at s. This needs s W'(s) = W(s), one equation for the one unknown s.
Formula: s^2 + F(s) = 2 s^2 mu(s), kappa^2 = 8 pi/s^2. Expected: algebra by hand reduces it to ln(1+s) = s/(1+s), solved only by s = 0.
Nearest rows: SHO1 (law with an end X), K040, K247 (turn-off point free). Differs: the end is not chosen, the symmetry sets it.

## C5 (region B). Inversion acting on the source side
1. Same symmetry for the function of the Newtonian pull, U(y) = -V + Int_0^y 2 x(y') dy' (the quasi-linear form; the constant enters with the
   other sign). The map must send -V to +y^2, so it carries a minus sign: U(y) = -(y^2/b) U(b/y), V = b.
2. Adopted law below the self-dual point, where the symmetry forces U(sqrt b) = 0.
Formula: Int_0^s 2 x dy = s^2, kappa^2 = 8 pi/s^2. Expected: no solution, because x >= y.
Nearest rows: K753, K249, K026. Differs: as C3.

## C6 (region C). Largest Lambda that still lets a galaxy hold together
1. rho_Lambda varies with a flat prior, a0 is fixed; observers need a bound galaxy of baryon mass M.
2. Bound: the radius where the push Lambda c^2 r/3 balances the pull must exceed sqrt(G M/a0). The typical Lambda is near the largest allowed.
Formula: deep law: (c H)^2 = a0^2 / (v/c)^2 with v^4 = G M a0, so kappa = sqrt(8 pi/3) v/c. Expected: of order 1e-3 and mass-dependent.
Nearest rows: K736 (same balance, no selection), K112, K206. Differs: the prior and the selection.
