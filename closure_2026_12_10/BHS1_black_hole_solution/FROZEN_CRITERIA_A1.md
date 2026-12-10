# BHS1 addendum A1 — can action (A) join a falling clock (near the mass) to a held clock (law zone)? (frozen criteria)

Committed ALONE, before any A1 script, Lean module or number. Carl's decision (2026-12-10): open addendum A1 to BHS1.
Information only: adopts nothing, changes no gate word, does not edit DRV1 files (a spine patch is written instead).
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled. Cold dark energy is a gravitating field
component.

## 1. Question

BHS1 found: near a hole the clock must fall (Painleve, Q = 1, zero acceleration); the law (DRV1 S2b) needs a held clock
with mu_K = 0. Is there ONE global static solution of action (A), point mass first, weak field, that is falling at
small r and held at large r? If so, what sets the transition radius r_t (r_M = sqrt(GM/a0), c^2/a0, L*, the BHS1
divergence coefficient, an energy comparison, or the integration constant C of the clock equation)? If r_t is forced,
compute it for the Sun, a wide binary (0.06 pc / L* = 25 pc), a galaxy and a satellite (KSD1) against P14 / P16.

## 2. Method

- **Weak-field reduction (sympy)** of BHS1's reduced Lagrangian: A = eps Phi, B = eps Psi, h' = sqrt(eps) w(r), q = 1.
  Expected (to check): Q - 1 = -eps E + O(eps^2) with E = Phi + w^2/2 (Bernoulli function of the clock flow), and the
  clock's orthonormal acceleration sigma = eps E' + O(eps^2). Then the clock sector is r^2 [mu_K^2 E^2/(2K) + J(E')]
  and the h equation is the first integral w * Ecal_E = C, Ecal_E = Euler-Lagrange expression in E.
- **Branches**: held (w = 0) and free (w != 0). Matching conditions at an interface from the weak form (r^2 P and
  Phi' continuous; P = J'(E')).
- **C = 0** analysed exactly (by hand + Lean); **C != 0** by numerical integration of the reduced ODEs in units
  G = M = a0 = 1 (r in r_M, speeds in v_f = (G M a0)^{1/4}): phantom mass m(r) (P flux), inflow speed w(r).
  Launch on the law branch at large r, integrate inward (Radau, rtol 1e-10), scan the flux F over decades and the
  launch speed around the slow manifold. Outcomes: reaches r -> 0 regular / P saturates (p = G m/r^2 -> a0, clock
  acceleration -> infinity) / w -> 0 (clock turns).
- mu_K > 0 in the law zone is not the law (FPC1 A5, BHS1 4c); A1 runs with mu_K = 0 except K0.

## 3. Controls

- **K0**: a0 -> 0 (J off) with mu_K > 0: the C = 0 clock equation must force E = 0, i.e. pure Painleve w^2 = 2GM/r.
- **K-law**: w = 0 everywhere must give back DRV1 S2b exactly (BHS1 4b).
- **MUTATE**: (M1) J'(x) bounded replaced by an unbounded J' (Newtonian-like J = x^2/2, no saturation): the C = 0
  NO-GO's saturation step must fail (a free core can then carry P flux); (M2) Lean twin with wrong statements exits 1.

## 4. Words

- transition: **FORCED** (r_t fixed by the action and M) / **FREE CONSTANT** (r_t set by an integration constant:
  name it and the boundary datum P14 / P16 then fix) / **NO JOINED SOLUTION** (no global regular static solution with a
  falling core and a held law zone);
- per item DERIVED / NUMERICAL / CITED / OPEN; P14 / S12d effect: DERIVES / DOES NOT DERIVE.

## 5. By-hand guess (before any code)

- Weak field: clock sector = r^2 [mu_K^2 E^2/(2K) + J(E')], E = Phi + w^2/2; metric equation
  (r^2 Phi'/K)' - (r^2 P)' = r^2 rho; clock equation w (r^2 P)' = -C (at mu_K = 0).
- **C = 0: NO JOINED SOLUTION (a theorem).** In a free zone (r^2 P)' = 0 (no phantom charge), and |P| < a0/K (J' is
  bounded), so a free core reaching r = 0 has r^2 P = 0 there, hence P = 0 at the interface; the held side has
  K P = g - g_N > 0. Contradiction. The law's P flux has no sink in a falling core.
- **C != 0**: the conserved clock current is the phantom density carried by the clock, r^2 rho_ph w = F. A held zone
  (w = 0) is then impossible; a nearly held zone (law to O(w^2)) exists with w = F/(r^2 rho_ph). Guess: inward the
  phantom flux saturates (p -> a0) in the Newtonian zone before the clock reaches free fall, so **no regular joined
  solution** for any F, or at best one tuned F; the transition, if any, is a FREE CONSTANT (F = inflow of phantom
  charge, i.e. the clock's inflow speed far out), not forced. P14 therefore stays a postulate: the boundary datum is
  the clock's velocity field (held vs falling) at the system, i.e. the flux F / the clock's speed relative to the body.
- For a star (regular centre) F must be 0 (nothing absorbs the charge in a static state); only a hole can swallow it.
- Words guessed: transition NO JOINED SOLUTION (C = 0 proved; C != 0 numerical); P14 DOES NOT DERIVE.
