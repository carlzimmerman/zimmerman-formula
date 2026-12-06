# KDL1 LEDGER: every hypothesis tested, killed ones included

> kappa = 1/2 is FITTED and stays FITTED in the record until the owner decides otherwise. 5.41 FITTED. Footings never
> pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (691232003d). Notation: I1 = a0^2 / Lambda = kappa^2 / (8 pi); kappa = 1/2 <=> I1 = 1/(32 pi).
Each entry: statement (frozen or written before its algebra), script, result, attacks, decoy test, status, ledger rows.

---

## C1 VAR: variational / constraint coupling (frozen 691232003d; worked 2026-12-05)

**Starting assumption.** The Euler-Lagrange equations of the full action in (g, tau, P, lambda), its Bianchi identity and
its constraint chain hold every relation the action imposes among its constants.

**Script.** `scripts/verify_c1_var.py` -> `scripts/verify_c1_var.out`; `--mutate` -> `scripts/verify_c1_var_MUTATE.out`.

**Derivation, step by step.**
1. The Lagrangian density at fixed fields is a sum of terms each carrying one constant: Lambda only in -2 Lambda/(4K),
   a0 only in W, b only in F, mu_K only in the dust term. Every mixed second derivative with respect to two constants
   vanishes identically (lines a). So the field equations are additively separable in the constants; any relation
   between two constants would have to come from an integrability condition of the system, not from one equation.
2. On de Sitter (flat slicing, N = 1, P = 0, A = 0, Pi = 0, Q = 1) every clock-sector stress vanishes (W(0) = F(0) = 0,
   W'(0) = 0, Q - 1 = 0), and E4 gives Lambda = 3 H^2 as its only condition (lines b). E2 holds with A = 0 for every
   a0 because W'(0) = 0. None of a0, b, mu_K, gamma_L appears in the background conditions.
3. Known answers (KAV1 R3), reproduced: W = p^2/(2K) + p^3/(3 K a0) + ...; the Legendre dual is
   J = (a0^2/K)[u - ln(1+u)] = A^2/(2K) - A^3/(3 K a0) + ...; F = A_c Pi^6/(30 b^4) near 0 (lines c).
4. The quadratic Hessian of the clock sector about the background, in (K|P|, Pi, Q), is diag(-1/K, 0, mu_K^2/K): free of
   a0, b and Lambda. So the map T_s: a0 -> s a0 (Lambda, b, mu_K, L* fixed) sends every background and every linear
   solution to a solution (lines e). This is the scaling map under which a0 and rho_DE move separately, on the sector
   that a cosmological consistency condition could read.
5. The static weak branch with Lambda (Schwarzschild-de Sitter source GM/r^2 - Lambda r/3): the law's flux function
   x mu(x) = x^2/(1+x) is a monotone bijection of [0, inf), so a solution exists and is unique for every (a0, Lambda, M);
   the turnaround radius (3 GM/Lambda)^(1/3) is a0-free (lines d). No solvability condition links a0 and Lambda.
6. Bianchi: nabla_m (Lambda g^mn) = 0 identically for constant Lambda on an arbitrary metric (line b'); each additive
   piece is a scalar density, so each sector's stress is conserved on its own shell with no condition on the constants.
   The constraint algebra (DOF1: 6 first class, 12 second class) has the same rank for every value of the constants.

**What WOULD link them** (each already graded on the ledger): a four-form a0 (K208, free ratio); a multiplier enforcing
the target (K532; SLOT W = 4, K010 / K014); J(0) = Lambda (K205, KAV1 R1 / R2: zero mode or kappa ~ 1); sequestering
(K206, five orders short); a0 following a dark-energy field (AZT1: G0 FAILS); one scale for W and F (C6 below).

**Attacks.** Hidden assumption: that the static weak branch carries Lambda as GR's Schwarzschild-de Sitter source;
placed inside or outside mu, the existence argument is the same. Frame / gauge: the separability is a statement about
the Lagrangian density, gauge-free. Background: de Sitter, its linear sector and the static branch were checked; a
background with P != 0 everywhere (galaxies) contains a0 through u = |A|/a0 but Lambda only as a source, so again no
condition. Solar System / AZT1 / windows: no number produced. Circularity: none (nothing is fixed).

**Decoy test.** Every target passes equally: the construction is kappa-blind (T_s maps any kappa to any other).

**Status: KILLED** - a0, Lambda and b enter the action as additively separable constants and the background and linear
sector are blind to a0 and b, so no equation, constraint or Noether identity relates them. Ledger rows: K205, K010,
K014, K532, K534, K206, K208, K595, K665; KAV1 R0-R3 (reproduced as known answers).
