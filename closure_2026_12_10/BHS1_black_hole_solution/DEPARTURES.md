# BHS1 departures from FROZEN_CRITERIA.md (origin a3ffa49f07)

- **D1 (memory).** The first `bhs1_derive.py` (symbolic simplify of the full EL with a generic j(|a|^2)) reached
  6.3 GB RSS after 21 min and was killed (cap 4 GB). Rewritten: J as a polynomial j1 sigma + j2 sigma^2 + j3 sigma^3 in
  the signed orthonormal acceleration sigma, numeric spot checks where sympy cannot fold square roots. Peak RSS of the
  run used: 0.17 GB. No number from the killed run is used.
- **D2 (K1).** The frozen BBM form (from memory) fails the derived equations; K1 is reported FAIL. Post hoc, the same
  shape solves them exactly with (1 + 2 r_u/r0)^2 = (2 - c14)/(2(1 - c13)); the rational values (35/64, 91/144, 5/12,
  5/8 at the tested couplings) were read off nsolve roots, so the closed form is inferred, not derived symbolically.
  It does not depend on c1 at fixed c13, c14 (checked at two c1 values).
- **D3 (sympy folding).** `G + Lambda g == 0` prints False and the stealth flux prints unsimplified because sympy does
  not reduce sqrt((Lambda r^3 + 6M)^2) for symbolic positive symbols; both are evaluated at 40 digits at three radii
  (0.0). R - 4 Lambda = 0 likewise.
- **D4 (stiffness).** gamma_L F(Pi) is not in the reduced Lagrangian. F(Pi) = [max(Pi, 0)]^2/2 is quadratic in P
  (Pi = D.P is linear), so its first variation vanishes at P = 0: the stealth result holds for any gamma_L. The held-clock
  weak-field check is the unscreened (gamma_L = 0) case.
- **D5 (P sector by its Legendre maximum).** P is eliminated through J = max_P (P.A - W) (QX17 K0). Valid where the
  P equation is algebraic (gamma_L = 0 or P = 0), which covers both families computed.
- **D6 (non-analytic J).** The law's J = (a0^2/K)[x - ln(1 + x)], x = |sigma|/a0, has a |sigma|^3 term, so it is C^2 but
  not analytic at sigma = 0. The Euler-Lagrange equations use J' and J'' only, both continuous, and J'(0) = 0; the
  polynomial check covers the dependence through sigma^3. The stealth residual is j1 x (explicit factor) for every j2,
  j3.
- **D7 (E family).** Only q = 1 (E = 1) was run in sympy. For u_t = -E, h' = sqrt(E^2 - f)/f gives Q = 1 by the same
  algebra (Lean `pg_norm` is the E = 1 case), and a unit-norm gradient is geodesic, so every E >= 1 is a stealth clock;
  E = 1 is the one at rest at infinity (de Sitter's flat slicing at large r). Hand argument, not run.
- **D8 (M2).** The ghost statement under the flipped sign rests on HLT1's chi formula, not recomputed here.
- **D9 (EHT numbers).** Quoted from memory, no network (PROVISIONAL), as the criteria allowed.
- **D10 (held-clock shadow).** 9 a0 GM/c^4 is a first-order estimate (delta f = 2 a0 r/c^2 at r = 3M, constant of the
  potential absorbed in the time scaling); no held-clock metric was solved. It is printed beside, not graded.
- **D11 (K0 converse).** The GR reduced equations are printed; their solution (Schwarzschild) is quoted, not obtained
  by dsolve.
- **D12 (C != 0 universal horizon).** The statement that u_t = 0 needs r -> 0 in the accreting branch is hand algebra in
  the test-field limit (fixed Schwarzschild), not a solved branch.
