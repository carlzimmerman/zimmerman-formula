# KAP32 amendments and POST HOC notes

Kept apart from the frozen criteria (CRITERIA.md, sha256 in CRITERIA_SHA256.txt, commit 8e5b2ea4ba). Nothing here can
earn DERIVES. kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## A1 implementation choices (made while writing kap32.py, before any graded number)

- P4: the bulk energy of the mass is its Komar energy M c^2; the universal acceleration is read as G M / r^2 on the
  equality sphere, accepted only if r drops out (it does: M cancels for P4 and P5, not for P6, P7, P8b).
- P7: the Gauss-Bonnet density of vacuum Schwarzschild is its Kretschmann scalar 48 G^2 M^2 / (c^4 r^6) (Ricci-flat);
  de Sitter's is 24 / L^4 (KA4 uses it). The Weyl^2 variant has no solution because C^2 = 0 in de Sitter.
- P8: the boundary acceleration is the weak-field static-observer acceleration in Schwarzschild-de Sitter,
  a / c^2 = G M / (c^2 r^2) - r / L^2. P8a restates P1 and is listed so the GHY route is not missed.
- T1 is graded on the 13 linear-class outputs (P1, P2, P3 and its two variants, P4 and three variants, P5, P5v1, P8a,
  P11): each kappa / sqrt(8 pi / 3) tested for "rational x pi^n" with n in [-4, 4]. The impossibility of
  q^2 = 3 / (32 pi) for such q uses the transcendence of pi (Lindemann 1882); it is cited, not machine-checked.
- Pool counts carry multiplicity (for example 1^(+1) and 1^(-1) are separate forms); distinct values are reported beside
  them, as the criteria ask.
- The MUTATE run also fails KA5 (dS equipartition), as it must once the temperature's 2 pi is dropped. Exit 1.

## POST HOC (thought of after the numbers, or not in the frozen list)

- PH1 The pool's 16 exact hits for 1/2 all use a square-root factor (sqrt(32 pi), sqrt(8 pi), sqrt(2 pi), ...) or the
  base c^2 sqrt(Lambda) with one. Each is the identity a0^2 / c^4 = Lambda / (32 pi) written another way. None is a
  principle. The linear class (exponents +-1) has 0 exact hits, as T1 says.
- PH2 The k05 reading a0 = c^2 / (2 R*) with R* = c / sqrt(G rho_DE) = sqrt(8 pi / Lambda) is exactly 1/2. It is the
  same identity: R* is not a horizon of any Schwarzschild-de Sitter spacetime (k05 S2, H1 FAILED). Recorded as
  NOT A DERIVATION (a ratio). It was known before freezing; it is listed here, not in the table, because it is not a
  principle.
- PH3 A "cube of vacuum at its own Schwarzschild radius" (M = rho R^3, R = 2 G M / c^2, a0 = c^2 / (2 R)) was thought of
  while planning and was not frozen. It gives kappa = 1/sqrt(2) = 0.707 (out of band). POST HOC; it does not reach 1/2.
- PH4 What the outputs show, read afterwards: a principle that is linear in the horizon (a temperature, a wavelength, a
  dof count, a surface gravity) can only give kappa = sqrt(8 pi / 3) x rational x pi^n. To get exactly 1/2 a principle
  must be quadratic in a0 (an energy density or action density comparison) and must carry a 1/(32 pi) in its
  comparison, which is the 4 restated. The 1/(32 pi G) of the graviton kinetic term does not supply it: with the
  Newtonian normalisation h = 2 Phi / c^2 it gives back a0^2 / (8 pi G), the P9 row.
