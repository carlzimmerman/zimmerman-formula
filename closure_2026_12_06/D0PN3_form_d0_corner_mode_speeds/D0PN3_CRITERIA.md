# D0PN3: wave speeds of the one PPN-allowed corner of Form D0 (criteria, frozen before the outcome)

Owner: "swing another one" (2026-12-07), after D0PN2 (origin 254aae4de3): the corner K_B <~ 1.75e-5,
lam_s >~ 2.3e5, c2 >~ 0.075, K2 tuned to 4.6e-4. Form D0 is NOT a record form. Adopts nothing.

## Method
D0PN1's linear system (d0pn1.py imported unchanged) with no source: rows = the 10 field equations, columns
= the 7 gauge-fixed amplitudes, omega = s k. Mode speeds s^2 = roots of the gcd of the 7x7 minors (where the
system has a non-zero solution). The y-odd sector is not built; by rotation it repeats the speeds found.

## Control (must pass before any Form D0 speed is read)
Einstein-aether (scalar off) at three generic rational points: the roots equal the squared speeds of
Jacobson, "Einstein-aether gravity: a status report" (arXiv 0801.1547v2 HTML) Eqs. (11)-(13):
spin-2 1/(1 - c13); spin-1 (2c1 - c1^2 + c3^2)/(2 c14 (1 - c13)); spin-0 c123(2 - c14)/(c14 (1 - c13)(2 + c13 + 3c2)),
with the c4 sign s4 = -1 (their (+---) +c4 term, as D0PN1). Extra roots beyond these three: GRADER FAILED.

## Points graded (from D0PN2's rows; K2 = K2* exactly as printed there, rationalised)
P1: K_B = 1e-5, lam_s = 1.01 x 5.333e5, c2 = 0.0759 (c2_min), K2 = 1.26401e6.
P2: same with c2 = 1 (c2 well inside the corner).

## Words per point
- GW170817: spin-2 s^2 = 1 exactly -> PASSES; else FAILS (|c_T - 1| < 1e-15).
- REAL FREQUENCIES if every s^2 >= 0; else GRADIENT UNSTABLE.
- CHERENKOV: every non-tensor s^2 >= 1 -> NO CHERENKOV; any s^2 < 1 -> CHERENKOV FAILS (the review's
  requirement; ultra-high-energy cosmic rays allow at most an extremely small deficit).
- Mode energies are NOT computed here (stated, not graded).
## Mutation: c3 = +K_B (spin-1 speed moves off 1) -- the spin-1 root must change.
