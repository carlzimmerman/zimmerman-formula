# D0PN3: wave speeds of Form D0's one PPN-allowed corner

Criteria D0PN3_CRITERIA.md (9c64b70366); run bb150aefe2; departure D1 (POST RESULT) committed alone before
its run. Sources: Jacobson, "Einstein-aether gravity: a status report", arXiv 0801.1547v2 HTML, Eqs. (11)-(13)
and section 4 (Cherenkov: squared speeds must be >= 1). Form D0 is NOT a record form. Adopts nothing.

- Control PASS: the solver's vacuum roots equal Eqs. (11)-(13) exactly at three generic Einstein-aether points.
- Corner points P1 (c2 = 0.0759) and P2 (c2 = 1), K_B = 1e-5, lam_s = 5.39e5, K2 = K2* (D0PN2):
  GW170817 PASSES (spin-2 and spin-1 at s^2 = 1 exactly); REAL FREQUENCIES; **CHERENKOV FAILS**: a slow mode at
  s^2 = 0.4261 (s = 0.65 c). The fast spin-0 mode is at s^2 = 6.8e3 / 4.0e4.
- D1 (post result): the slow mode stays subluminal across the corner: deficit 1 - s^2 = 0.058, 5.9e-4, 2.3e-5 at
  K_B = 1e-6, 1e-8, 1e-10 (lam_s at its alpha_1 minimum, K2 = K2*). s^2 agrees with 1/(1 + K_B lam_s/4) to 1 %, as
  frozen, but at K_B = 1e-10 the deficit is 4x that formula's: the deficit shrinks more slowly than K_B. Every
  graded deficit is >= 1e-5, against the ~1e-15 ultra-high-energy cosmic rays allow.
- Mutation (c3 = +K_B): the spin-1 root moves 1 -> 1.00002: bites.
- Mode energies not computed. K_B = 0 exactly is outside the domain (c14 = 0: infinite aether speeds).
- Lean: D0PN3.lean exit 0; D0PN3_MUTATE.lean exit 1.

Reading with D0PN1 / D0PN2: Form D0 as pasted (c2 = 0) has no PPN limit; the only alpha-allowed corner (c2 > 0,
K2 tuned to 4.6e-4) carries a subluminal mode that fails the Cherenkov bound at every graded point. No corner of
Form D0 graded here passes alpha_1, alpha_2, GW170817 and Cherenkov together.
