# D0PN2: the PPN-allowed corner of Form D0 once c2 > 0

Criteria D0PN2_CRITERIA.md (0f6697a916). Inputs: D0PN1's closed forms; bounds from Will 2014 Living Reviews
Table 4 (arXiv 1403.7377v1 HTML): |alpha_1| < 7e-5 (PSR J1738+0333), |alpha_2| < 2e-9 (millisecond pulsars).
Form D0 is NOT a record form. Adopts nothing.

- W0: EXCLUDED AS PASTED (c2 = 0 has no PPN limit, D0PN1).
- W1: ALLOWED REGION EXISTS, but only in a corner:
  K_B below about 1.75e-5 (alpha_1 -> -4 K_B as lam_s -> oo; at K_B = 1e-3 no lam_s works);
  lam_s >= 2.3e5 (K_B = 0) / 5.3e5 (K_B = 1e-5); c2 >= 0.075; and K2 = K2* (2.3e5 / 1.26e6) within a window
  of 107 / 580, i.e. 4.6e-4 of K2*.
- W2: TUNED (window / |K2*| < 1e-3): alpha_2's finite part must be cancelled by K2 to 1 part in about 2,200.
- Mutation (alpha_2 bound 2e-3): NOT TUNED, window x 1e6: bites.
- Lean: D0PN2.lean exit 0; D0PN2_MUTATE.lean exit 1.
- Code-path fixes before the result was read: sympy cannot solve |alpha_1| = bound symbolically, so -alpha_1 is
  solved (alpha_1 < 0 asserted); the K_B = 1e-3 row has no solution and is printed as NONE; a K_B = 1e-5 row
  was added as information.
- The bounds replace the 4e-5 alpha_1 bound I quoted from memory in D0PN1 (the source says 7e-5); D0PN1's
  reading does not change.
