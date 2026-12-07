# D0PN2: is there any PPN-allowed corner of Form D0 once c2 > 0? (criteria, frozen before the outcome)

Owner: "swing another one" (2026-12-07), after D0PN1 (origin 3e9764d455). Form D0 is NOT a record form; the
relativistic programme stays closed. Adopts nothing.

## Inputs
- D0PN1's closed forms (d0pn1.out, unchanged): alpha_1(K_B, lam_s); alpha_2(K_B, lam_s, K2, c2) = A/c2 + B.
- Bounds, Will 2014 Living Reviews Table 4 (arXiv 1403.7377v1 HTML, read 2026-12-07): |alpha_1| < 7e-5
  (PSR J1738+0333; LLR 1e-4), |alpha_2| < 2e-9 (millisecond pulsars). gamma = 1 exactly in Form D0.
- Domain: 0 <= K_B < 2, lam_s > 0, c2 > 0, K2 real.

## Words
- W0 (as pasted, c2 = 0): carried from D0PN1: NO PPN LIMIT -> EXCLUDED AS PASTED.
- W1 (c2 > 0): ALLOWED REGION EXISTS if some domain point meets both bounds; else NONE.
- W2 (if W1 exists): the alpha_2 condition is met only if |B| < 2e-9; B is linear in K2, so K2 must sit in a
  window around K2* (B = 0). TUNED if the window's full width / |K2*| < 1e-3; else NOT TUNED. Printed with
  the lam_s needed by alpha_1 and the c2 needed by A/c2 at the corner K_B -> 0 and at K_B = 1e-3.
## Control: planted alpha's (GR: both zero) give ALLOWED; a theory with alpha_1 = -4 (K_B = 1, scalar off) gives NONE.
## Mutation: bound on alpha_2 loosened to 2e-3: the TUNED word must change or the window grow by 1e6.
