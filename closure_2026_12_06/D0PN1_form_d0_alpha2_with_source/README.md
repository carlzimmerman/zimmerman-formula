# D0PN1: alpha_1 and alpha_2 of the pasted "Form D0" with a matter source

Owner go: ../OWNER_DECISION_2026-12-06c_D0PN1_OPEN.md. Criteria D0PN1_CRITERIA.md (f4942cec2e); departures
D-pre (a08fb00ed2, before any Form D0 number) and D1 (4998e0879f, POST RESULT). Form D0 (zero-condensate
AeST, as pasted) is NOT a record form. The relativistic programme stays closed. Adopts nothing.

## Method
Linear theory about flat space with a matter source moving at v in the aether frame, one Fourier mode,
quadratic action from the full covariant terms (sympy), PPN gauge (isotropic g_ij, no chi_,00 in g00).

## Controls: PASS
- GR: G_N = G, gamma = 1, alpha_1 = alpha_2 = 0.
- Einstein-aether at three generic rational (c1..c4): G_N, alpha_1, alpha_2 equal Foster & Jacobson's printed
  Eqs. (3), (10), (11) exactly (s4 = -1, their (+---) c4 sign). The criteria's alpha_2 reference was quoted
  from memory and was wrong; corrected to the printed Eq. (11) before any Form D0 number (D-pre).

## Form D0 (scalar on, c1 = K_B, c3 = -K_B, c4 = 0)
| quantity | result |
|---|---|
| G_N / G | 2(K_B - lam - 2) / (lam (K_B - 2)) |
| gamma | 1 |
| alpha_1 | 4(K_B lam - 2 K_B + 4)/(K_B - lam - 2): NOT -4 K_B; the scalar renormalises G_N but not g0i. At K_B -> 0 it is -16/(lam + 2), so |alpha_1| < 4e-5 needs lam_s of order 4e5 |
| alpha_2, c2 > 0 | closed form in d0pn1.out; c2 alpha_2 -> (K_B^2 lam^2 - 4 K_B^2 lam + 4 K_B^2 + 8 K_B lam - 16 K_B + 16)/(lam (K_B^2 - K_B lam - 4 K_B + 2 lam + 4)), nonzero: **H2 DIVERGES AS 1/c2** |
| H1, c2 = 0 (frozen word) | UNIQUE IN THE METRIC, alpha_2 = 0 with GR values; but see D1 |
| D1 (post result) | at c2 = 0 the aether perturbation dA^z ~ 1/v_z, and G_N/G jumps from 2(K_B - lam - 2)/(lam (K_B - 2)) for a static source (dA^z free) to 1 for any moving source: **NO SLOW-MOTION LIMIT AT c2 = 0; the PPN expansion does not exist there** |

Reading: the make-or-break "alpha_2 at c2 = 0" has no finite answer. For small c2 > 0 alpha_2 ~ 1/c2
(against |alpha_2| < 2e-9, quoted from memory, not re-checked), and at c2 = 0 itself the weak-field expansion
breaks down. Separately, the pasted alpha_1 = -4 K_B holds only with the scalar off.

## Mutation (c3 = +K_B)
The frozen expectation (alpha_1 moves) does NOT hold: alpha_1 depends on c3 only through c3^2, a design error
in the mutation. The mutation does bite H2: c2 alpha_2 -> 0, the word flips to FINITE LIMIT (c123 no longer
vanishes at c2 = 0). d0pn1_MUTATE.out.

## Lean
D0PN1.lean (exit 0, no sorry, no axiom, decide only): H2 divergence (1521/551 != 0 at K_B 1/10, lam 1, K2 1),
scalar changes alpha_1 (-156/29 vs -2/5), alpha_1 outside the quoted bound, D1 power -1, D1 jump (58/19 vs 1).
D0PN1_MUTATE.lean fails as it must (exit 1).

## Files
d0pn1.py / .out / .json (byte-reproducible), d0pn1_d1.py / .out, d0pn1_MUTATE.out, D0PN1.lean, D0PN1_MUTATE.lean
and their *_lean.out.
