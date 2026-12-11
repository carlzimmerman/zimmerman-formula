# BHS1 addendum A7 — D41 in Lean (integration by parts on the chart) and a locator for Hilbert (frozen criteria)

Committed ALONE, before any A7 script, Lean module or number. Carl's decision (2026-12-10): open addendum A7 to BHS1
(chain closure for DRV1 row S18; Lean certifies). DRV1 A17 (d4411d7da6) gives the route to the A14 word:
(1) a precise locator for `HilbertVariation`;
(2) D41 proved in Lean, or else D41 and Hilbert carried together as ONE cited classical statement, with the reason.
Information only: adopts nothing, changes no gate word, edits no DRV1 file (a patch is written instead). kappa = 1/2,
5.41 and L* stay POSTULATE-FITTED.

## 1. Hilbert locator (docstring of `HilbertVariation` and RESULT_A7)

- D. Hilbert, "Die Grundlagen der Physik (Erste Mitteilung)", Nachr. Ges. Wiss. Goettingen, Math.-Phys. Kl. (1915)
  395-407.
- Standard textbook statements:
  - delta(sqrt(-g) R) = sqrt(-g)(R_ab - (1/2) R g_ab) delta g^ab + total derivative;
  - delta int sqrt(-g)(R - 2 Lam) = int sqrt(-g)(G_ab + Lam g_ab) delta g^ab for compactly supported delta g.
- Locators: Wald, General Relativity (1984), Appendix E.1; Carroll, Spacetime and Geometry (2004), section 4.3;
  Landau and Lifshitz, The Classical Theory of Fields, section 95.
- Equation numbers are quoted only if checked against the book. Otherwise section-level locators are given, and that
  is stated as a departure.

## 2. D41 split into four Lean targets

Variations: smooth (ContDiff R top) fields delta-G^ab, delta-T, delta-P_c, delta-lambda on X = R^4, each with
`tsupport` a compact subset of the A6 chart domain D6 (r in US, sin theta > 0). The varied jet at x is
j0 x + eps * k x, where k x is the jet of the variation fields: G slot delta-G(x); dG slot pd c delta-G(x); T1 slot
pd a delta-T(x); T2 slot pd a (pd b delta-T)(x); P slot delta-P(x); dP slot pd b delta-P_c(x); lambda slot
delta-lambda(x).

- **(a) Combined line, pointwise.**
  - For any jet j with P = 0, dP = 0, det G < 0, Q > 0, and ANY direction k (all slots at once):
    HasDerivAt (eps -> Ldens (j + eps k)) (D j k) 0.
  - D j k = sum over slots of A6's slot coefficients times k's slot entries. The W kink is handled by W'(0) = 0;
    F is differentiable at 0.
- **(b) Pointwise integration-by-parts identity on the chart.**
  - For x in D6: D(j0 x, k x) = sum_mn ELg_mn delta-G^mn + ELT * 0-slot + sum_c ELP_c delta-P_c
    + ELlam delta-lambda + sum_b pd b J_b (x).
  - The flux is written explicitly: J_b = -gam F'(0) sqrt(-g) G^bc delta-P_c. The metric dG, clock T1 and T2 fluxes
    are proved zero on the background.
  - For x outside the supports, D = 0 and pd b J_b = 0.
- **(c) The divergences integrate to zero.** int_X pd b J_b = 0, via Mathlib's integration by parts for line
  derivatives (`integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable`) with compact support. Hence the
  first-variation integral int_X D = int_X (EL . delta-phi). With A6's hypotheses (W(0) = W'(0) = F(0) = 0) it is 0
  for every such variation, and Hilbert's integrated statement gives 0 for the gravity part.
- **(d) Interchange.** d/d eps int_X (Ldens(j0 + eps k) - Ldens(j0)) at 0 equals int_X D. Extra hypotheses allowed:
  W, F of class C^1. Mathlib's `hasDerivAt_integral_of_dominated_loc_of_lip` (or the primed Lipschitz-at-the-base
  form).

## 3. Checks

- **K0 (sympy):**
  - (i) the combined-line derivative of the same jet density along all slots at once, against the Lean formula, on
    random rational jets;
  - (ii) the pointwise identity (b) on the PG SdS chart at random points with explicit polynomial-bump variations;
  - (iii) a numerical quadrature of int D over a box for a bump variation, expected 0.
- **MUTATE twin `BHS1_A7_MUTATE.lean`:** the flux with the wrong sign (+gam) in (b), and the combined-line derivative
  without the dP term in (a). It must fail (exit 1).
- Standard axioms, zero sorry; lakefile.toml re-read before any edit; actual memory (footprint) reported beside
  maximum RSS.

## 4. Words

- **S18 PROVED MODULO HILBERT (cited, D41 proved)**: (a), (b), (c) and (d) all in Lean, and the locator given.
- **S18 PROVED MODULO ONE CITED STATEMENT**: (a), (b), (c) in Lean, (d) not. The interchange of d/d eps and the
  integral is then carried with Hilbert as one cited classical statement: "the first variation of the action is the
  integral of the pointwise variation, and for sqrt(-g)(R - 2 Lam) it equals int sqrt(-g)(G + Lam g) delta g". The
  result says why (d) was out of reach.
- **NOT DONE (which target)**: any of (a), (b), (c) missing.
- By-hand guess: (a)-(c) reachable; (d) is the hard part, because a uniform Lipschitz bound in eps over the support
  needs joint continuity of the whole jet machinery. The guess is MODULO ONE CITED STATEMENT, with a fair chance of
  the full word.
