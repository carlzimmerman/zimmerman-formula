# H2N4 response to H2N3's findings S1-S6

The review is `closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md` (cited "REVIEW" with line numbers).
H2N2's and H2N3's files are not edited. Below: each finding, the corrected statement in one or two sentences, H2N3's
numbers with file and line, and which theorem in `H2N4.lean` covers it. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. This lane changes no word in any table and adopts nothing.

## S1: what `H2N2.lean` certifies (REVIEW lines 47-52)

- **Corrected statement.** `H2N2.lean` T1 / T2 are finite-sum algebra given `hQ : 0 <= Q`. With H2N4, the step
  behind `hQ` (A^-1 - K L^-1 PSD from H >= K) is proved in Lean for the discretised operators, any dimension; in the
  continuum it is still assumed.
- **H2N3's numbers.** REVIEW line 48: `hQ : 0 <= Q`, m Q = <u, (A_H^-1 - K L^-1) u>; REVIEW line 194 (Lean section):
  "Only the phrasing of T2 overstates".
- **Covered by.** `Td_assembly` (i), (ii), (iv); `Td_scaled` (with H2N3's volume scaling S = W^(1/2)); `Td_floor`
  (the plain-norm floor with G = diag(g) >= c0).

## S2: I4 is structural (REVIEW lines 53-60)

- **Corrected statement.** H >= K holds identically wherever |Y| < 1, because M_T = 1/(1 - |Y|) >= 1 and
  M_L = 1/(1 - |Y|)^2 >= 1. What a background has to supply is only |Y| < 1.
- **H2N3's numbers.** REVIEW line 59: max |Y| is 3.16e-6 / 2.41e-6 on B4 and 0.902 / 0.885 on B5 (canonical / alt);
  `h2n3_check.out` lines 120, 129, 138, 147 (`maxY_raw` 3.1629876e-06, 0.90156551, 2.4105420e-06, 0.88528896).
- **Covered by.** `Ta_MT`, `Ta_ML`, `Ta_H` (H = K diag(M_L, M_T, M_T) has H - K 1 PSD), `Ta_rotated` (any orthonormal
  frame), `Td_diag_instance` (per-face M >= 1 gives the T-d hypothesis). |Y| < 1 on B4 / B5 stays a numerical check
  by H2N3; Lean does not certify it. The B3 case M_T = 1 + |v| >= 1 enters `Td_diag_instance` through M >= 1 directly.

## S3: what the P9 word rests on (REVIEW lines 61-63)

- **Corrected statement.** The P9 row's "STEP 2 MET" rests on the mu_K = 0 operator bound V >= G, H2N1's pointwise P9
  lines (carried), and the positive P9 principal coefficient; no operator positivity at mu_K = 1e9 / Mpc is shown, and
  the P9 per-l operator is negative on every resolved mode of B4 / B5 (the Jeans branch).
- **H2N3's numbers.** REVIEW lines 27-30 (L3); H2N1's P9 negative modes as cited at REVIEW line 63.
- **Covered by.** `Td_assembly` covers the mu_K = 0 bound only (finite-dimensional). Nothing here grades P9 positivity.

## S4: the 10 mu_K cut is domain-dependent (REVIEW lines 64-74)

- **Corrected statement.** H2N1's frozen G5 cut |xi| >= 10 mu_K separates gradient from Jeans roots only on the chosen
  graded domain; the criterion that separates them everywhere is the k-independent floor of S5.
- **H2N3's numbers.** REVIEW lines 65-67 and `h2n3_p9_jeans_edge.out` lines 2 and 11: the root at |xi| = 10 mu_K at the
  B4 edge 1e4 L* is +1.1582e-01 (canonical) / +1.9346e-02 (alt); it turns negative between 1.3e4 and 1.4e4 L*
  (canonical, lines 5-6) and between 1.1e4 and 1.2e4 L* (alt, lines 12-13); the minimum root over k is -9.9010e-01,
  above -K = -1, at every radius listed. REVIEW line 72: 10 mu_K = 2.2e5 / L*.
- **Covered by.** No theorem here evaluates the cut. `Te_jeans` gives the floor that replaces it as the separating
  criterion (S5).

## S5: the Jeans floor (REVIEW lines 75-83)

- **Corrected statement.** If x^T V9 x >= -K x^T L^-1 x and A <= rho_max L (A, L positive definite), then every
  Rayleigh quotient omega^2 = x^T V9 x / x^T A^-1 x is >= -K rho_max, so the growth rate is at most sqrt(K rho_max) at
  every k.
- **H2N3's numbers.** REVIEW lines 82-83: H2N1's numbers sit on this floor, -5.84e-4 against -6.03e-4 on B4.
- **Covered by.** `Te_scalar` and `Te_jeans` (finite-dimensional, any n). The hypothesis x^T V9 x >= -K x^T L^-1 x
  (H2N2's D5 in operator form) is taken as given, not proved here; its scalar core is H2N2's T4.

## S6: conditions of the monotonicity step (REVIEW lines 84-91)

- **Corrected statement.** In finite dimension the step is: for positive definite A <= B, B^-1 <= A^-1, with no further
  condition; it is proved in Lean over ℝ (`Tc_inv_antitone`) and taken from Mathlib over ℂ (`Tc_mathlib_complex`, from
  `CStarAlgebra.ringInverse_le_ringInverse`). In the continuum it needs Kato VI 2.6's form version, equal form domains
  (H bounded and bounded below, |Y| <= Ymax < 1) and the Dirichlet outer face; that version is not in Lean here.
- **H2N3's numbers.** REVIEW lines 85-91 (the statement (B + t)^-1 <= (A + t)^-1; same form domain; t = 0 allowed by
  the Dirichlet outer face; on an unbounded domain only a form inequality on a core).
- **Covered by.** `Tc_inv_antitone`, `Tc_mathlib_complex` (finite-dimensional). In `Td_assembly` the Dirichlet outer
  face appears only as the hypothesis `Function.Injective D.mulVec`, which is what makes D^T F D and D^T Ai D positive
  definite. The continuum version is not certified.
