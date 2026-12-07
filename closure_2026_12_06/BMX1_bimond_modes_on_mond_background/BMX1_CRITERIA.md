# BMX1: BIMOND's modes on a static MOND background (criteria, frozen before the outcome)

Owner: "Yes, open it" (2026-12-07 UTC, OWNER_DECISION_2026-12-06d_BMX1_OPEN.md). BIMOND is NOT a record
form (rebuild_2026_10_22/AX1_action_for_law/BIMOND: FAIL). Adopts nothing. Not blind: I have read a
pasted beta = 0 computation (det of a 7x7 gauge-fixed matrix c_nl kx^4 w^6 (w^2 - k^2)^2) and I state
my by-hand expectations below before any script exists.

## Sources (read 2026-12-07 from arXiv HTML by a fetch agent; quoted equations only)
- Milgrom, "Bimetric MOND gravity", PRD 80 123536 (2009), arXiv 0912.0790v2. Action Eq. (13)/(15):
  beta on sqrt(g) R, alpha on sqrt(g^) R^, interaction -2 (g g^)^{1/4} f(kappa) a0^2 M(-Upsilon/2a0^2) inside
  -(1/16 pi G). C = Gamma - Gamma^ (Eq. 4); Upsilon_mn = C^g_ml C^l_ng - C^g_mn C^l_lg (Eq. 7), Upsilon =
  g^mn Upsilon_mn. NR limit (Eq. 2): div[mu* grad phi*] = 4 pi G rho with mu* = beta - ((alpha+beta)/alpha) M',
  phi = (1 - M'/alpha) phi*, phi* = phi - phi^, background metrics eta - 2 phi delta_mn (Eq. 57), h*_ij = 0.
  Main choice alpha + beta = 0, beta = 1 (Eq. 15), where phi* is exactly Newtonian (Eq. 46); footnote 20
  prefers alpha = beta = 1 (symmetric cosmology, Eq. 86).
- Chesler & Loeb, PRL 119 031102 (2017), arXiv 1704.05116v3: alpha != -beta; deep-MOND condition
  F'(x) + alpha beta/(alpha+beta) ~ sqrt(x) (their Eq. 19); the difference mode on FLAT space is governed by
  (-Upsilon)^{3/2} (no quadratic term). They compute no ghost and no speed on a MOND background.

## Set-up (weak field, local patch, leading WKB order)
- Perturbations h (matter metric), h^ (twin), d = h - h^, plane waves: every first derivative -> k_m A with
  k = (-w, kx, 0, kz). Quadratic Lagrangian
    L = beta U2(h) + alpha U2(h^) + c0 U2(d) + (1/2) c1 [dU1(d)]^2 + J^mn h_mn,
  U2(x) = Upsilon's quadratic form in x on flat space; dU1 = Upsilon's first variation about the background
  d_bg = -2 phi* z-gradient on all four diagonal entries (gradient g* along z), as the paste and Milgrom Eq. 57.
  c0 is the interaction's slope at the background, c1 = dc/du at u0 = Upsilon_bg = -2 g*^2.
  GR parts are taken on flat space (corrections O(Phi) ~ 1e-6 dropped); the Lie transport of the background
  under the common diffeomorphism is O(g*/k) and dropped (stated).
- Background fixed by the record's law, NOT by a chosen M: g = g_N / (1 - exp(-sqrt(g_N/a0))) (EQN1 form,
  a0 = 1 units). The static equations of L itself give g* and c0 from (g_N, g); c1 from the chain rule along
  the law. So every background point is an exact static solution of the full nonlinear 1D problem (the static
  first variation uses only M'(u0)).
- Points: x = g_N/a0 in {100, 1, 1e-2, 1e-4}; (alpha, beta) in {(-1, 1) Milgrom main, (1, 1) footnote 20};
  information rows (2, 1), (1, 2) for the TT theorem only.

## Controls (must pass before any BIMOND word is read)
- C1: U2 equals the quadratic sqrt(-g) R of D0PN1's grav_quadratic (independent code) up to one constant
  factor s1, at three random k: Fourier Hessians proportional, s1 printed. FAIL -> GRADER FAILED.
- C2: GR limit (beta = 1, c0 = c1 = 0, alpha = 1): static point source gives G_N/G = 1 with D0PN1's reading
  (attractive), using the s1-consistent sign of U2 and J coupling (1/2) h_mn rho u^m u^n.
- C3: (a) alpha + beta = 0: my static solve gives g* = g_N / beta exactly (Milgrom Eq. 46);
  (b) alpha = beta = 1, x = 1e-6: |c0 + alpha beta/(alpha+beta)| < 1e-2 (Chesler-Loeb Eq. 19 limit).
- C4: GR amplitude (beta = alpha = 1, c0 = c1 = 0): J.A for three random conserved J has ONE pole, at
  W = w^2 = k^2, and the residue has the same sign sigma_H for all three. sigma_H defines "healthy sign".

## H1: tensor (TT) sector
dU1 has no TT component (expected; checked by the script). TT kinetic matrix of (h, h^) is
[[beta + c0, -c0], [-c0, alpha + c0]] times the healthy TT form (expected). Words per point:
TT GHOST (an eigenvalue of sign opposite to the healthy one) / TT HEALTHY. Plus, for alpha, beta > 0:
TT KINETIC TERM VANISHES IN THE DEEP-MOND LIMIT if the smallest eigenvalue scales as x^p with p > 0
(fit between x = 1e-4 and 1e-6). By-hand expectation: det = alpha beta + c0 (alpha + beta), so alpha + beta = 0
is a TT ghost at every background; alpha = beta = 1 is healthy with det -> 0 as x -> 0.

## H2: full 20-amplitude spectrum seen by matter
J conserved (k_m J^mn = 0) and polynomial in w: J00, J01, J02, J11, J12, J22 random rationals (seeds 1, 2, 3),
J03, J13, J23, J33 from conservation (divide by kz; on kz = 0 by kx with the roles swapped).
Directions: k parallel to g* (kx = 0, kz = 1), perpendicular (kx = 1, kz = 0), oblique (kx = 3, kz = 2).
Amplitude X(W) = J.A from L's equations (linsolve; free gauge parameters must drop out, else GRADER FAILED).
Partial fractions in W. Words per (point, direction):
- NO EXTRA POLE (only W = k^2);
- EXTRA POLE AT W = 0, with HEALTHY SIGN / GHOST SIGN (residue of 1/W vs sigma_H, same for all three J,
  else SIGN NOT DECIDED), and DOUBLE POLE AT W = 0 (secular) if a 1/W^2 term is present;
- EXTRA PROPAGATING POLE at W = s^2 k^2 (sign word as above; IMAGINARY FREQUENCY if s^2 < 0);
- EXTRA MODE DOES NOT COUPLE TO A CONSERVED SOURCE if c1 != 0 but no pole beyond GR appears.
By-hand expectation: an extra pole at W = 0 (zero-speed mode) where c1 != 0; its sign I do not predict.

## Mutation
c1 = 0 everywhere (drops the M'' term): H2 must read NO EXTRA POLE at every point; H1 unchanged.
If the mutation does not change H2, the H2 words are not used.

## Lean
D0PN-style: `decide` on rational instances of the TT determinant (alpha + beta = 0 gives det < 0) and of the
printed H2 residue signs; a MUTATE file that must fail.

## Not covered (stated)
Cubic and higher orders; the Boulware-Deser question (RETRACTIONS 2026-08-19 stays as written); cosmology;
the record's G2a Cassini failure of the law's nu in BIMOND (AX1) is untouched.

## RESULT (appended after the run; the text above is unchanged)
Controls C1-C4 PASS (after D-pre). H1: (alpha, beta) = (-1, 1) TT GHOST at every point (det = -1); (1, 1) TT HEALTHY,
TT KINETIC TERM VANISHES IN THE DEEP-MOND LIMIT (p = 0.500). H2: NO EXTRA POLE (EXTRA MODE DOES NOT COUPLE TO A
CONSERVED SOURCE) everywhere; the mutation cannot change it, so H2 words are not used for the mode. D1 (post result):
WOKEN MODE IS THE BROKEN SHIFT ALONG g*; WOKEN MODE HAS NO PROPAGATING FREQUENCY, ONLY w^2 = 0 (Jacobian-carrying
power; HIGHER-DERIVATIVE not printed). See README.md.
