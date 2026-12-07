# RSM1 record check (read at local HEAD 1b9d1cbe51, path-limited reads only)

## K0: the law, read from the record (not from the brief)

- `closure_2026_11_19/UDP1_udg_population_host_field/udp1.py`, line 63: `return 0.5 + np.sqrt(0.25 + 1.0 / y)`, i.e.
  nu(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N / a0. Line 30: `A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}`.
- `closure_2026_12_05/LCT1_tests_that_split_the_law_from_lcdm/lct1_rar_residuals.py`, line 44: `0.5 * g + np.sqrt(0.25 * g * g + a0 * g)`,
  the same law written as g(g_N).
- So g^2 / (a0 + g) = g_N. The brief's statement of the law is the record's. K0: MATCHES. The run goes on.

## Files read

KFP1 `FORMULAS.md` (D1-D4, S1-S2, E1-E3, K1-K4, C1-C3, P1, P2); KDL1 `RESULT.md`, `FINAL_SYNTHESIS.md`; KLN1 `RESULT.md`,
`README.md`, head of `KLN1.lean`; PID1 `RESULT.md` head; KHS1 `README.md` head; KME1 `RESULT.md` head and the F4 row of
its criteria; KAV1 `RESULT.md` head; RTS1 `FORM_B_RELATIVISTIC_THEORY.md` sections 1-3 and 9; BEO1 `PRIOR_ART.md`
(today's lane on the same law, for the prior-art neighbours already listed).

## (a) Does any lane already state R1 / R2?

The suggested `git grep` (rindler | rigid | redshift factor | tolman | "1 + (a|g) (x|h|L)") over
`closure_2026_1*/K*/*.md`, `closure_2026_12_05/RTS1*/*.md` and STANDING.md returns:

- KFP1 K3: "special relativity, constant proper acceleration a from rest: gamma = 1 + a x / c^2" (hyperbolic motion,
  used only to say P1 is a Newtonian reading; no interpolation function).
- KME1 criteria row F4: "Rindler: the observer whose horizon lies at distance L" (a kinematic reading of a length,
  graded "consistent with any consistent length").
- KAP1 row 33: "Komar / Tolman |rho + 3p| (0.707, MISS)" (an active-mass reading of the vacuum, not of the law).
- STANDING.md lines 636, 822, 884-885, 955-963: "rigid" in other senses (shift-symmetry rigidity, rigidly rotating
  congruences, rigid drag, Born rigidity of a disc frame). None is about the interpolation function.

A second path-limited grep (horizon distance | distances add | c^2/g_d | 1 + 2 L g | span) over
`closure_2026_12_0*/K*/` and `closure_2026_12_07/*/*.md` finds KLN1's postulate:
"`Postulate c G rho a0 := horizonDistance c a0 = 2 * vacuumLength c G rho`, i.e. c^2 / a0 = 2 c / sqrt(G rho)".

**Answer (a):** the SCALE part is in the record: the span 2 L equals the Rindler horizon distance c^2 / a0 of an
observer at a0, and that equality is KLN1's one postulate, certified equivalent to kappa = 1/2 (`postulate_iff_half`).
The WHOLE-LAW statement (R1: g_N = g - g / (1 + 2 L g / c^2); R2: c^2 / g_d = c^2 / g + 2 L, horizon distances
adding) is NOT FOUND in the files searched. The search was path-limited (no repo-wide grep), so "not found" covers
only the K* kappa lanes, RTS1, STANDING.md and today's folder.

## (b) Is the FORM of nu derived from the adopted action, or an input?

An input, carried by the chosen potential W. RTS1 section 2 prints the action with
"W(p)  = (a0^2 / K) [ -p/a0 - ln(1 - p/a0) ]                          the law's potential"
and section 9 says "The maximiser defines mu(x) = p*/a0 = x / (1 + x)" and "This is the law as the action delivers
it at mu_K = 0. At P9 it holds in galaxies as rule 4, placed by rule 6 (section 7)." RTS1 section 1: "It is not a
derived theory. Two of its rules are put in by hand (rules 5 and 6)." KFP1 A0 quotes the adopted decision: "a0 is
put in by hand".

So the record's form of nu comes from the choice of W (W is written to return the law; nothing in the action selects
its logarithm), and at P9 the galaxy law rests on rule 4 placed by rule 6. The record's count, for the law: one
chosen function (W, equivalently nu) plus one scale a0 with kappa = 1/2 FITTED.

A cross-link noted while reading (to be checked in Part A as R8, information only): the Legendre maximiser is
p* = a0 u / (1 + u) with u = g / a0, i.e. p* = a0 g / (a0 + g), which is R4's g_d. So in the static weak spherical
limit at mu_K = 0 the action's K|P| IS the extra field, and W's pole at p = a0 is R4's bound g_d < a0.

## (c) Which of KDL1's kills would also kill this candidate?

KDL1 searched inside the action for a condition fixing I1 = a0^2 / Lambda. The span rule is a statement about the
static law, not a new term in the action, so:

- C1 VAR (separability; a0 -> s a0 is a symmetry of background and linear sector): APPLIES. The span rule holds for
  every span s = c^2 / a0 (R5, R6); it fixes the form, never the value. Nothing in the rule links s to Lambda.
- C2 HYP (health conditions homogeneous in a0): APPLIES in the same way: the rule is homogeneous (g, g_N, c^2 / s scale
  together), so no stability or regularity condition on it can pick s.
- C3 FOL (de Sitter regularity selects only a0 = 0; slicings give an HT menu): APPLIES to any attempt to read the span
  from de Sitter (Part C3 tests the native lengths directly).
- C4 SCL (four invariants, none fixed): APPLIES: the span is I1 in another unit (s / R_dS = sqrt(8 pi / 3) / kappa on
  the canonical footing).
- C5 PIW (pi-weight; only premise A's G-type reading gives 1/2): APPLIES: span = 2 L is the G-type, weight-0 reading
  (L = c / sqrt(G rho)); a span built from de Sitter radii (c / H_Lambda, H_Lambda^2 = 8 pi G rho / 3) carries odd
  pi-weight and cannot give 1/2.
- C6 ONE (one-scale clock sector): NOT APPLICABLE (the span rule adds no energy scale to W or F).
- C7 WAL (the law's clock wall; natural point lands on 5.789): APPLIES as a warning: 5.789 = sqrt(32 pi / 3) is
  exactly span / R_dS at kappa = 1/2 on the canonical footing, so "the span is 5.79 de Sitter radii" is the same decoy
  number read the other way, not a selection.

These are expectations from reading, written before Part C. Part C5 grades them.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
