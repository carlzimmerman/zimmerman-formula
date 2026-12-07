# RSM1 frozen criteria: a rigid-span (Rindler) reading of the law and of the one half

Frozen before Part A runs and before any Part C or Part D number is computed. Changes after this file go in
`DEPARTURES.md`, committed alone before the changed step runs.

## 0. What was seen before freezing (not blind)

- The law, read from the record (K0 in `RECORD_CHECK.md`): nu(y) = 1/2 + sqrt(1/4 + 1/y), so g^2 / (a0 + g) = g_N;
  footings a0 = 9.360324825027975e-11 (canonical, against rho_DE) and 1.1312035414413022e-10 (alt, against rho_crit),
  never pooled.
- The brief stated R1 to R4 and said they were checked numerically to 1e-12 on both footings; it stated that the same
  constant-span rule applied to McGaugh's exponential function misses by up to 5 % and applied to the standard
  mu = x / sqrt(1 + x^2) by up to 29 % (metric not stated in the brief). I have not computed these yet.
- By hand, before freezing: R1 to R4 are one line of algebra from the law; the span s(g) defined below equals
  (c^2 / a0) / (y nu (nu - 1)); for sqrt(1 + 1/y) the ratio is 1 + 1/nu; span / R_dS = sqrt(8 pi / 3) / kappa, which is
  5.789 at kappa = 1/2 on the canonical footing; Milgrom's 1999 de Sitter temperature rule has effective deep-limit
  scale a0 = 2 c H_Lambda, kappa = 2 sqrt(8 pi / 3) = 5.789 (a named decoy in KDL1). These hand expectations are
  stated here so the reader can discount them.
- RECORD_CHECK (a): the scale equality c^2 / a0 = 2 L is KLN1's postulate (equivalent to kappa = 1/2); the whole-law
  forms R1 / R2 were not found in the files searched. (b): the form of nu is an input (the chosen W). (c): KDL1's
  C1-C5 and C7 are expected to apply, C6 not.

## 1. Statements (Part A; IDENTITY means exact algebra, checked symbolically with sympy and numerically with mpmath)

Notation: g total field, g_N Newtonian field, g_d = g - g_N, y = g_N / a0, L = c / sqrt(G rho) (rho = rho_DE canonical,
rho_crit alt), a0 = kappa c^2 / L (KFP1 S1).

- R1: g_N = g - g / (1 + 2 L g / c^2), given the law and kappa = 1/2.
- R2: c^2 / g_d = c^2 / g + 2 L.
- R3: g g_d = a0 g_N.
- R4: g_d = a0 g / (g + a0), so 0 < g_d < a0 for g > 0.
- R5 (uniqueness): for any nu > 1 define s(g) by g_N = g - g / (1 + s g / c^2). Then s / (c^2 / a0) = 1 / (y nu (nu - 1)),
  and s is constant in g exactly when nu (nu - 1) = C / y for a constant C, i.e. exactly the record's family with a0
  rescaled to a0 / C; s = c^2 / a0 exactly when nu = 1/2 + sqrt(1/4 + 1/y). Tabulate s(g) / (c^2 / a0) on
  1e-3 <= y <= 1e2 (41 log-spaced points) for: McGaugh nu = 1 / (1 - exp(-sqrt y)); standard mu = x / sqrt(1 + x^2),
  x = g / a0; nu = sqrt(1 + 1/y). Reported: min, max, and the value at y = 1e-3, 1, 1e2. Also reported, as information
  only (the brief's unstated metric, my reading): max over the same y of |g_N(rule, constant span c^2 / a0, g from the
  rival) / g_N - 1|.
- R6: for general kappa the span is c^2 / a0 = L / kappa; kappa = 1/2 <=> span = 2 L.
- R7 (Rindler facts, checked symbolically from the worldlines x^2 - c^2 t^2 = X^2, proper acceleration c^2 / X):
  (i) the point a proper distance h farther from the horizon has proper acceleration a / (1 + a h / c^2);
  (ii) the lapse in Rindler coordinates is proportional to X, so the redshift factor between X and X + h is
  1 + a h / c^2; (iii) Tolman T N = const, so T(X + h) = T(X) / (1 + a h / c^2), and the Unruh temperature
  T = hbar a / (2 pi k c) obeys exactly this; (iv) a load held at X through a massless string from X + h needs
  force m a / (1 + a h / c^2) at the holder (energy conservation with lapse weighting).
- R8 (information, from RECORD_CHECK (b)): the Legendre maximiser of RTS1's W, p* = a0 u / (1 + u), u = g / a0, equals
  g_d of R4.
- Numerics: R1 to R4 on both footings using the record's nu read from udp1.py (exec of the function source, not
  retyped), on 1e-3 <= y <= 1e3, worst relative residual <= 1e-12 = PASS.
- Mutation twins (must FAIL, i.e. residual > 1e-6): (M1) span L in place of 2 L; (M2) the rule with span c^2 / a0
  applied to McGaugh's nu. Scripts exit 0 only if every statement passes and every twin fails; a `--mutate` run swaps
  the span to L inside the main check and must exit 1.
- Lean: `RSM1.lean` proves R1 to R4 and R6 as real identities (hypotheses g > 0, a0 > 0, c > 0, L > 0, the law as a
  hypothesis); `RSM1_MUTATE.lean` claims R2 with span L and must fail. Compile only if
  `fable_independent_2026/lean_2026/.lake/packages/mathlib` exists. Word: CERTIFIED (exit 0, no sorry; twin exit 1) /
  NOT CERTIFIED (with the reason) / NOT COMPILED.

Word for Part A: IDENTITIES HOLD (all of R1-R7 pass, R5 table produced, twins fail) / FAIL (which).

## 2. Part B: prior art (web, abstract pages only, every line provisional)

Question: has the simple interpolation mu = x / (1 + x) (nu = 1/2 + sqrt(1/4 + 1/y)) been obtained from Rindler
rigidity, a redshift / Tolman temperature difference across a fixed length, a surface-gravity force-at-a-distance
argument, or added horizon distances (harmonic sum 1 / g_d = 1 / g + 1 / a0)?
Words: KNOWN (cite) / PARTLY KNOWN (which part) / NOT FOUND IN THIS SEARCH. Nearest neighbours listed with the
interpolation each gives: Milgrom astro-ph/9805346; Deser-Levin; entropic-gravity MOND derivations; Verlinde
(a0 = c H0 / 6).

## 3. Part C: mechanism tests (maths only, no fitted function)

Words for each of C1-C3: **GIVES THE RULE FROM STATED PHYSICS** (the rule R1 with a definite span follows from a named
law of physics plus definitions, with no step that is the rule itself in other words) / **HEURISTIC ONLY** (the rule is
an exact restatement in the language of a named effect, but the step that ties g_N to that effect is a postulate; the
postulate is named) / **FAILS** (the reading is inconsistent with the physics it invokes, or produces a different
function or a scale that misses).

- C1 Tolman: test "g_N = (2 pi k c / hbar) [T(0) - T(2 L)]" with T(0) the flat Unruh temperature of g and T(2 L) its
  Tolman-redshifted value. Report: is it identical to R1 (yes / no); is the Unruh constant cancelling (yes / no); what
  is postulated. Compare Milgrom's 1999 rule g_N = sqrt(g^2 + (c H)^2) - c H: its function, its kappa (deep-limit a0),
  and the max |log10| difference of its nu from the record's at matched deep-limit a0 over 1e-3 <= y <= 1e2.
  Sub-check C1b: replace both temperatures by de Sitter (Deser-Levin) temperatures sqrt(a^2 + (c H_Lambda)^2) at the
  same two points; report the max fractional change of g_N against R1 over 1e-3 <= y <= 1e2, canonical footing,
  H_Lambda from rho_DE. If C1b moves g_N by more than 10 % anywhere in that range, the flat-Rindler reading omits a
  term of the physics it invokes that is not small at galactic fields, and that is stated.
- C2 Gauss / Komar: in Schwarzschild (weak field), the force at a holder at r + s for a unit load at r is
  a(r) N(r) / N(r + s). Report the exact weak-field factor N(r) / N(r + s) and compare it with the rule's
  1 / (1 + s g / c^2) at s = 2 L for a reference galaxy (M = 1e11 solar masses, r where g_N = a0, canonical).
  If the ratio of the real redshift excess to the rule's excess is below 1e-3, the rule is NOT the redshift of the
  galaxy's actual field; it is a statement about a tangent uniform Rindler wedge. Also state whether the Komar flux
  difference between r and r + s vanishes in vacuum (it should, by Gauss).
- C3 de Sitter native lengths: kappa for span = R_dS, 2 R_dS, pi R_dS, 2 pi R_dS (R_dS = c / H_Lambda), and the
  Deser-Levin / Milgrom temperature rule; span needed in units of R_dS on canonical (expected 5.789) and on alt (with
  R_dS from rho_DE and, separately reported, with c / H0 from rho_crit). A native choice GIVES the one half only if
  |kappa - 0.5| <= 0.005 (1 %); otherwise MISS. If one member of several lands, it is a MENU, not a result.
  C3's word: GIVES THE RULE FROM STATED PHYSICS only if a single native choice lands; otherwise FAILS (as a source of
  the span) with the menu printed.
- C4 count of inputs: word LOWERS (form + one half replaced by one span with nothing else chosen) / SAME (one chosen
  rule + one scale, relabelled) / DUPLICATES (the rule restates what the chosen W already fixes). Both SAME and
  DUPLICATES may be printed if both hold.
- C5 KDL1 cross-check: for each of C1-C7, APPLIES / DOES NOT APPLY, one line each.

## 4. Part D: the one half

**FIXED BY THE CANDIDATE** (a stated law produces span = 2 L, or the factor 2, with nothing chosen; shown) /
**MOVED** (the one half is restated as "the span is 2 L" with L = c / sqrt(G rho); nothing fixes the 2 or the bare
G rho; readings such as "a diameter" or "there and back" count as MOVED) / **NOT ADDRESSED**.
Also stated: what, if anything, the candidate adds beyond premise A.

## 5. Kill tests (any one of these ends the "mechanism" claim; checked in RESULT.md)

- K1: R1-R4 fail numerically on either footing beyond 1e-12 (then the candidate is not even a restatement).
- K2: R5 shows a rival function also gives a constant span (then the reading does not select the form).
- K3: every Part C reading is HEURISTIC ONLY or FAILS (then the lane's word is "restatement / heuristic", not
  "mechanism").
- K4: Part D reads MOVED or NOT ADDRESSED (then kappa = 1/2 stays FITTED; it does in any case unless D reads FIXED).

Wording rules: no "confirms", "supports", "rules out", "favours", "closes", "breakthrough"; "proves" only of a Lean
theorem or an algebraic identity; "derived" only to say something is NOT derived. Field language only.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
