# QW4 HCK1 JUNCTION — the HCK1 A5 junction above eta 1000, settled with exact enclosures (frozen criteria, 2026-12-11)

Committed ALONE, before any script, Lean file, number or build output exists in this folder. Information only:
adopts nothing, changes no gate word, applies no spine patch. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
The numbers this lane produces are dimensionless linear-analysis numbers of the record's frozen-coefficient model:
no footing enters any of them, so neither footing is used or pooled.

## 0. The named gap this lane answers

HCK1 A5 (`closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md`, criteria origin 77235b51da) issued
**REPAIR TERM FOUND (new assumption; rows graded)** for class J and attached the caveat:
*"Lead's probe above eta 1000 not settled (root counting fails on most points), so the junction is FRAGILE."*
The probe found min|Delta|/median 1.7e-6 at eta = 1000, 3.7e-7 at 2000, 1.6e-7 at 3000 and 911 of 930 scan
points with a root-count mismatch at eta = 5000, for the thinnest-margin state. This lane settles:

- **Q1.** Exact root counting above eta 1000: does the number of decaying roots of det M(lambda) = 0 with
  Re lambda < 0 equal the number of boundary conditions, at every graded point, and is a failure of the count
  (if any) real or an artefact of floating-point root counting?
- **Q2.** Does the KL (Lopatinskii) bound hold uniformly past eta 1000 (the healthy sector is preserved), or does
  the junction break, and at which eta (kill number)?
- **Q3.** Regrade class J: **J SURVIVES (graded rows)** / **J REJECTED (kill number)** / **J FRAGILE (named step)**.
- **Beside, not graded by Q3:** what the DRV1 patch would change. Nothing is applied.

## 1. Read before this file (the record; not blind)

- `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A4.md` (origin e9500a26b7) — S3: the transmission
  problem, Delta(s, eta), the zero rule, the scan, Delta_GR = -2 mu beside.
- `closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A5.md` (origin 77235b51da) — class J: (1 - s)(eps/2) A.A
  with W compensated, convex iff eps <= 1/(K(1 + u_max)^2), u_max = 100; R-S3 = A4's S3 with the repair at eta in
  {100, 1000}.
- `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md` (result 3c9a137423) — the junction caveat, the thinnest
  margin 1.06e-6 at eta = 1000, the lead's above-1000 probe in DEPARTURES A5 (last entry).
- `closure_2026_12_10/HCK1_held_clock_p18/hck1_a5.py` (the exact code that produced R-S3: L2, M, M0/M1/M2, the
  boundary rows, `lop`).
- `closure_2026_12_10/HCK1_held_clock_p18/DEPARTURES.md` A4-D2(i),(ii) — the two first-run artefacts (window escape;
  eigenvector-basis collapse where the clock's spatial root -sqrt(H_l/H_t) eta meets the metric root
  -sqrt(s^2 + eta^2) at s-hat = sqrt(H_l/H_t - 1)).
- `closure_2026_12_11/SPINE4_lean_foundations/S12d/{RESULT.md, MovingSource.lean}` — the screened moving-source
  obstruction, DRV1 S12d OPEN under A9, P18/P18H candidate premises (read for the DRV1 beside).
- `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A5_S12D_PATCH.md` and the DRV1 spine `SPINE.md` — read for the
  "what a patch would change" beside only.

## 2. Model (the record's, re-instantiated, not re-derived)

Exactly A5's L2 and pencil: fields phi, u_x, u_y, h; background Q0, P0, A0 along the normal x, flat;
K(Q) = a(Q - 1)^2 at second order in Q = sqrt((Q0 + phi_t)^2 (1 + h) - |grad phi|^2); P.A with
dA = -grad(delta ln Q), delta ln Q = (phi_t + Q0 h/2)/Q0; W = -(1/2)(H_l u_x^2 + H_t u_y^2); F =
-(gamma theta/2) dPi^2, dPi = div dP + P0 d_x psi - A0 u_x, theta = 1 where Pi0 > 0 and 0 where Pi0 < 0; the J
repair (NEW ASSUMPTION, not adopted) as in A5: +(eps/2)|dA|^2 with H -> H_eps = H/(1 - eps H), eps = e/H_l;
the Einstein proxy (Sigma_E/16K)(h_t^2 - |grad h|^2) on both sides. M(lambda) = M0 + lambda M1 + lambda^2 M2 is
the 4x4 symbol; boundary rows at x = 0 are A5's: h continuity [0,0,0,1], the three Israel/flux rows B2, B3, B4,
and the interior row from Fh_int. nb = 4 (theta = 1) or 3 (theta = 0); the KL matrix is nb x (sdim + 1) and KL is
asked only when sdim = nd := nb - 1. Delta is the absolute determinant of the row-normalised matrix, exactly as
A5's `lop` returns it (each ROW divided by its norm).

The frozen parameter grid and scan are A5's, verbatim: a in {0.5, 2}; H_l in {0.5, 2}; H_t = 1; gamma in
{0.5, 2}; P0 in {0, 0.7}; A0 in {0, 0.3}; Q0 in {0.8, 1.25}; Sigma_E = 1; K = 1; m_L in {0, 1}; theta in {0, 1};
e in {0.05, 0.2}; s-hat scan Re in linspace(0.05, 1.0, 8), Im in linspace(-1.5, 1.5, 13) (104 points; the "frozen
scan"). The "lead window" is the 30x31 refinement of the same box (930 points).

## 3. Q1 — exact root counting (graded)

**Graded point sets (fixed now).**
- **C1** The A5 thinnest-margin state S* = (e = 0.2, a = 0.5, H_l = 2, H_t = 1, gamma = 2, P0 = 0.7, A0 = 0,
  Q0 = 0.8, m_L = 0, theta = 1), the lead window (930 points), at eta in {100, 1000, 2000, 3000, 5000, 10000}
  (100 is calibration against A5's settled range).
- **C2** The 16 corner states of the binary factors (a, H_l, gamma, P0, A0 at both values; Q0 = 0.8, theta = 1,
  e = 0.2, m_L = 0), at eta in {1000, 3000}, at the 4 corners of the s-hat box (0.05, 1.0) x (-1.5, 1.5):
  16 x 2 x 4 = 128 points.
- **C3** The theta = 0 class: the 8 corner states of (a, H_l, gamma), P0 = A0 = 0, at eta = 3000, 4 corners:
  32 points.

**Method A (primary): exact rational enclosures.** Every parameter, s and eta is substituted as an exact rational
(no binary float enters). det M(lambda) is built as an exact polynomial of degree <= 8 with Gaussian-rational
coefficients. Roots: a high-precision seed (mpmath, >= 80 digits) is certified by a Newton-Kantorovich/Rouche
test in exact rational interval arithmetic: a rational disc D with exactly one root, certified through
|p(z0) + p'(z0)(z - z0)| > |(1/2) p''(D) (z - z0)^2| on the boundary of D. Each certified root gets a certified
position and a certified Re sign. Multiple roots: the exact gcd g = gcd(p, p') over Q[i] gives the squarefree
part and the multiplicities; a defective/double root is certified as such by exact gcd degree, not by a float
condition number.

**Method B (independent): exact Routh-Hurwitz.** P(lambda) = p(lambda) * conj(p(conj lambda)) is a real
polynomial of degree <= 16 with rational coefficients whose roots are the roots of p and their conjugates, so
N_-(P) = 2 N_-(p) counting multiplicity and roots of P on the imaginary axis are exactly the imaginary roots of
p. Count N_-(P) by the exact Routh sign-change rule with exact rationals; a zero first-column entry is reported
as an axis root and the count at that point is reported NOT CERTIFIED.

**Pass rule per graded point.** PASS iff (i) all roots are certified (or exact gcd resolves the multiplicity),
(ii) Methods A and B give the same N_-(p), and (iii) N_-(p) = nd (3 for theta = 1, 2 for theta = 0).
FAIL otherwise, with the measured N_- (A and B), nd, and any certified axis roots printed. The float QZ count of
A5's `lop` is recomputed at the same points only as the object under test (comparison), never as the answer.

**C1 pass word.** EXACT COUNT PASS (eta) iff every point of C1 at that eta passes; else EXACT COUNT FAIL (eta),
with the failing points listed.

**Control M4 (must pass).** The counter run on synthetic polynomials with known counts: p1 = (lambda - 1)(lambda + 2)
(lambda + 3 + 4i)(lambda + 3 - 4i)(lambda + 5)^2 (degree 6, N_- = 5 counting the double root), and p2 with one
root on the imaginary axis (reported axis root, count NOT CERTIFIED). A counter that cannot reproduce these
exact counts is a criteria failure, not a junction result.

## 4. Q2 — the KL ladder past eta 1000 (graded)

**Ladder E** (fixed now): eta in {100 (calibration), 1000, 1250, 1500, 1750, 2000, 2500, 3000, 4000, 5000, 7500,
10000}. At each eta, state S*: Delta on the frozen scan (104 points) with the certified stable roots at >= 60
digits, and a 2D minimisation of |Delta|/median from the scan minimum (bounded, then high-precision Newton on
|Delta|^2 confined to Re in [0.05, 1.0], Im in [-1.5, 1.5]). Recorded per eta: min |Delta|, median |Delta|,
ratio, the minimiser in s-hat, the three stable roots lambda_i, and the relative residual |M(lambda_i) v_i| /
(|M| |v_i|) (must be <= 1e-40 at 60 digits; else NOT CERTIFIED).

**Frozen zero rule (A4/A5 verbatim).** A "zero" at eta iff min |Delta| < 1e-6 x median. KL HOLDS at eta iff no
zero; KL FAILS at eta iff a zero.

**Certified-zero test.** A zero is CERTIFIED (a genuine interface mode) iff |Delta_min|/median < 1e-50 both at
60 and at 100 digits and the minimiser is unchanged to 1e-20 between the two precisions. Precision stability
elsewhere: |Delta(60)/Delta(100) - 1| <= 1e-25 at every graded minimiser; otherwise NOT CERTIFIED.

**Coalescence locus.** L_c(eta) = {s : s^2 = (H_l/H_t - 1) eta^2}, where the clock's spatial root -sqrt(H_l/H_t) eta
meets the metric root -sqrt(s^2 + eta^2) (A4-D2(ii)). The plain eigenvector determinant is not defined there: at
a double root the decaying solutions are v e^{lambda x} and (w + x v) e^{lambda x}, and the boundary rows (which
carry x-derivatives) see both v and w. A minimum within |s - L_c| <= 1e-3 |eta| is labelled AT-COALESCENCE. At
such a point the graded object is the **generalized-determinant** Delta_J: the same nb rows and nb columns, with
the double root represented by the pair {v, w + x v} (w the Jordan generalized eigenvector, M(lambda0) w =
-M'(lambda0) v, normalised v.w = 0), the x-derivatives applied to both, and columns row-normalised as in `lop`.
The double root's presence is certified exactly (gcd(p, p') evaluated symbolically at lambda0 = -sqrt(H_l/H_t)
eta in Q(sqrt(H_l/H_t))).

**Uniform verdict (fixed now).**
- **JUNCTION PRESERVED** iff for every eta in E: (i) the exact count at all graded points of S* equals nd;
  (ii) KL HOLDS by the frozen rule at every point NOT AT-COALESCENCE; and (iii) at every AT-COALESCENCE point
  |Delta_J| >= 1e-6 x median_J (the same one-sided rule, with the Jacobian/generalized matrix of the same shape).
- **JUNCTION BREAKS** iff some eta* in E has a CERTIFIED zero at a point NOT AT-COALESCENCE, or an
  AT-COALESCENCE point with a certified-zero Delta_J. The first such eta is bracketed by bisection in eta with a
  bracket ratio <= 1.25, both endpoints reported (the kill number).
- **NOT SETTLED (step)** iff the certification fails at the deciding point (precision instability, count
  disagreement between A and B, or a point where A and B agree but neither certifies); the step is named.

## 5. Q3 — class J regrade (the word)

- **J SURVIVES (graded rows)** iff JUNCTION PRESERVED and the non-junction A5 rows re-checked here stay PASS:
  R-S1 BOUNDED on the graded grid, R-ghost kinetic coefficient > 0, Row L (compensated static law, <= 1e-8) and
  its two MUTATE bites, Row S (e <= 1.96e-8 for 1e-6), Row F (FRW unchanged). The A5 words for those rows are
  re-measured, not inherited.
- **J REJECTED (kill number)** iff JUNCTION BREAKS: the eta bracket is the kill number.
- **J FRAGILE (named step)** iff NOT SETTLED, naming the step.
Scope of the word, stated in the same breath: linear, frozen coefficients, dimensionless, at e in {0.05, 0.2};
uniformity in e is a named open step and is not part of this grade. This lane's word supersedes nothing in the
record; it is an information-only regrade of the junction question.

## 6. MUTATE and controls (all frozen now; a twin must FAIL on content, a control must PASS)

- **M1 ghost twin.** Flip the transverse kinetic sign: W = -(1/2)(H_l u_x^2 + H_t u_y^2) -> +(1/2) H_t u_y^2
  (keeping -H_l u_x^2/2). The R-ghost check must read kin < 0 at >= 1 graded grid point and the R word must move
  off J SURVIVES. Measured: min kinetic coefficient; threshold: > 0.
- **M2 superluminal twin.** Plant c_h = 2 in the metric proxy: (Sigma_E/16K)(h_t^2 - |grad h|^2) ->
  (Sigma_E/16K)(h_t^2 - 4|grad h|^2). The KL/growth check must catch it: at least one graded state's R-S1 class
  flips to UNBOUNDED, or the junction verdict at eta = 1000 moves off KL HOLDS. If neither moves, the twin does
  not bite: the criteria are wrong, say so in DEPARTURES.md.
- **M3 convexity twin.** eps = 4/(K(1 + 100)^2) (beyond A5's convexity bound eps <= 1/(K(1 + u_max)^2)): the
  Legendre test must report K0_eps NOT CONVEX on |A| <= 100 and Row L must move (>= 1e-3) or fail.
- **M4 control.** The exact counter on the synthetic known-count polynomials of Q1 passes; the count of
  p1 = 5 and the axis-root report of p2 must both come out.
- **M5 count-claim mutation.** A planted claim "N_- = nd + 1" at a graded point must be rejected by both exact
  methods (the grade flips to FAIL). Bites iff the check fires.
- **M6 KL control.** Re-run the A5 `lop` float path at eta = 100 on S*: the word must be KL HOLDS (as in A5), so
  the re-instantiated model reproduces the record before it is used above 1000.

## 7. Words, files, style

- Words exactly: EXACT COUNT PASS / EXACT COUNT FAIL; KL HOLDS / KL FAILS / NOT SETTLED; J SURVIVES /
  J REJECTED (kill number) / J FRAGILE (named step); MUTATE BITES / NO BITE. No gate word is written, adopted or
  changed. A negative result is a deliverable.
- Every number printed with its script, the exact hypothesis set, and the measured value and threshold stated
  separately. No absolute repository paths in committed outputs. Scratch stays in `_scratch/`, not committed.
- Files: FROZEN_CRITERIA.md (this file, alone), REPORT.md, `qw4_junction.py` (+ .out), `qw4_junction_MUTATE.py`
  (+ .out), `QW4_HCK1_JUNCTION_results.json`, `MUTATE.md`, DEPARTURES.md (D1..Dn), SOURCES.md (with commit pins).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
