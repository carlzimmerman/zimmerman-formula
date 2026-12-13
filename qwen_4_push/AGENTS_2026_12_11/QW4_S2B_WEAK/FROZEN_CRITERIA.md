# FROZEN_CRITERIA — lane QW4_S2B_WEAK (row S2b), qwen_4_push wave 2026-12-11

Carl's decision context (2026-12-11). Information only: this adopts nothing, changes no gate
word, edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED. Footings (canonical
a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled; this lane contains no
footing numbers at all — it is pure mathematics on the static AQUAL sector.

## The frozen question

Row S2b of the gravity spine (DRV1 A22 / SPINE4): formalize in Lean the completed gradient
space and the whole-space weak-existence argument for the static AQUAL sector, as recorded in
`closure_2026_12_11/SPINE4_lean_foundations/S2b/{RESULT.md,WEAK_EXISTENCE.md}`, reusing the
certified pointwise convexity estimates of `S2b/FormB.lean` and the box/gluing infrastructure of
SOB1 A9 (`closure_2026_12_10/SOB1_sobolev_box/RESULT_A9.md`, `SOB1/Glue2.lean`), and discharge
as much of the cube Poincare-Wirtinger obligation as can honestly be certified
(`astra_63_push/CLOSURE.md` section 3).

Carried into this lane from `neon_push/BRIEF_2026_12_11_HONEST_OPEN_ISSUES.md` section 2 and
`qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` B2 (read-only facts):

- box exhaustion of the bare S2b energy is a PROVED NO-GO (SOB1 A5, f21c6acf85): for positive
  mass the energy is unbounded below and the deep-MOND tail has infinite energy;
- the renormalised (monopole-subtracted) operator is NOT coercive (SPINE2, e096fab082, Lean);
- the |grad u|^3 Orlicz space is wrong for form B (form B is quadratic at high gradient, SOB1 A7);
- Browder-Minty (Zeidler II/B Thm 26.A) is named but UNREAD;
- form B's own Orlicz-Sobolev space on R^3 is missing from Mathlib;
- Claude B2 open items beside this lane's weak-existence formalisation: Poincare-Wirtinger on a
  cube in Lean; DeepMONDDecay (the pointwise decay uniqueness needs); C^1 regularity.

None of these doors is re-proposed. The DONE target of B2 is honored in its second shape: either
"S2b existence + uniqueness with no named Prop" (the stretch), or "a named list of what Mathlib
lacks" (the floor frozen here). The SPINE3 integrity defects named in the SPINE4 README are not
inherited: no outer exponent 2/3 is dropped anywhere in this lane, and every hypothesis set is
printed with its theorem.

## Scope frozen for this wave

Estimate-level formalization: the integration and direct-method inequalities of WEAK_EXISTENCE.md
(growth control, the splitting at |q| = a0, the integrated midpoint gap, the mass-Cauchy
mechanism, a.e. uniqueness, the radial-profile bijection) become Lean theorems that consume the
Lean-checked pointwise estimates of FormB.lean. The function-space topology — the Banach quotient
construction of X = L^2 + L^3, closedness of X_grad, compactness extraction, the Fatou /
a.e.-subsequence pipeline, and recovery of the weak equation by difference quotients — stays OPEN
and is named precisely (register below); it is not smuggled in as unlabeled assumption. Every
frozen theorem ships a witness for its hypothesis set.

## Frozen theorems (names, statements, hypothesis sets)

All under namespace `QW4.S2bWeak`; E is a real inner product space, alpha a measurable space
with measure mu, K : SOB1.Coef (c > 0, a0 > 0).

- **T1 `pw1d_explicit`** — 1-D Poincare-Wirtinger with explicit constant: for u : R -> R with
  `ContDiff R 1 u` and a < b,
  `int x in a..b, (u x - (int y in a..b, u y)/(b-a))^2 <= (b-a)^2 * int x in a..b, (deriv u x)^2`.
  The constant (b-a)^2 is the elementary FTC + Cauchy-Schwarz chain; the spectral constant
  ((b-a)/pi)^2 is NOT claimed. This discharges the Poincare-Wirtinger engine in the scalar model;
  the cube/ball and H^1 transfers stay OPEN (O1, O2). Witness: u = id on [0,1], both sides
  computed by script (exact rationals).
- **T2 `growth_half_eighth`** — for a > 0, t >= 0: `(t/2)^3/(a + t/2) >= (1/8) * t^3/(a+t)`.
  Pure real algebra (the "factor of at most eight" of WEAK_EXISTENCE.md). Witness: a = t = 1.
- **T3 `bregman_growth_control`** — hypotheses: K : SOB1.Coef; p q : alpha -> E strongly
  measurable; the exact Bregman density `B(p,q) = Pf(p+q) - Pf p - <Df p, q>` integrable.
  Conclusions: (i) `fun x => ||q x||^3/(K.a0 + ||q x||)` integrable; (ii)
  `(K.c/(8*K.a0^2)) * int B-growth <= int B(p,q)`. Consumes `formB_bregman_lower` + T2.
  Witness: K = <1,1>, alpha = R with volume on Icc 0 1, p = 0, q = 1 (constants; integrabilities
  provable, inequality checked by script).
- **T4 `split_bounds`** — hypotheses: the mixed-growth density M(q) = ||q||^3/(a0+||q||)
  integrable. Conclusions: `int_{||q||<=a0} ||q||^3 <= 2*a0 * int M` and
  `int_{||q||>a0} ||q||^2 <= 2 * int M`; with exhibited components
  f2 = q on {||q||>a0}, f3 = q on {||q||<=a0}: q = f2 + f3, `int ||f2||^2 <= 2 int M`,
  `int ||f3||^3 <= 2*a0 int M` (the (2M)^{1/2}, (2a0 M)^{1/3} norm control of WEAK_EXISTENCE.md,
  at integral level, no L^p quotient API). Witness: constant q = 1 on Icc 0 1 with a0 = 1.
- **T5 `midpoint_integrated`** — hypotheses: p q r strongly measurable; each of B(p,q), B(p,r),
  B(p,(q+r)/2) integrable. Conclusion:
  `(K.c/(64*K.a0^2)) * int ||q-r||^3/(a0+||q-r||) <= int [(B(p,q)+B(p,r))/2 - B(p,(q+r)/2)]`.
  Consumes `formB_midpoint_gap` plus the algebra `(t/4)^3/(a+t/4) >= t^3/(64(a+t))`.
  The outer exponent bookkeeping follows SPINE4 (the dropped 2/3 defect of SPINE3 is not
  inherited). Witness: p = 0, q = 1, r = 2 on Icc 0 1, K = <1,1>.
- **T6 `mass_cauchy`** — data: energies En : N -> R, midpoint energies Mid : N -> N -> R,
  growth masses Mnm : N -> N -> R, constant C > 0, limit i. Hypotheses:
  `C * Mnm n m <= (En n + En m)/2 - Mid n m` for all n m; `i <= Mid n m` for all n m
  (midpoint admissibility plus minimality); `En -> i`. Conclusion: `Mnm -> 0` along
  atTop x atTop. Pure filter algebra packaging T5's output shape; this is the Cauchy mechanism
  of the minimizing sequence at mass level. Witness: constant sequence En = i.
- **T7 `minimizer_unique_ae`** — hypotheses: integrable nonnegative density
  `t -> ||q1 x - q2 x||^3/(a0 + ||q1 x - q2 x||)`; integrated gap
  `C * int density <= (E1 + E2)/2 - Emid`; `Emid <= (E1+E2)/2`. Conclusion: the density is
  0 a.e., hence `q1 = q2` a.e. (the uniqueness of WEAK_EXISTENCE.md via the midpoint bound;
  `M(q-r) = 0` forces equality a.e.). Independent of DeepMONDDecay (O5). Witness: q1 = q2 = bump.
- **T8 `radial_profile`** — with d(t) = (2c/a^2) t^2/(a+t), c,a > 0: d 0 = 0; d strictly monotone
  on Ici 0; d maps Ici 0 onto Ici 0; the explicit
  `dInv s = a^2 (s + sqrt (s^2 + 8 c s / a)) / (4 c)` satisfies `dInv (d t) = t` (t >= 0) and
  `d (dInv s) = s` (s >= 0), and dInv is strictly monotone on Ici 0. This makes the matched
  radial reference of WEAK_EXISTENCE.md constructive at the scalar level (p(x) = dInv(F0(r)/(4 pi
  r^2)) x/r is well-defined once the flux facts of O8 are supplied). Witness: c = a = 1, sample
  values computed by script.

Stretch (attempted; lands as PROVED or is reported OPEN, never as silent assumption):

- **S1 `bounded_below_chain`** — |ell(q)| <= ||H||_2 (2M)^{1/2} + ||H||_{3/2} (2 a0 M)^{1/3}
  for H in L^2 cap L^{3/2} (Holder at (3/2, 3)), then I = R - ell bounded below by an elementary
  rpow case-split lemma. Needs the eLpNorm/Holder packing; if the API fight exceeds budget, S1
  is reported OPEN with the blocker named.
- **S2 `pw_box_smooth`** — Poincare-Wirtinger for C^1 functions on coordinate boxes by iterated
  1-D + Fubini assembly. Same rule: PROVED or OPEN, blocker named.

## Named OPEN register (floor deliverable; not assumptions)

- **O1** H^1 transfer of Poincare-Wirtinger (the record Prop `SOB1.GL.PoincareWirtinger`):
  Mathlib lacks Sobolev spaces on general domains, density of smooth in H^1 on domains, traces,
  and mollifier-commutes-with-weak-derivative; only the compactly supported Gagliardo-Nirenberg-
  Sobolev inequality (`Mathlib/Analysis/FunctionalSpaces/SobolevInequality.lean`) exists.
- **O2** cube/ball Poincare-Wirtinger even for C^1 functions: the coordinate-average tower plus
  Fubini assembly is not developed; this lane proves the 1-D engine only (T1, stretch S2).
- **O3** completed gradient space X = L^2 + L^3 as a Banach quotient, closedness of X_grad,
  compactness extraction (Rellich on balls), Fatou / a.e.-subsequence pipeline: no inf-sum-norm
  quotient API is used anywhere in the record; OPEN.
- **O4** weak-equation recovery: difference quotients of B(p, q_* + eps z), dominated convergence,
  the tangential/radial derivative eigenvalue identities of D quoted from WEAK_EXISTENCE.md:
  OPEN, not re-proved here.
- **O5** `DeepMONDDecay` (SOB1 A6 uniqueness class): research-level, stated nowhere as assumed,
  no locator (Glue2.lean comment). T7 is the midpoint-route uniqueness and does not need it.
- **O6** local C^1 regularity: `SOB1.LiebermanC1` is a named Prop, UNREAD (Lieberman, Comm. PDE
  16 (1991) 311-361, Thm 1.7); not re-derived here.
- **O7** pointwise far-field asymptotics; the sector with a clock mass term: separate named steps
  per the SPINE4 README.
- **O8** radial flux identity div D(p) = f0 for the matched reference: the cylinder/surface
  integral machinery for F0(r) = int_{B_r} f0 and the no-point-mass-at-origin integration by
  parts (F0(r) = O(r^3)): OPEN.
- **O9** form B's Orlicz-Sobolev space on R^3: missing from Mathlib (neon brief section 7 item 2);
  not constructed here. Browder-Minty stays named-but-UNREAD.

## Thresholds, controls, failure rules

- Axioms: `[propext, Classical.choice, Quot.sound]` only, on every theorem under the namespace
  `QW4.S2bWeak`, by an environment-walking audit command (the SLP1 pattern). Zero
  sorry/admit/native_decide/unsafe and zero `axiom` declarations; lane sources are scanned.
- Build discipline: from source, one Lean process at a time, into an empty folder OUTSIDE the
  repository; the record's own lake build folder is taken OFF the search path (only Mathlib and
  its dependencies come from cache); LEAN_NUM_THREADS=2; nice; SHA-256 anchors of every record
  source in the import closure identical before and after. Reproduction recipe per the SPINE4
  README / `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` pattern with REPO depth three
  levels (`LANE/../../..`).
- The run ends with `QW4_S2B_WEAK BUILD OK` only if: every frozen module (and every stretch
  module attempted) compiles with exit 0; the audit reports non-standard axioms 0; the sorry scan
  is 0; every twin fails on content; every control compiles; anchors unchanged. Otherwise
  `QW4_S2B_WEAK BUILD FAILED` with the first kill named. Peak resident memory is reported.
- Twins (each must FAIL on content, with the error inside the twin file; controls are the
  originals and must compile). A twin that passes means the criteria were wrong: say so in
  DEPARTURES.md.
  - **W1** PW constant dropped: `(b-a)` in place of `(b-a)^2` in T1. Refuted numerically:
    u = x on [0,24], script computes LHS = 24^3/12 = 1152 > 576 = RHS.
  - **W2** midpoint gap direction flipped (`>=` for `<=`) in T5.
  - **W3** uniqueness with the midpoint-admissibility hypothesis (`Emid <= (E1+E2)/2`) removed
    from T7 (the weak-existence equation tested against a non-admissible class).
  - **W4** splitting constant tightened `2*a0 -> a0` in T4. Refuted numerically: q == v > 0 on a
    small-measure set, script.
  - **W5** gradient space taken incomplete: the mass-Cauchy conclusion of T6 upgraded to asserted
    convergence of the sequence (q_n) with no completeness input.
- Numbers: every number is printed with its source file and the exact hypothesis set it depends
  on; nothing enters the record without a rerunnable script (`qw4s2b_math.py`). Exact rational
  witnesses use `Fraction`; irrational quantities (sqrt, log) are computed in double precision and
  labeled as computed floats. No network. No fabricated numbers.
- Words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
  NOT EVALUATED / STATEMENT FALSE. Closure is claimed only for the scope actually established.
  A negative result is a deliverable. The lane never writes gate words for the record.
- Git: FROZEN_CRITERIA.md committed ALONE first (this file). Pathspec-only adds afterwards;
  `git diff --cached --name-status` checked before every commit; index.lock polled in a bounded
  loop, never deleted while live; sibling commits interleaved on main are expected and are not
  failures. Scratch stays in `_scratch/` inside the lane folder and is not committed. No absolute
  repository paths inside committed outputs.

## Deliverables

FROZEN_CRITERIA.md (first, alone); REPORT.md; QW4S2B_*.lean modules; build_qw4s2b.py;
qw4s2b_math.py; captured .out files (qw4_s2b_build.out, qw4_s2b_axioms.out, qw4_s2b_twins.out,
qw4_s2b_anchors.out, qw4_s2b_math.out); twins/ and twins/controls/; QW4_S2B_WEAK_results.json;
DEPARTURES.md; SOURCES.md (every record file read, with commit pin).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
