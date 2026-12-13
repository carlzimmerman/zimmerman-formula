# QW4_HEALTH_CONST — FROZEN CRITERIA (committed alone, first)

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. This lane prints NO footing-dependent number: it is a
statement-about-the-predicate lane, and every number it prints is an exact rational or an
integer count with its source file named.

This file is committed ALONE, before any script, number, Lean file or build output exists
in this folder, per the wave brief (qwen_4_push/AGENTS_2026_12_11/BRIEF.md).

## 1. The frozen question (Claude's open question B5)

qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md §B5: "DRV1.scalar_healthy — Its
parameter range does not contain the action's own constants (KM1's map, PNX1's reading).
Task: prove health at the action's actual constants, or prove it fails there."

The record's placement, TAKEN AS A CITED PREMISE and NOT re-derived here: KM1's script
(real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.py, header lines 11-12:
lambda - 1 = eps = c2, alpha = c14, c14 window [1e-5, 2.5e-5] for the earlier L297 khronon)
maps the action's constants to eps = c2 = 0 and alpha = c14 = 0, because form B's action
(A) (closure_2026_12_10/PNX1_pn_from_action/RESULT.md "The action" section; PNX1's
`fj_undefined_at_action`) contains no c1, c2, c3 aether kinetic term and no constant
alpha_c a^2 term. closure_2026_12_11/SPN2_spine_note_v2/CHANGES_FROM_V1.md (row 61, the
published v2 S14b sentence) states the same placement and marks it as the record's computer
algebra, not Lean. This lane accepts that placement as its premise structure; turning the
placement itself into Lean is NOT this lane's target and stays OPEN (named in the report).

The question decided here: at the placed point (eps, alpha) = (0, 0), does the health
predicate `DRV1.scalar_healthy` (fable_independent_2026/lean_2026/DRV1/Scalar.lean:90,
conclusion: 0 < (8+12 eps)/eps ∧ 0 < 4(2-alpha)/alpha ∧ the ratio identity ∧ 0 < c_s^2)
hold, fail, or is it not evaluable — and what is the exact structural obstruction?

## 2. Frozen verdict space (exactly one will be earned)

- V1 HEALTH HOLDS at the placed point (then: a proof of the instantiated conclusion).
- V2 HEALTH FAILS at the placed point: the instantiated conclusion is refutable, with an
  explicit witness, AND/OR the defining reduction is structurally unavailable there.
- V3 NOT EVALUABLE with the obstruction named: the predicates' defining expressions are
  undefined at the point (division by the vanishing constants), the underlying KM1 system
  is singular there, and no limit within the proved range recovers health.

V1 is excluded a priori ONLY by the arithmetic frozen in §3 (exact rationals, checked in
Python before this file was written and rechecked by the lane scripts); the run must still
earn one of V2/V3 by the Lean certificates below, not by assertion. The honest compound
verdict for this question is expected to be V2+V3 together (instantiation false under the
record's own total-division arithmetic; mathematical expressions undefined; KM1 system
singular; elimination collapsed; c_s^2 path-dependent). Any other earned combination is
reported as earned.

## 3. Frozen arithmetic facts (exact rationals; every one rerun by qw4hc_paths.py)

With A(eps) = (8+12 eps)/eps, B(alpha) = 4(2-alpha)/alpha, c_s^2 = B/A =
eps(2-alpha)/(alpha(2+3 eps)), all divisions TOTALIZED as Lean's (x/0 = 0):

- F1. At (eps, alpha) = (0, 0): A = 0, B = 0, c_s^2 = 0. Hence each positivity conjunct
  `0 < A`, `0 < B`, `0 < c_s^2` is `0 < 0`, false. The instantiated conclusion of
  `scalar_healthy` at the placed point is FALSE.
- F2. The hypotheses of `scalar_healthy` at the placed point are unsatisfiable:
  ¬(0 < 0) and ¬(0 < 0 ∧ 0 < 2). Also ¬(-2/3 < 0 ∧ 0 < 0): the placed point lies in NEITHER
  the health region nor the ghost band of `ghost_if_eps_neg` — it is the singular boundary.
- F3. The constraint-elimination identity behind A and B (`DRV1.reduced_scalar`, whose
  hypotheses are k ≠ 0, eps ≠ 0, r ≠ 0) COLLAPSES at eps = 0 under total division: witness
  (k, omega, r) = (1, 0, 1) gives left side (the Schur complement of km1M at eps = 0)
  = 4 and right side ((8+12·0)/0·omega^2 - 4(2-r·0)/(r·0)·k^2) = 0; 4 ≠ 0. The identity
  reduced_scalar proves is unavailable at the action's constants; its hypotheses fail.
- F4. Singularity of the KM1 system at eps = 0, for EVERY (k, omega, r):
  (a) det(km1M 0 k omega r) = 0 identically; the factorization
  det(km1M eps k omega r) = -16 eps k^4 (eps k^2 r + 3 eps omega^2 r - 2 k^2 + 2 omega^2 r)
  exhibits the eps prefactor and reproduces dispersion_is_det's Delta as the second factor;
  (b) explicit kernel vector kerVec(omega, k) = (-omega, k, 0): every row of km1M at
  eps = 0 annihilates it. At the action's constants the linearized scalar system has a
  zero mode: the reduction to a single healthy propagating psi does not exist. This is the
  Lean counterpart of KM1's recorded C2 result (KM1_khronon_carries_phantom.out lines
  19-21: at lambda = 1 a moving phantom without momentum does not gravitate at all; at
  alpha = 0 there is no solution).
- F5. Path-dependence of c_s^2 approaching the placed point INSIDE the health region:
  along the diagonal alpha = eps (eps > 0): c_s^2 = (2-eps)/(2+3 eps) → 1; along fixed
  alpha = 1: c_s^2 = eps/(2+3 eps) → 0. Exact values at eps = 1/10: 19/23 versus 1/23; at
  eps = 1/100: 199/203 versus 1/203; and so on for eps = 10^-1 .. 10^-6 (table printed by
  qw4hc_paths.py with exact Fractions). No continuous extension of c_s^2 to the origin
  exists, so health at the action's constants cannot be recovered as a limit of health at
  family members. (The Lean file proves the diagonal cancellation identity for eps ≠ 0 and
  the two concrete instance values 19/23 and 1/23 by norm_num; the LIMIT readings are
  read off the exact table and are labelled in the report as table-read, not Lean.)
- F6. Non-vacuity witness for the health region itself: at the family member (eps, alpha)
  = (1, 1), A = 20, B = 4, c_s^2 = 1/5, all positive — `scalar_healthy` is a true statement
  about family members; the failure is located exactly at the placed point, not everywhere.

## 4. Frozen Lean certificates (namespace QW4HC, file QW4HC_HealthConst.lean,
## import DRV1.Scalar; standard axioms [propext, Classical.choice, Quot.sound] only;
## zero sorry/admit; every theorem under namespace QW4HC printed by #audit_axioms in the
## build script; built from source into an empty folder OUTSIDE the repository with the
## record's lake build folder off LEAN_PATH, pattern closure_2026_12_11/SLP1_radial_slip/
## build_slp1.py adjusted to REPO depth three: LANE/../../..)

- C-A `not_healthy_at_action_constants`: ¬(instantiated conclusion of scalar_healthy at
  (0,0)) — the four-conjunct body with eps := 0, alpha := 0 substituted, negated. (F1.)
- C-B `healthy_hypotheses_fail_at_action_constants`: ¬(0 < (0:ℝ)) ∧ ¬(0 < (0:ℝ) ∧ (0:ℝ) < 2).
  (F2, first half.)
- C-C `action_not_in_ghost_band`: ¬((-2/3:ℝ) < (0:ℝ) ∧ (0:ℝ) < (0:ℝ)). (F2, second half.)
- C-D `det_km1M_factorization (eps k omega r : ℝ)`: Matrix.det (Matrix.of (fun i j =>
  DRV1.km1M eps k omega r i j)) = -16 * eps * k^4 * (eps*k^2*r + 3*eps*omega^2*r -
  2*k^2 + 2*omega^2*r). (F4a, factor form.)
- C-E `det_km1M_vanishes_at_eps_zero (k omega r : ℝ)`: the same determinant at eps = 0
  equals 0, by C-D. (F4a.)
- C-F `kerVec` definition and `km1M_kernel_at_eps_zero (k omega r : ℝ)`: the three row
  equations ∑ j, km1M 0 k omega r i j * kerVec omega k j = 0 for i = 0, 1, 2. (F4b.)
- C-G `reduced_scalar_conclusion_false_at_action_constants`: ¬(Schur-complement expression
  at (eps,k,omega,r) = (0,1,0,1) equals the A·omega^2 - B·k^2 expression at the same point)
  — the two sides evaluate to 4 and 0. (F3.)
- C-H `cs2_diagonal_identity (eps : ℝ) (he : eps ≠ 0)`: eps*(2-eps)/(eps*(2+3 eps)) =
  (2-eps)/(2+3 eps); and `cs2_diagonal_at_tenth : (1/10:ℝ)*(2-1/10)/((1/10)*(2+3*(1/10)))
  = 19/23`; `cs2_fixed_alpha_at_tenth : (1/10:ℝ)*(2-1)/(1*(2+3*(1/10))) = 1/23`. (F5.)
- C-I `family_member_witness`: the three positive values at (1,1) — 0 < (8+12*(1:ℝ))/(1:ℝ)
  ∧ 0 < 4*(2-(1:ℝ))/(1:ℝ) ∧ 0 < (1:ℝ)*(2-(1:ℝ))/((1:ℝ)*(2+3*(1:ℝ))) — and the numeric
  identities giving them the values 20, 4, 1/5. (F6.)

Witnesses (every hypothesis set): C-D..C-F are universal (no hypotheses); C-H carries
eps ≠ 0 and is instantiated at 1/10; C-I is the explicit family-member witness; C-G's
witness point (1,0,1) is explicit; C-A..C-C, C-E are closed statements. Placement premise
(eps = alpha = 0 for the action) is a CITATION, printed in the file header and in SOURCES.md
with commit pins; it is not a Lean hypothesis and is never silently turned into one.

## 5. Frozen build discipline and thresholds

- Build script build_qw4hc.py copies the SLP1 pattern (compile every module of the import
  closure from source, one lean process at a time, nice -n 10, LEAN_NUM_THREADS=2, output
  folder empty and outside the repository, record lake build folder stripped from LEAN_PATH).
  Lane modules: QW4HC*.lean in this folder. REPO = LANE/../../.. (three levels).
- Thresholds for the line `QW4_HEALTH_CONST BUILD OK`:
  T1. every record module in the import closure compiles exit 0;
  T2. every lane module compiles exit 0 with zero sorry-warnings;
  T3. #audit_axioms QW4HC reports non-standard 0 over every theorem under the namespace;
  T4. source scan: no sorry/admit/axiom/native_decide/unsafe/implemented_by in code lines;
  T5. twins 3/3 FAIL on content (non-zero exit, error inside the twin file, not an import
      error); controls 3/3 COMPILE (exit 0, no errors); counts equal;
  T6. anchors: SHA-256 of every record source in the import closure identical before/after;
  T7. peak child resident memory (getrusage RUSAGE_CHILDREN) printed in the report;
  T8. qw4hc_paths.py ends `QW4HC COMPLETE: N/N checks PASS.` and QW4_HEALTH_CONST_results.json
      records every check with its measured value, threshold and source;
  T9. no absolute repo path inside any committed output (rewritten to repo-relative);
  T10. the run ends with the line `QW4_HEALTH_CONST BUILD OK` only if T1-T9 hold.
- Frozen twins (each MUST fail on content; its control MUST compile):
  T-1 widened-range twin: the health conclusion claimed under NON-STRICT hypotheses
      (0 ≤ eps, 0 ≤ alpha, alpha ≤ 2) — false at (0,0) (F1), proof attempt must error inside
      the twin file. Control C-1: the same conclusion under the STRICT record hypotheses
      via DRV1.scalar_healthy — compiles.
  T-2 family-substitution twin: the quantified health statement applied at (0,0) by
      supplying proofs of 0 < 0 — must error inside the twin file. Control C-2: the same
      predicate evaluated at the legal family member (1,1) — compiles (equals C-I's shape).
  T-3 elimination-at-zero twin: the reduced_scalar conclusion asserted UNIVERSALLY (without
      eps ≠ 0) — false at generic points (both sides totalize to 4k^2-12omega^2 versus 0),
      proof attempt must error inside the twin file. Control C-3: reduced_scalar WITH its
      record hypotheses at eps = 1 — compiles.
- A twin that passes means the criteria were wrong: say so in DEPARTURES.md.
- Numbers: every number printed anywhere in this lane comes from qw4hc_paths.py (exact
  Fractions/sympy) or from the Lean norm_num instances, always with its source file and
  hypothesis set named. No floating-point physical constant enters. Footings never pooled
  (this lane has no footing-dependent quantity; the rule is stated for completeness).

## 6. Words this lane will use (exact)

- PROVED (scope): each of C-A .. C-I as earned by the run, with the scope spelled out
  (what is proved about the predicate at the placed point, and what remains the record's
  computer algebra).
- STATEMENT FALSE: the instantiated conclusion of scalar_healthy at (eps, alpha) = (0,0)
  under total division (C-A), if earned.
- NOT EVALUATED: the mathematical reading of A, B, c_s^2 AT the placed point (they are
  undefined there: the eliminations divide by eps and by alpha), and the health of form B's
  OWN scalar sector at its own constants (a different question from this predicate's; named
  as an OPEN step, blocked by the same residual as S12d(a): Mathlib has no Lorentzian
  curvature of a general metric, the covariant variation is sympy).
- OPEN (named steps): (i) the placement eps = c2 = 0, alpha = c14 = 0 as Lean; (ii) form B's
  own clock-perturbation health at its own constants; (iii) any repair of the KM1 reduction
  at eps = 0 (the singular locus) — none proposed here.
- REFUTED is used ONLY if a record claim is earned false by a certificate; this lane
  changes no gate word and edits no record file.

## 7. Deliverables (this folder only)

FROZEN_CRITERIA.md (this file, committed alone first), REPORT.md, QW4HC_HealthConst.lean,
qw4hc_paths.py, build_qw4hc.py, captured outputs (qw4hc_build.out, qw4hc_axioms.out,
qw4hc_twins.out, qw4hc_anchors.out, qw4hc_paths.out), QW4_HEALTH_CONST_results.json,
twins/ (3 twins + 3 controls), DEPARTURES.md, SOURCES.md (every record file read, with
commit pin). Scratch stays in _scratch/ inside this folder and is NOT committed. Read-only
everywhere else: no record file, no astra_63_push file, no lakefile, no DRV1 file, no
other lane's folder is edited.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
