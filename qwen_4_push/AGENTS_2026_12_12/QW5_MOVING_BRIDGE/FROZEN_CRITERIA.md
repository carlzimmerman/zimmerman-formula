# QW5_MOVING_BRIDGE — FROZEN CRITERIA (committed alone, first)

Lane QW5_MOVING_BRIDGE, qwen_4_push wave 2026-12-12 (WAVE5.md, CLOSURE step 4). Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never
pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates
pending screen selection.

This file is committed ALONE, before any script, number, Lean file or build output exists in
this folder, per qwen_4_push/AGENTS_2026_12_11/BRIEF.md and WAVE5.md.

## 0. Scope, and the mid-lane re-aim (recorded here before any work)

WAVE5.md dispatched this lane to state and prove the bridge H1-H6 -> Astra63.Unheld.snapshot.
While this lane was starting, astra_63_push/Bridge.lean landed (commit a1c1173e52) proving
exactly that implication in Lean (declarations `Astra63.Bridge.fromRadial`, `.frozen`,
`.spherical`, all inside `Unheld.snapshot`). The parent re-aimed this lane:
do NOT re-prove that direction. The frozen task set is now:

- **A. Independent verification** of astra_63_push/Bridge.lean (rebuild, warnings as errors,
  axiom audit, twins, nonvacuity examples) with every discrepancy reported at value level.
- **B. The remaining CLOSURE step-4 gap: the OTHER direction, solution -> premises.** From an
  actual moving spherical P != 0 solution of the QW4_MOVING_ACTION sector, derive the frozen
  H1-H6 premise family (QW4_MOVING_ACTION/FROZEN_CRITERIA.md section 2) as far as it can be
  derived, and name exactly what cannot.
- **C. Fresh re-verification** of the repaired covariant script
  qw4_covariant_lift.py: control + the four frozen mutations (polarization sign, dropped 2/r
  spherical factor, nonzero inner flux, dropped r^2 volume weight), never stale captures.

Lane word set (frozen): **PREMISES DERIVED (scope)** / **PREMISES = NAMED OBLIGATIONS (exact)**
/ **NO-GO**, plus **BRIDGE INDEPENDENTLY VERIFIED** or **DISCREPANCIES** with values.

## 1. The frozen interface (what the premises are, exactly)

Fixed chart and units, as frozen in QW4_MOVING_ACTION/FROZEN_CRITERIA.md section 2 (unchanged
here): x^0 = ct; x = r/r_M with r_M^2 = G M / a0; tau = t sqrt(a0/r_M); K = 4 pi G;
s = 1 - r/R (inward), u = 1 - s = r/R; I = Icc 0 (1/25); b = mu R; x = R/r_M; T = 1 + Q(R);
q a lower bound of Q on I.

Frozen H1-H6 (verbatim from QW4_MOVING_ACTION/FROZEN_CRITERIA.md section 2, functions of s):

- H1 smoothness: Q_hat, C_hat, p are C^2 at every point of I (ContDiffAt).
- H2 signed law: p(s) x^2 = Q_hat(s) - C_hat(s) and |p(s)| < 1 on I.
- H3 radial equation: C''(s) + 2 C'(s)/u = -b^2 (Q_hat(s) - C_hat(s))/(1 - |p(s)|) on I.
- H4 order: q <= Q_hat(s) on I; C_hat nonincreasing in s (equivalently C_r >= 0, equivalently
  rho >= 0 through C_r = 4 pi r^2 rho / M); C_hat(1/25) >= 0.
- H5 endpoint data: Q_hat(0) = T - 1; 200 <= b, 112 <= x, 119 <= T, q <= 120,
  T - 1 - q <= 104/100.
- H6 f-definition: (1 - f) T (1 - |p(0)|) = Q_hat(0) - (q - z(0)), z(0) = q - C_hat(0).

**H2 normalization correction (frozen into this lane's vocabulary, per the parent message and
astra_63_push/WAVE4_CLOSE.md).** The physical law is p = K P_r / a0 = (Q - C)/(r/r_M)^2 with
the LOCAL radius r = R u. Written with the fixed outer x = R/r_M it is

    p x^2 u^2 = Q - C      (Astra's slice form; already used by Astra63.Moving hP),

whereas the frozen H2 as printed, p x^2 = Q - C, is the u = 1 (outer-edge, s = 0) instance.
Both coincide at s = 0 exactly; they cannot both hold in the interior away from s = 0, because
subtracting forces p = 0 (zero polarization). This lane carries both forms separately, states
which one each theorem consumes, and NEVER combines the two interior identities away from
s = 0. Bridge.frozen (frozen normalization) and Bridge.spherical (physical normalization) are
audited as two separate interfaces; `fromRadial` consumes H2 only at s = 0, which is why the
physical class satisfies it.

## 2. Frozen audit protocol for astra_63_push/Bridge.lean (task A)

Performed in a fresh object directory OUTSIDE the repository, one Lean process at a time,
nice -n 10, warning-as-error ON (`-DwarningAsError=true`), the record lake build folder OFF
LEAN_PATH (only Mathlib and its dependencies pre-compiled; Unheld compiled from source into
the fresh directory, then Bridge.lean resolved against it):

1. SHA-256 of astra_63_push/Bridge.lean, Unheld.lean, Moving.lean, check_bridge.sh and
   bridge_examples.py recorded before and after; unchanged required.
2. Unheld.lean exit 0, then Bridge.lean exit 0, both with -DwarningAsError=true and zero
   error lines.
3. `#print axioms Astra63.Bridge.{fromRadial,frozen,spherical}` (plus an environment-walk audit
   over the namespace) must show exactly [propext, Classical.choice, Quot.sound] and no
   sorryAx.
4. Twins generated FRESHLY by this lane from Bridge.lean by its own edits (not cited from
   codex's captures): Sign = (1 - |p s|) -> (1 + |p s|); Planar = the term
   " + 2*deriv C s/(1-s)" removed. Both must FAIL with a nonzero exit and an error inside the
   twin; the unchanged control (Bridge.lean) must compile. A twin that compiles is a FINDING:
   it means the claimed content is not carried, and must be reported at value level.
5. astra_63_push/bridge_examples.py rerun as-is (python3 -B, assertions on): both examples
   (frozen C = q + u^2/2, spherical C = q + u^3 - u^4/4; b = 200, x = 112, q = 118,
   p = 1/(1 + b^2 x^2)) must print "all exact checks passed", and each must FAIL the other's
   interior identity at u = 24/25.
6. Independently recomputed exact rationals for those examples (own script, own arithmetic;
   never re-printed from codex's capture): T, f, p, b, x, q, the u = 24/25 residuals of both
   crossed identities, and the f >= 99/100 margin.
7. Every number quoted from codex's WAVE4_CLOSE.md / README is compared with this lane's own
   fresh run; a mismatch is a DISCREPANCY reported with both values. No silent repair of
   astra_63_push/** (read-only).

## 3. Frozen task B: solution -> premises, and the derivation rules

The moving sector is QW4_MOVING_ACTION's (qw4_covariant_lift.py identities A0, B1-B8;
QW4_SphAction.lean). Its slice images are the frozen local identities of
astra_63_push/THEORY.md:

    (T1) p = (Q - C)/(local x)^2  i.e.  p x^2 u^2 = Q - C,  |p| < 1;
    (T2) S_s = -R (a_c + g) = -R a0 p/(1 - |p|) = R (K/mu^2) rho_s   [force law + rho lock B3];
    (T3) C_s = -4 pi R^3 u^2 rho / M   (C_r = 4 pi r^2 rho / M)     [charge definition];
    (T4) K = 4 pi G, b = mu R, x^2 = R^2 a0/(G M), u = 1 - s, r = R u.

Frozen classification rule. Each of H1-H6 is assigned exactly one provenance tag, with the
Lean theorem or the record citation printed beside it:

- DERIVED-SLICE: follows from T1-T4 by exact algebra (Lean-proved in this lane).
- NAMED-OBLIGATION: follows only from the P-elimination / EL_P identification that
  QW4_MOVING_ACTION REPORT section 7 item 2 leaves OPEN (its EL_P is third order, B5).
- CLASS-REGULARITY: a smoothness requirement on the solution class, not a consequence of the
  equations.
- FREE-DATA: a definition, a convention, an admissibility restriction, or external grid data
  that no equation can supply.

Frozen expected content (to be confirmed or refuted by the work, never assumed):
H3 in the physical (u^2) normalization is DERIVED-SLICE from T1'-T4 where T1' is the physical
signed law, with the force law T2 and the charge definition T3, PROVIDED both the signed law
and the force law are available; both are the single NAMED-OBLIGATION (P-elimination). H4b
(C nonincreasing / C_r >= 0) is DERIVED-SLICE from T3 and rho >= 0. H1 is CLASS-REGULARITY.
H2b (|p| < 1), H4a (q <= Q), H4c (C(1/25) >= 0), H5 (endpoint + numeric bounds) and H6 (f
definition) are FREE-DATA/definitions, with the H5 numeric bounds certified elsewhere (the
six-row exact rational certificate of QW4_MOVING_ACTION, quoted, not refitted).
Any row that cannot be assigned one of these four tags with a printed reason is a failure of
this lane's task.

Frozen Lean obligations (statements fixed here; proofs may be adjusted only by strengthening,
never weakening, and every weakening is reported):

- `h3_sform` : from (a) C'(s) = -4 pi R^3 u^2 rho(s)/M, (b) HasDerivAt rho (rho_s) s with
  rho_s = (mu^2 R a0/K) p(s)/(1-|p(s)|), (c) Q(s) - C(s) = p(s) x^2 u^2, and (d) the constant
  identities K = 4 pi G, b = mu R, x^2 = R^2 a0/(G M), conclude
  deriv (deriv C) s + 2 deriv C s/u = -b^2 (Q s - C s)/(1 - |p s|).
- `h2_edge` : the physical interior law at u = 1 (s = 0) IS the frozen H2 instance; and
  `h2_exclusive` : both interior identities together, away from s = 0, force p = 0.
- `mono_from_density` : rho >= 0 on I plus the charge definition give AntitoneOn C I
  (the H4b derived form).
- Witnesses: every theorem gets a nonzero rational witness instance (the bridge_examples.py
  family, recomputed by this lane's own script; witness values emitted by script, never
  hand-typed into Lean).

## 4. Frozen task C: fresh covariant captures

qw4_covariant_lift.py is copied byte-identically into this lane (SHA-256 printed and compared
against the record file at run time; a mismatch is a finding) and run fresh here:
control (exit 0, 16/16), --mutate-sign (exit 1, B2+B4), --mutate-2over (exit 1, B2+B4),
--mutate-flux (exit 1, B8d), --mutate-measure (exit 1, B2+B3+B4). The .out captures of THIS
run are the evidence; no capture of any other lane or session is cited as evidence. Any
difference from QW4_MOVING_ACTION's committed key lines is reported at value level.

## 5. Frozen words, failure rules

- PREMISES DERIVED (scope): only if every H2-H4 item is Lean-derived from T1-T4 with no named
  obligation left. (Not available if the P-elimination is needed; that is expected.)
- PREMISES = NAMED OBLIGATIONS (exact): the honest outcome if at least one premise needs the
  P-elimination; then the exact statement of the obligation is printed with its Lean
  signature, plus the complete four-tag table for H1-H6.
- NO-GO: if the reverse direction contradicts the frozen premises (e.g. the two H2 forms are
  inconsistent in the interior for every nonzero solution) — then the contradiction is
  printed as a theorem.
- BRIDGE INDEPENDENTLY VERIFIED: only if the audit of section 2 passes in full (exit 0 with
  warnings as errors, axioms standard, both twins failing on content, examples' checks
  passing, anchors unchanged). DISCREPANCIES otherwise, each with both values.
- A frozen target that fails is reported FAIL/REFUTED at that row only, never generalized.
  No patch, no pooling across footings, no re-picked numbers. No fabricated numbers; an
  honestly reported FAIL is a deliverable.

## 6. Frozen Lean discipline

Namespace QW5. Build from source into an EMPTY folder OUTSIDE the repository, one Lean process
at a time, nice -n 10, LEAN_NUM_THREADS=2, the record lake build folder OFF LEAN_PATH,
toolchain Lean 4.34.0-rc2 (6a10ac8c22beadecabdbb0919c2b50214762f91d), Mathlib 85e3a25e00.
Axioms exactly [propext, Classical.choice, Quot.sound] on every theorem under QW5 and on the
record namespaces consumed; non-standard 0; zero sorry/admit/axiom/native_decide/unsafe.
Twins each FAIL on content (error inside the twin file); controls COMPILE. Peak resident
memory reported. **H2 ghost-field discipline:** no theorem of this lane may contain both
x^2 p = Q - C and x^2 u^2 p = Q - C as interior premises on a set where u != 1; the only
permitted joint appearance is the exclusivity theorem `h2_exclusive`, whose conclusion is
p = 0 (the recorded correction, not a contradiction of the record).

## 7. Commit and record discipline

Pathspec-only git add of files this lane created; `git diff --cached --name-status` checked
before every commit and foreign staged entries unstaged (worktree untouched); .git/index.lock
polled in a bounded loop (up to ~180 s, 3 s steps) and never deleted; on a commit timeout,
`git log --oneline -3 -- qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE` checked before
retrying. Never rewrite history, never delete files, `_scratch/` untracked. No absolute repo
paths inside committed outputs. No network. Deliverables: this file; REPORT.md; Lean modules;
scripts; captured .out files; QW5_MOVING_BRIDGE_results.json; twins/ and twins/controls/;
DEPARTURES.md; SOURCES.md. Every deliverable file ends with the termination line verbatim.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
