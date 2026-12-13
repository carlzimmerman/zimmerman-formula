# QW5_CERT_MOTION · FROZEN CRITERIA (committed alone, before any script, number, Lean file or build output exists in this folder)

Lane QW5_CERT_MOTION, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.
P14 and P16 are postulates pending screen selection.

## 0. The sentence under attack, and the one object it is attacked for

The record sentence (astra_63_push/WAVE4_CLOSE.md line 9; repeated verbatim in
qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md):

> It does not establish that any observed object satisfies the physical premises.

This lane attacks that sentence for exactly ONE object: the QW5_CARRIER_NONHELD annulus member
(commit 68a731632c; REPORT.md of that lane) — the unique stationary point of F[C,Q] on the record's
own lensing annulus [u1, u2] = [0.12 x_ta, 3.50 x_ta] with C(u1) = C(u2) = 0, the record's fitted
enclosed clock charge as source, mu = 198/Mpc (MKV1 conditional benchmark), at the six stored
`static` cells (log10 M_b = 10.75, z = 0.3; variants c/m/p x footings canonical/alt), both footings
reported separately.

OUT of scope (named, not attempted): any other member or family; the origin-regular family (already
NO-GO in the same lane); formation history; spatial donor allocation; the six fitted W1 CENTRAL
scores as evidence (they stay controls); any gate word; any edit of a record file or of a sibling
lane. This lane writes only inside qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/.

## 1. The frozen task

1. Enumerate every premise the certificate consumes — the frozen H1-H6 family of
   qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/FROZEN_CRITERIA.md section 2 (as carried by
   QW5_MOVING_BRIDGE), the free data, and the J condition — and classify each premise
   **static-verifiable** or **motion-dependent**, with the reason printed beside every row.
2. Derive the motion-dependent premises for THIS member from the derived moving equations of
   astra_63_push/THEORY.md ("The calculation") and qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/
   qw4_covariant_lift.py (B1-B8): the velocity field and the charge current from the conserved
   charge evolution Q_tau + V Q_x = 0, the dQ/dt moving-surface law, and the J <= 0 condition — or
   show J = 0 exactly for this member and what motion does to it.
3. Produce the nonvacuity verdict in the frozen form:
   "the member satisfies all premises statically; the motion premises are [derived / obligations X]",
   with the exact Lean signature of anything that remains.

Frozen outcomes (lane level, mutually exclusive, in this priority order):
**MOTION PREMISES DERIVED (scope)** / **NAMED OBLIGATIONS (exact)** / **NO-GO (the member cannot
satisfy a premise, with proof)**.

## 2. The frozen premise list (what the certificate consumes)

The Lean theorem consumed is `Astra63.Bridge.spherical` -> `Astra63.Unheld.snapshot`
(astra_63_push/Bridge.lean, commit a1c1173e52; independently audited in QW5_MOVING_BRIDGE
f19121a4d0). Its premises, verbatim in the frozen vocabulary (I = Icc 0 (1/25), s inward, u = 1-s,
b = mu R, x = R/r_M, T = 1 + Q(R), q a lower bound of Q on I, z = (q - C)/u):

- **H1** (CLASS-REGULARITY): Q_hat, C_hat, p are C^2 at every point of I.
- **H2a** (signed law): p(s) x^2 u^2 = Q(s) - C(s) on I; at s = 0 this is the frozen p x^2 = Q - C.
- **H2b** (admissibility): |p(s)| < 1 on I.
- **H3** (radial equation): C''(s) + 2 C'(s)/u = -b^2 (Q(s) - C(s)) / (1 - |p(s)|) on I.
- **H4a** (order): q <= Q(s) on I.
- **H4b** (monotonicity): C_hat nonincreasing in s, equivalently C_r >= 0, equivalently rho >= 0.
- **H4c** (inner face): C_hat(1/25) >= 0.
- **H5a** (endpoint): Q_hat(0) = T - 1.
- **H5b** (grid data): 200 <= b, 112 <= x, 119 <= T, q <= 120, T - 1 - q <= 104/100.
- **H6** (definition of f): (1 - f) T (1 - |p(0)|) = Q_hat(0) - (q - z(0)), z(0) = q - C_hat(0).
- **J** (flux condition): the H3 conclusion carries NO constant term. If a constant J is retained
  (`C'' + 2C'/u = -b^2(Q-C)/(1-|p|) + J`), the comparison direction needs J <= 0
  (QW5_MOVING_BRIDGE section 3.6; its twin T3 adds +J and fails on content).

Free data carried beside H1-H6: the definitions of q, T and f; the chart constants K = 4 pi G,
b = mu R, x^2 = R^2 a0/(G M); the admissibility |p| < 1; the numeric bounds; and the physicality
rho >= 0.

## 3. Classification rule (frozen)

- **static-verifiable**: the premise is a predicate of the fixed-time profiles (Q, C, p, rho, z)
  and of the record's grid data, checkable at the member's slice with no time derivative.
- **motion-dependent**: the premise asserts (i) the existence of a velocity field V and a charge
  current j consistent with the conserved charge evolution, (ii) the dQ/dt moving-surface law, or
  (iii) the J <= 0 condition / J = 0 as a statement about motion. These are not predicates of the
  static profiles; they are the conditions under which the slice is a member of the moving system.

A premise that fails its check is FAIL at that row. If it is a premise the certificate actually
consumes on this member's branch, the lane verdict is **NO-GO** for this member, with the failure
printed. A premise that cannot be checked without a moving solution is motion-dependent and must be
either derived from THEORY.md's moving equations or printed as a named obligation with its exact
Lean signature. No third possibility.

## 4. Frozen checks, thresholds, measured values (value and threshold printed separately)

- **R0 reproduction.** This lane's own BVP solve (same read-only inputs, same equation
  C'' - 2C'/u = -eta^2 (Q-C)/(1-|p|), C(u1) = C(u2) = 0, solve_bvp tol 1e-10, same mesh features)
  must reproduce the lane's six published pairs (C(0.8 x_ta), C(x_ta)) to <= 1e-6 absolute. A
  mismatch is a FINDING at value level; the record is never silently repaired and no number is
  re-picked.
- **R1 H2a.** max |p x^2 u^2 - (Q - C)| <= 1e-12 max(1, |Q-C|) on I.
- **R2 H2b.** max |p| < 1 measured on I (the lane's published max over the whole annulus is 0.0819).
- **R3 H3.** max |C'' - 2C'/u + eta^2 (Q-C)/(1-|p|)| over the OPEN interval (0.96 x_ta, x_ta)
  <= 1e-6; the one-sided values at u = x_ta are reported separately under R7.
- **R4 H4.** min (Q - q) >= 0 on I; min rho > 0 on I; C(0.96 x_ta) >= 0.
- **R5 H5.** b >= 200, x >= 112, T >= 119, q <= 120, T - 1 - q <= 104/100, all measured.
- **R6 H6.** |(1-f) T (1-|p(0)|) - (Q(0) - C(0))| <= 1e-12 with f defined by the identity; the
  resulting f against the lane's measured f_x to <= 1e-5 relative.
- **R7 H1 and the edge slope break.** The record's fitted charge is piecewise: M3 carries
  min(x, x_ta) and the donor debit starts at u = x_ta, so Q_u jumps at s = 0. Report
  Delta Q_u = Q_u(0+) - Q_u(0-) and the implied Delta C_uu = -eta^2 Delta Q_u/(1-|p|) at s = 0.
  H1 is recorded FAIL at s = 0 for any member built on the record's charge when
  |Delta C_uu| > 1e-9; H1 on the OPEN interval (0, 1/25] is recorded separately (it is expected to
  PASS). This row is structural (the record's charge data), not numerical.
- **R8 certificate-consumption audit.** Report which premises the member's branch actually
  consumes. If C(x_ta) > q, `Unheld.retention`'s shortfall branch is vacuous: the z, v, a data and
  H3/positivity are not consumed, and `Unheld.inward` closes on the edge values alone
  (T, x, q, C(R), p(R), f). If C(x_ta) < q the z-branch is consumed and R3/R4 are load-bearing.
  The audit is printed, not assumed.
- **R9 motion identities (symbolic literal zeros + numeric residuals).**
  (a) N = Q_u/(4 pi u^2) exactly, from Q = int 4 pi u^2 N du.
  (b) Q_tau + V Q_u = 0 implies N_tau + (1/u^2)(u^2 N V)_u = 0 (continuity), and the velocity
      field is V = -Q_tau/Q_u wherever Q_u != 0.
  (c) The charge current j = N V = -Q_tau/(4 pi u^2) (zero when V = 0 or Q_tau = 0).
  (d) The moving-surface law dQ/dtau = 4 pi U^2 N(U)(U_dot - V(U)) + J0 with
      J0 = 4 pi eps^2 (N V)(eps), J0 = 0 under zero centre current (B8 exact identity); at V = 0 it
      reduces to Q_u U_dot = 4 pi U^2 N U_dot, an identity for every U_dot.
  (e) J = 0: the member's C solves the J = 0 form of H3 exactly; a retained constant J in H3
      needs J <= 0 for z'' >= (b^2 + 2/u^2) z (the sign lemma; the member has J = 0, hence
      J <= 0 with equality).
- **R10 force law.** a_c/a0 = W'(p) - T/u^2 = -(1+Q)/u^2 + W'(p) identically (the moving
  acceleration equation X_tautau = -(1+lambda)/X^2 + W'(p) at the slice, lambda = Q, X = u);
  residual <= 1e-15.

Any frozen threshold missed is FAIL at that row, printed with value and threshold, never re-picked.

## 5. Frozen Lean statements (namespace QW5CertMotion, algebraic layer only)

Every statement below is fixed here; it may be strengthened, never weakened, and any weakening is
reported. Derivative identities that need a calculus structure are done symbolically in
scripts/qw5cm_symbolic.py; the Lean layer carries the algebraic implications:

- `L1 velocity_of_continuity`: if Qu != 0 and Qt + V*Qu = 0 then V = -Qt/Qu.
- `L2 current_of_velocity`: with N := Qu/(4*pi*u^2) and V = 0, the current N*V = 0 and Qt = 0.
- `L3 surface_law_static`: if Qu = 4*pi*U^2*N then Udot*Qu - 4*pi*U^2*N*Udot = 0 for every Udot.
- `L4 flux_sign`: if 0 < u, |p| < 1, Q - C = u*z, 0 <= z, and
  a - 2*z/u^2 = b^2*(Q-C)/(1-|p|) - J/u with J <= 0, then b^2*z + 2*z/u^2 <= a
  (the z-inequality with the retained flux; J = 0 gives equality of the two J-forms).
- `L5 force_law_slice`: -(1+Q)/u^2 + p/(1-|p|) = p/(1-|p|) - (1+Q)/u^2.
- `L6 j_zero_member`: N = Qu/(4*pi*u^2) and Qt = 0 and V = 0 give N_tau = 0 and current = 0 at
  the instant (definitional).

Witnesses: every theorem gets an explicit nonzero rational/numeric witness instance where the
statement admits one (the member's edge values b = 203.18, x = 112.1247, q = 117.95497,
T = 119.97225 for L4/L5; a simple rational for L1-L3).

## 6. Twins and controls (each twin FAILS on content; each control COMPILES)

- T1 velocity sign: V = +Qt/Qu in L1 (the continuity conclusion sign reversed).
- T2 surface law: (Udot + V) instead of (Udot - V) in the B8 identity (or the J0 term dropped
  while the law is claimed unconditionally).
- T3 flux: the L4 conclusion claimed for an arbitrary J (the J <= 0 hypothesis removed).
- T4 force law: the T/u^2 term sign flipped in L5.
Each twin must FAIL with a nonzero exit and an error inside the twin file; each control (the twin
with its mutation undone) must COMPILE. A twin that passes is a FINDING: it means the criteria were
wrong, and it is recorded in DEPARTURES.md.

## 7. The words (frozen)

Lane words exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
NOT EVALUATED / STATEMENT FALSE. Lane outcomes exactly: MOTION PREMISES DERIVED (scope) /
NAMED OBLIGATIONS (exact) / NO-GO (the member cannot satisfy a premise, with proof).

The nonvacuity verdict is stated in the frozen form: "the member satisfies all premises statically;
the motion premises are [derived / obligations X]." MOTION PREMISES DERIVED (scope) requires every
motion-dependent premise of R9-R10 derived for this member with the scope printed (the instant, the
annulus, zero initial velocity). NAMED OBLIGATIONS (exact) is the outcome if any motion premise is
not derivable; then its exact Lean signature is printed. NO-GO requires a printed proof that the
member violates a premise the certificate consumes.

## 8. Lean discipline

Namespace QW5CertMotion. Build from source into an EMPTY folder OUTSIDE the repository, one Lean
process at a time, nice -n 10, LEAN_NUM_THREADS=2, the record lake build folder OFF LEAN_PATH;
toolchain Lean 4.34.0-rc2 (6a10ac8c22beadecabdbb0919c2b50214762f91d), Mathlib 85e3a25e00. Axioms
exactly [propext, Classical.choice, Quot.sound] on every theorem under the namespace; zero sorry /
admit / axiom / native_decide / unsafe; #print axioms over every theorem; twins fail on content;
controls compile; peak resident memory reported; the run ends with QW5_CERT_MOTION BUILD OK only if
everything holds.

## 9. Commit and record discipline

Pathspec-only git add of files this lane creates; `git diff --cached --name-status` before every
commit and foreign staged entries unstaged (worktree untouched); .git/index.lock polled in a
bounded loop (up to ~180 s, 3 s steps), never deleted; on a commit timeout
`git log --oneline -3 -- qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION` checked before retrying.
Never rewrite history, never delete files, _scratch/ untracked. No absolute repo paths inside
committed outputs. No network, no fabricated numbers. Deliverables: this file; REPORT.md;
DEPARTURES.md; SOURCES.md; scripts/; captured .out files; QW5_CERT_MOTION_results.json; twins/ and
twins/controls/.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
