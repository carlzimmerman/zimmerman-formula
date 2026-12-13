# QW4_MOVING_ACTION — FROZEN CRITERIA (committed alone, first)

Carl's decision wave, 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

This file is committed ALONE, before any script, number, Lean file or build output exists
in this folder, per the wave brief (qwen_4_push/AGENTS_2026_12_11/BRIEF.md).

## 1. The frozen question (astra_63_push/CHAIN.md, first job)

Derive the moving spherical equations with P != 0 from the action, keeping the radial
volume factor and all boundary terms; vary the full time-dependent configuration BEFORE
setting v or P to zero; connect the result to Astra63.Unheld.snapshot
(astra_63_push/Unheld.lean); replace unheld.py's floating inputs with rational enclosures.
The shortest meaningful target is a LOCAL ACCELERATION CERTIFICATE. Certifying the whole
theory also requires existence, cosmology and observations; those are not this lane's
target and are not claimed here.

## 2. Frozen units, chart and premise separation (CHAIN step 1)

Fixed once, before any variation: x^0 = ct; x = r/r_M with r_M^2 = G M / a0;
tau = t sqrt(a0/r_M); K = 4 pi G; kappa = 1/2 FITTED; Z = 2 sqrt(8 pi/3).
Measured inputs (the grid node parameters at log10 M_b = 10.75 and z = 0.3 of
closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz; the adopted SI
convention MPC = 3.0857e22 m as used by rgk1_ko2B.py; mu = 198/Mpc as MKV1's conditional
benchmark) are kept in a SEPARATE premise structure from the fitted constants (kappa,
5.41, L*) and the postulates (P14 gamma = 0 in the last steps, P16). No field equation or
gate conclusion enters the input structure. The two footings are never pooled.

Frozen snapshot premise family H1-H6 (the bridge hypotheses, functions of s in
Icc 0 (1/25), u = 1-s, r = R(1-s), b = mu R, x = R/r_M, T = 1 + Q(R), q a lower bound
of Q on the interval):

- H1 smoothness: Q_hat, C_hat, p are C^2 at every point of Icc 0 (1/25) (ContDiffAt).
- H2 signed law: p(s) x^2 = Q_hat(s) - C_hat(s) and |p(s)| < 1 on Icc 0 (1/25).
- H3 radial equation (s-form of C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)):
  C''(s) + 2 C'(s)/u = -b^2 (Q_hat(s) - C_hat(s))/(1 - |p(s)|) on Icc 0 (1/25).
- H4 order: q <= Q_hat(s) on Icc 0 (1/25); C_hat nonincreasing in s (equivalently
  C_r >= 0, equivalently rho >= 0 through C_r = 4 pi r^2 rho / M); C_hat(1/25) >= 0.
- H5 endpoint data: Q_hat(0) = T - 1; and the numeric bounds hb: 200 <= b, hx: 112 <= x,
  ht: 119 <= T, hq: q <= 120, hgap: T - 1 - q <= 104/100.
- H6 f-definition: (1 - f) T (1 - |p(0)|) = Q_hat(0) - (q - z(0)) with z(0) = q - C_hat(0),
  i.e. (1-f) T (1-|p(0)|) = p(0) x^2.

CONCLUSION (frozen): 99/100 <= f, composed ONLY from the bridge lemmas and
Astra63.Unheld.snapshot, standard axioms [propext, Classical.choice, Quot.sound], zero
sorry. The center flux constant J of the r-space radial integration is RETAINED until
regularity removes it (J = 0 at a regular centre); it is never silently dropped.

## 3. Frozen numeric targets (six rows; footing in {canonical, alt} x variant in {c,m,p};
node LMG = 10.75, ZG = 0.3; per CHAIN step 4, rational enclosures replace the floats)

For every row, all of the following must hold as EXACT rational inequalities with strictly
positive slack, computed in exact rational arithmetic (Python fractions.Fraction) with no
floating point allowed to enter a proved inequality:

- R = xta * rM / MPC in Mpc; b = 198 R; require 200 <= b.
- x = xta; require 112 <= x.
- A, B, T = 1 + X + M3(x * f) for f in {4/5, 24/25, 1} under mode 1 outside xset:
  M3 = Cin + t (X m_nfw(min(x,xta)/xs)/mt - CRs), m_nfw(y) = ln(1+y) - y/(1+y);
  require T >= 119 and q := B - 1 <= 120 and 0 <= T - B <= 104/100.
- h = T - B + q / ((24/25) cosh(b/25)); require 0 <= h and h < x^2 (the |p| < 1 admissibility proxy).
- f_enc = 1 - h/(T (1 - h/x^2)); require 99/100 <= f_enc.

Enclosure method (frozen): every transcendental is enclosed by exact rational series with
proven truncation bounds - ln(1+y) via artanh(1/3)-type series after dyadic argument
reduction (ln 2 = 2 artanh(1/3); ln(1+y) = n ln 2 + ln((1+y)/2^n) with the reduced
argument in [1,2)); cosh and exp by their power series with explicit geometric tail
bounds. Every comparison is exact rational arithmetic on the enclosures. Verification-only
cross-checks (never part of a proof): enclosure centres agree with the floats printed by
astra_63_push/unheld.py within 1e-9; recomputed A and T agree with
compensated_results.json rows[*]['static']['T'] within 1e-10 (unheld.py's own tolerance);
mode == 1, xset < (24/25) x, min(X, xs, mt, t) > 0 checked exactly. Baseline replay
`python3 -B astra_63_push/unheld.py` must exit 0 and reproduce the range quoted in
astra_63_push/THEORY.md (0.990827 to 0.991111).

Failure rule: if any frozen target fails on an honest rerun, that row is reported FAIL
with its exact slack; no patching, no pooling across footings, no re-picking of q.

## 4. Frozen words (lane vocabulary, exactly as the brief defines them)

- PROVED (scope): step 1 (premise freeze, Lean type compiled); step 4 (snapshot bridge:
  every hypothesis of Astra63.Unheld.snapshot instantiated from H1-H6, Lean-certified;
  rational enclosures; six-row certificates). Claim closure ONLY for this scope.
- PROVED MODULO <named step>: used only where a symbolic script establishes something the
  Lean record does not yet certify; the named step is written beside every use.
- OPEN (step): the covariant first variation of the moving P != 0 sector (FEQ1-class
  dominated-convergence machinery with the P slot active, plus the symmetric-criticality
  link SRA1/TPS1 cite); the identification of the first-order signed law as the EL_P of
  the lifted spherical density; epsilon-expansion remainder estimates; CHAIN step 5
  (nonvacuity of the full theory: existence over a time interval, formation history).
- REFUTED / STATEMENT FALSE / NOT EVALUATED: reserved; a frozen target that fails is
  reported REFUTED at that row only, never generalized.

## 5. Frozen controls and twins (LEAN discipline)

- Build: build_qw4.py adapted from closure_2026_12_11/SLP1_radial_slip/build_slp1.py,
  REPO depth three levels (LANE/../../..), compiling from source into an EMPTY folder
  OUTSIDE the repository; the record's own lake build folder OFF the search path (only
  Mathlib and dependencies pre-compiled); astra_63_push/Unheld.lean compiled from source
  as a record module and anchored by SHA-256; one lean process at a time; nice -n 10.
- Axioms: #print axioms equivalent audit over EVERY theorem under the namespaces QW4 and
  Astra63.Unheld; only [propext, Classical.choice, Quot.sound]; no sorryAx; source scan
  for sorry / admit / axiom / native_decide / unsafe / implemented_by: zero code lines.
- Witnesses: every premise class has a non-zero member; the main statements have explicit
  witnesses. Frozen witness family for the bridge premises: C(u) = a + (K/2) u^2,
  Q(u) = C(u) + p x^2, K = b^2 p x^2/(1-p), 0 <= p < 1, a >= 0, u = 1-s, with concrete
  rationals chosen BY SCRIPT to satisfy H1-H6 including hb-hgap; the witness values are
  emitted by the script, never hand-typed.
- Twins (each MUST fail to compile, error inside the twin file; each control MUST compile):
  - T1 polarization sign reversed: the lock/bridge with (1 + |p|) in place of (1 - |p|)
    (equivalently p -> -p in H2/H3); control = the same file with the mutation undone.
  - T2 spherical term removed: the radial equation premise without the 2 C'/u term
    (planar-style), i.e. the bridge demanded from C'' alone; control likewise.
- Script twin T3: qw4_spherical_el.py in MUTATE mode drops the r^2 radial volume factor;
  its internal identity checks must then FAIL (nonzero exit); the unmutated control must
  exit 0.
- Anchors: SHA-256 of every record source in the import closure (including
  astra_63_push/Unheld.lean) identical before and after the run. Peak resident memory of
  the build reported. The run ends with "QW4 BUILD OK" only if everything holds.

## 6. Commit and record discipline

Pathspec-only git add of files this lane created; git diff --cached --name-status checked
before every commit; foreign staged entries unstaged (worktree untouched). index.lock
polled in a bounded loop, never deleted while live; on a commit timeout check
git log --oneline -3 -- qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION before retrying.
No absolute repo paths inside committed outputs. Scratch stays in _scratch/ (NOT
committed). No network. No fabricated numbers; an honestly reported FAIL is a deliverable.
Deliverables: this file; REPORT.md; Lean modules + scripts + captured .out files;
QW4_MOVING_ACTION_results.json; twins/ and twins/controls/; DEPARTURES.md; SOURCES.md
(every record file read, with commit pin). Every deliverable file ends with the
termination line verbatim.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
