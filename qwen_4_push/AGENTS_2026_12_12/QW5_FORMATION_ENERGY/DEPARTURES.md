# QW5_FORMATION_ENERGY — DEPARTURES

Deviations, implementation definitions, measured pathologies and honest negatives, D1..D13.
Criteria `FROZEN_CRITERIA.md` committed alone first (`d3ba282801`). Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never
pooled.

- **D1 (read-only import, anchored).** The QW4_FORMATION core is imported from the sibling
  folder with `sys.dont_write_bytecode = True`; `formation_core.py`, `qw4_formation.py`,
  QW4's `FROZEN_CRITERIA.md` and QW5_FORMATION_CONT's `qw5_continuations.out` sha256 are
  printed before and after every section and are unchanged (A0 anchors in all three
  captures). The frozen engine is reproduced bit-for-bit: the single-stream canonical run
  stops at `134.41990283` (published `134.41990283016955`), alt at `154.95580872`.

- **D2 (two force representations carried, both reported).** `FROZEN_CRITERIA.md` section 2
  names the system's enclosed charge as the exact sum `Q_tot(x) = sum_{X_i<=x} c_i`. That is
  the **rank** force, and it is the one the action's own variation produces. The sibling
  lane's **CIC** deposit (QW5_FORMATION_CONT D8) is a declared instrument substitution, and
  it is carried here for two reasons: it is the only way to reproduce that lane's published
  numbers (the S3 control), and the difference between the two is itself a result. Every
  frequency, drift and ledger number is reported for BOTH, never mixed. No threshold moved.
  The three representations of the same action give three first-crossing times:
  frozen single-stream (piecewise-linear `Q` from the label interpolation) 134.4199, rank
  (exact step) 119.9088, CIC 156.4923 — a spread of 36.6 tau, larger than the resolution
  ladder's 14.9-20 tau per doubling (QW5 T1(g)). That is reported as the measurement it is.

- **D3 (the frozen merge trigger was run and it cascades; the substituted trigger is
  declared).** `FROZEN_CRITERIA.md` section 3b froze the trigger as "any adjacent pair with
  `X_{i+1} - X_i < delta_merge`". Run at the default `delta = 1e-4 x_ta`, it fires correctly
  at the fold (first merge 118.663 canonical = the crossing time minus
  `delta/|v_close|` to 1.4 tau, as the linear approach predicts) and then, in the
  post-cavern expanding phase, it keeps firing until the whole inventory is consumed:
  **238 merges, N = 240 -> 2 shells** at the 60,000-step cap, with the frozen right-endpoint
  book accumulating `E_int = 31.1` (of `|E0| = 28.1`). That is a measured pathology of the
  proximity trigger, reported as such. Two amendments are declared and both are carried:
  (a) **closing** — the pair must have `dV` directed at coincidence (the frozen form with a
  factor-2 sharper trigger: the cascade still runs late, so this alone is not enough);
  (b) **crossed** — the merge is triggered by the caustic itself, i.e. only a pair that has
  actually inverted merges. (b) is the form used for the step-cap arms and the stop rerun:
  it is inert until the fold, fires exactly at the fold, and produces no spurious late
  merges. The ladder (R4) uses (a), because that is the gate that makes the tau shift
  delta-dependent and measurable. Both forms and their numbers are in the capture.

- **D4 (the energy book of a merge: the frozen defect formula is the right-endpoint one, and
  it is not merge-covariant).** `FROZEN_CRITERIA.md` section 3b froze the defect as
  `(c_i^2 + 2 c_i c_{i+1})/X`. That formula is exact, but it is the defect of the record's
  RIGHT-ENDPOINT label quadrature `sum c (1+lambda)/X`, and that functional is not
  merge-covariant: a chain of merges costs it `O(C^2)` in the merged charge. The book
  therefore uses the MIDPOINT functional `sum c (1 + lambda - c/2)/X` (second-order in the
  label measure, merge-covariant to `O(c^2)`), and reports the same book evaluated on the
  frozen functional beside it. Measured on the 40-merge rank arm: `sum |dE_mid| = 2.76e-02`
  against `sum |dE_right| = 9.52e-01` (34x). This is a quadrature statement derived in A1d,
  not a tuning.

- **D5 (which comoving quadrature is "the action's").** `FROZEN_CRITERIA.md` section 3a
  named the label cell weights `c_i` as the action's. A1d measured that this right-endpoint
  rule is FIRST order in the label measure (errors 3.67e-01 / 1.84e-01 / 9.19e-02 at
  N = 120/240/480, order 1.00) while the cell-midpoint rule — `lambda` and `X` both at the
  cell midpoint — is SECOND order (4.00e-04 / 1.02e-04 / 2.59e-05, order 1.97). Both are
  carried and each is labelled: `com_rank` is the discrete functional whose `X`-gradient is
  the frozen shell force (the discrete conserved quantity, and the one the merge's
  right-endpoint book uses); `com_mid` is the second-order quadrature of the continuum
  action's energy (the physical energy, and the one the merge books against). The first-order
  error of the record's rule, `sum c_i^2/(2X_i) ~ 0.24` at N = 240 (`0.85%` of `|E0|`), is
  the same `O(dlambda)` discreteness QW5 T1(g) identified as the driver of the stopping
  time's convention dependence.

- **D6 (A5's gate measured the force representation, not the quadrature - FAIL reported).**
  A5 froze "comoving drift <= 1e-4 AND Eulerian/comoving >= 3". Measured: 7.43e-04 (com_mid)
  against 1.39e-03 (Eulerian) on the CIC arm — a factor 1.87, FAIL. The decomposition (A5b)
  shows why: on the CIC trajectory every energy definition drifts at 7e-04..4.3e-03, while on
  the rank force the right-endpoint functional drifts at 2.1e-04. The quadrature is not what
  sets the drift; the force representation is. The frozen gate is NOT tuned and NOT waived;
  it is reported FAIL and the decomposition is the finding.

- **D7 (A6's accumulation gate is missed by the witness's own quadrature defect - FAIL
  reported).** A6's derived coefficients are exact (symbolic zeros; finite-difference
  agreement 2.68e-11) but the 3-shell accumulation witness sits at 4.62e-03 against a frozen
  gate of 1e-04, because the witness's own `O(c^2)` label-quadrature defect (D5) is of that
  size; the eta term does remove 98% of the drift (0.242 -> 4.62e-03, ratio 52). The record's
  own time-dependent eta is too slow to separate the term (modulation period `1.5e3` tau;
  with the eta-work 1.31e-04 vs without 1.22e-04 at tau = 40) and is reported, not used. The
  frozen gate is reported FAIL.

- **D8 (ledger event semantics).** The count ledger counts SHELLS crossing the surface
  (one event per shell per step at most), not steps at which some crossing occurred; the
  first implementation counted steps and gave 239 instead of the published 240 for 240
  shells. Fixed before any result was read; the published 240 out / 0 in now reproduces
  exactly. The charge ledger is unchanged (it was always the charge sum) and closes at
  2.4e-14.

- **D9 (momentum is not globally conserved; the merge's momentum book is local).** In a
  fixed central field `sum c_i V_i` is not conserved (the centre exerts forces and absorbs
  momentum). The merge's momentum conservation is therefore checked as a LOCAL identity at
  each merge event (`c_i V_i + c_j V_j = c_new V_new`, residual 0.0e+00 on every event) and
  as an exact rational witness. No global momentum conservation is claimed anywhere.

- **D10 (the fold window and the step cap are different windows, and both are reported).**
  R3's drift is quoted in the frozen gate window `[0, tau*+1]`; the step-cap arms (R2) run to
  60,000 steps and reach tau 254-257, where the drift has grown (2.2e-03-3.4e-03) - that
  growth is the adaptive-dt integrator's, not the merge's (the merged and unmerged arms share
  the pre-merge trajectory exactly). Both windows are printed.

- **D11 (no post-hoc tuning).** No threshold, IC, dt rule, grid or estimator was changed
  after seeing a result. Every amendment above is an implementation definition or a
  substitution forced by a measured failure, and in every case both the frozen form and the
  substituted form are printed beside their numbers. The three gates that were missed
  (A5, A6, and the frozen merge trigger) are reported FAIL where the frozen text does not
  hold.

- **D12 (scope: no Lean, no device run).** This is a numerics + symbolic lane. No Lean ships
  and no `.lean` file was touched. The S-cos device (`fld1_shells.py`, 2400 shells) was NOT
  re-run: its action-level comoving energy and its three explicit-tau source terms are
  DERIVED and verified symbolically and on controlled witnesses, and the claim is scoped to
  that. A device-level run with the derived energy book is a named open step.

- **D13 (no absolute paths; termination line).** No committed output carries an absolute
  repo path; run commands in the report are repo-relative. Every deliverable file ends with
  the termination line.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
