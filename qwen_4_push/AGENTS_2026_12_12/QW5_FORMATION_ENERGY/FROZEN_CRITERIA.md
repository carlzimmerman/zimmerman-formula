# QW5_FORMATION_ENERGY — FROZEN CRITERIA (committed alone, first)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY`, wave 2026-12-12. Information
only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings
never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, judged
separately at every step. P14 and P16 are postulates pending screen selection.

This file is committed ALONE, before any script, number, JSON, capture or twin exists in
this folder, per `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (every rule applies in full,
with this wave's termination line).

## 1. The frozen question

Two named opens of the record, taken together because the second needs the first:

- **Named open (QW5_FORMATION_CONT REPORT section 7 item 3; QW5_G0B_POST REPORT section 9
  item 5).** The multi-stream continuation's energy drift (1.512e-03) is measured with an
  EULERIAN grid quadrature of `F[C,Q]`, and no action-level comoving energy exists for the
  S-cos family. Task: derive the comoving energy quadrature from the action — the volume
  form, the comoving density and the multiplier slot — for the S-cos family, exact where
  possible, sympy-checked.
- **Named open (QW5_FORMATION_CONT REPORT section 7 item 2).** The multi-stream
  continuation chatters (52,179 counting events in 60,000 steps) because the force has an
  O(d_lambda) discontinuity at coincident pairs. Task: implement shell-merging/smoothing
  with a conservative scheme (merged shells conserve charge, momentum and energy), and
  quantify chatter events before/after, the energy drift, the tau shift, and whether the
  fold survives.
- **Carried from the dispatch.** Rerun the frozen stop with the conservative scheme at the
  frozen parameters, both footings, and report tau* with its convention stated, plus the
  signed-delivery ledger.

Frozen outcomes (the dispatch's words, scoped in section 7 below):
**COVARIANT ENERGY DERIVED + continuation REGULARIZED (numbers) / PARTIAL (which half) /
OPEN (exact step).**

Read-only sources, never edited: `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/` (the frozen
engine, imported read-only and sha256-anchored), `qwen_4_push/AGENTS_2026_12_12/
QW5_FORMATION_CONT/` (the continuation lane and its published numbers, used as the
reproduction target), `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/` (the device-level open
this lane answers at the action level), `astra_63_push/THEORY.md` (the action, `F[C,Q]`,
`W(p)`, the shell equation, the energy check), `astra_63_push/CHAIN.md`,
`fable52_push/FLD1_fold_reach/fld1_shells.py` (the S-cos initial-data family, read-only).
`SOURCES.md` pins every file with its commit.

## 2. The frozen system (unchanged; only the energy instrument and the merge are new)

Exactly QW5_FORMATION_CONT FROZEN_CRITERIA section 2 (THEORY.md; MOVING_CRITERIA H3):

- x = r/r_M, tau = t sqrt(a0/r_M), eta = mu r_M, T = 1 + Q, lambda = Q.
- p = (Q - C)/x^2, |p| < 1; W(p) = -|p| - log(1-|p|); W'(p) = p/(1-|p|).
- `F[C,Q] = int [ (C_x)^2/(2 eta^2 x^2) + x^2 W(p) ] dx`; Euler equation
  `C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-|p|)`; BC1 `C(x_in) = 0`, BC2 `C_x(x_out) = 0`
  (adopted closures, flagged as in QW4_FORMATION D1).
- Shell equation `X_tautau = -(1+lambda)/X^2 + W'(p(X))`; the label lambda is the enclosed
  charge at that shell. Phantom counted ONCE.
- Multi-stream enclosed charge: `Q_tot(x) = sum_{X_i <= x} c_i` with per-shell charge
  `c_i = lambda_i - lambda_{i-1}` (equal to d_lambda in the unmerged engine — the frozen
  reduction; unequal only after a merge, which is this lane's new sector).
  `a(x) = -(1 + Q_tot(x))/x^2 + W'(p(x))`, a function of position only.
- Benchmark geometry: record-pinned, loaded at runtime through the record's own loader
  `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py` at
  LMG = 10.75, ZG = 0.3, variant c; record inequalities x >= 112 and mu R >= 200 asserted
  before use. Canonical x_ta = 112.12474168671008, eta = 1.812078878865951; alt
  x_ta = 123.272717, eta = 1.648361. No new constant enters.
- Frozen run parameters for every run of this lane: family E1, R0 = x_ta, lam_max = 100,
  n_lambda = 240, n_x = 481, frozen dt rules (`dt0 = 0.002 tau_c`, factor 1.3/0.5, floor
  1e-8, cap 0.05 tau_c), step cap 60,000, wall cap declared per run and reported.

## 3. Frozen instrument

The QW4_FORMATION engine is imported read-only, never copied into this folder, never
edited: `sys.dont_write_bytecode = True; sys.path.insert(0, <QW4_FORMATION>);
import formation_core as fc`. Its sha256 is printed before and after every section and
must be unchanged (anchor A0 in every capture). This lane's engines SUBCLASS `fc.Engine`
and reuse the frozen `SplitSolver`, monitor order, dt rules, step cap and split
tolerances unchanged. The multi-stream rule is re-implemented here (not imported from the
sibling lane) so that the merge-off arm can be checked against the published QW5 numbers
as a control (S3): a faithful re-implementation must reproduce them.

### 3a. The action and the comoving energy (Task 1 definitions, frozen)

The record's action, verbatim from `astra_63_push/THEORY.md` section "How to generate a
candidate without fitting the split" and its energy paragraph:

```
S[C,Q,X] = int dtau { F[C,Q] + int_0^Lambda dlambda [ (dX/dtau)^2/2 - (1+lambda)/X ] }
F[C,Q]   = int dx [ (d_x C)^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2) ]
```

The frozen definitions of the comoving energy instrument are:

- **Volume form.** `dx = X'(tau,lambda) dlambda`, `X' = dX/dlambda > 0` (the Jacobian of
  the material map). The field functional in the label frame is
  `F = int_0^Lambda dlambda dlambda X'(tau,lambda) [ .. ]`, i.e. the quadrature nodes are
  the LABELS and the weight is `X' dlambda`. Per unit solid angle the comoving volume
  carried by a label cell is `X^2 X' dlambda`; with the 4 pi restored, `dV = 4 pi X^2 X' dlambda`.
- **Comoving density.** `rho_com = dlambda/dV = 1/(4 pi X^2 X')` — charge per unit physical
  volume carried by a label interval, i.e. the density of the label measure. It is the
  quantity that enters `F` through `Q_tot`, and it is conserved per label by construction
  (each shell keeps `c_i`; no source or sink).
- **Multiplier slot.** `Q` is not an independent field: `Q_tot(x) = sum_{X_i <= x} c_i`
  enforces the continuity statement `Q_tau + V Q_x = 0`. The slot of its Lagrange
  multiplier is filled by the Q-variation of the field functional,
  `delta F/delta Q(x) = W'(p(x))` exactly, and that multiplier is exactly the `+W'(p)`
  term of the shell equation. Phantom counted once = the coefficient of `W'` in `X_tautau`
  is exactly +1 and the coefficient of `W` in `F` is exactly +1.
- **Action-level comoving energy.**
  `E(τ) = int dlambda [ X' f(X) + (dX/dtau)^2/2 - (1+lambda)/X ]`,
  `f(x) = C_x^2/(2 eta^2 x^2) + x^2 W(p)`, with `L1 = f(X_min)`, `L2 = f(X_max)`.
  Exact on-shell identity (frozen as check A3): `dE/dtau = L2 * dX_max/dtau - L1 * dX_min/dtau`.
- **Eulerian diagnostic (for comparison only, not the action's energy):**
  `F_eul = sum_i [ C_x^2/(2 eta^2 x_g^2) + x_g^2 W(p) ] * w_g` with `w_g = gradient(x_g)` on the
  solver grid regenerated from the shell positions every step. This is what
  QW5_FORMATION_CONT measured; it is a different quadrature of the same integrand.
- **S-cos family.** `fable52_push/FLD1_fold_reach/fld1_shells.py` grid
  `X_i = logspace(log10(0.03 XM), log10(15 XM), N)`, `MX_i = (4 pi/3) nbar0 X_i^3`,
  `XM = (M_b/((4 pi/3) nbar0))^(1/3)`, Hubble mode `r_i = X_i/(1+z_i)`,
  `v_i = H(z_i) r_i`, `z_i = 10`, `N = 2400`, `A = 11.3` (the cosmic share). Hence the
  label function is exactly `lambda(u) = u^3` with `u = X/XM`, and the comoving density is
  exactly uniform. These closed forms are frozen as check A1.
- **S-cos explicit tau-dependence.** The device's force carries a background term linear in
  r, `A(t) r` with `A = -(4 pi/3) G rho_b0 a(t)^-3 + Omega_L H0^2`, a ramped baryon mass
  `M(t) = M_b * smoothstep((t-t_i)/t_ramp)` and (optionally) a time-dependent eta. Each is
  an explicit tau-dependence of the reduced Lagrangian, so the comoving energy of the
  S-cos family is conserved only modulo the exact source term
  `dE/dtau = boundary work - (dL/dtau)_explicit`, with
  `(dL/dtau)_explicit = (dF/deta) etadot + ...` for eta and the linear-background term for
  `A(t)`. Frozen as check A6.

### 3b. The conservative merge (Task 2 definitions, frozen)

- **Trigger.** Sort by position; any adjacent pair with `X_{i+1} - X_i < delta_merge` is a
  candidate. Candidates are merged greedily, in order of increasing separation,
  disjointly (a shell merges at most once per step). Pairs straddling the accounting
  surface `x_surface = x_ta` are NEVER merged (the ledger must not see a merge cross the
  surface).
- **Merge rule (both schemes conserve charge and momentum exactly).**
  `c_new = c_i + c_{i+1}`; `lambda_new = lambda_i + c_new`;
  `V_new = (c_i V_i + c_{i+1} V_{i+1}) / (c_i + c_{i+1})`.
- **Scheme B (default, "book").** `X_new = (c_i X_i + c_{i+1} X_{i+1})/(c_i + c_{i+1})`
  (charge-weighted; no spurious position shift). The discrete self-energy defect
  `Delta E = (c_i^2 + 2 c_i c_{i+1}) / X_merge` (exact, the difference of the frozen
  self-inclusive convention `-(1+lambda)c/X`) is booked in an internal reservoir `E_int`,
  and the closure `E_res + E_int = const` is required to hold to roundoff.
- **Scheme A ("exact").** `X_new` solved from exact energy conservation,
  `X_new = -(1+lambda_new) c_new / (E_pair - (1/2) c_new V_new^2)`; report the position
  shift `|X_new - X_book|/X_book`. `E_int` stays zero.
- **Smoothing arm (not a merge).** The enclosed charge is deposited with a fixed
  smoothing length `h` (top-hat of width `h` instead of the grid cell) — the "smoothing
  length at coincident pairs" variant; shells are never removed. Reported beside merging,
  never substituted for it.
- **Defaults frozen before any run.** `delta_merge = 1e-4 * x_ta` (canonical 1.1212e-02,
  alt 1.2327e-02) and scheme B for the stop rerun (S1-S2). The ladder
  `delta_merge/x_ta in {1e-3, 1e-4, 1e-5, 1e-6}` is run on both footings for R4/R5.
- **No post-hoc tuning.** Every threshold below is fixed here. Any change found necessary
  is declared in DEPARTURES.md with the frozen and substituted forms printed side by side
  in the capture, and the frozen gate is reported FAIL where the frozen text does not hold.

## 4. Task 1 protocol (A-series) — the comoving energy derived

- **A1 (volume form and comoving density, exact).** sympy: (a) the substitution identity
  `int_{X(0)}^{X(Lambda)} f(x) dx = int_0^Lambda f(X(lambda)) X'(lambda) dlambda` on an
  explicit closed-form witness (`X = (a^3 + b lambda)^(1/3)`, `f` polynomial); (b) the
  S-cos closed forms: `lambda(u) = u^3`, `X'(lambda) = XM/(3 lambda^(2/3))`,
  `dlambda/dV = 3/(4 pi XM^3)` identically constant — three symbolic zeros; (c) the same
  three residuals evaluated on the actual S-cos grid shape (logspace, N = 2400) at
  <= 1e-15 relative, and on the 240-shell frozen grid.
  PASS iff every symbolic residual simplifies to 0 and every float residual <= 1e-14.
- **A2 (Euler-Lagrange, exact).** sympy: (a) `delta S/delta C = 0` gives
  `C_xx - 2 C_x/x + eta^2 (Q-C)/(1-|p|) = 0` with residual identically 0; (b) `delta S/delta X`
  gives `X_tautau + (1+lambda)/X^2 - W'(p(X)) = 0` with residual identically 0, the field's
  contribution carrying the correct sign through the moving endpoint; (c)
  `delta F/delta Q = W'(p)` identically. PASS iff all three simplify to 0.
- **A3 (energy identity, exact).** sympy: along a solution, `dE/dtau - (L2 V_max - L1 V_min)`
  is identically 0 for the 2-shell and 3-shell reduced models with arbitrary smooth
  `X_i(tau)`; PASS iff zero.
- **A4 (multiplier slot / phantom once, exact).** sympy: the coefficient of `W'(p)` in
  `X_tautau` is exactly +1 and the coefficient of `W` in `F` exactly +1; the doubled-W
  variant (coefficient 2 in either slot) must make A3's residual nonzero (that doubling is
  TW4). PASS iff the coefficients are +1 and the doubled variant breaks A3.
- **A5 (comoving vs Eulerian, measured).** On the frozen trajectories (R1 canonical, R2
  alt, single-stream and multi-stream merge-off), report `E0`, the drift of the comoving
  quadrature and the drift of the Eulerian grid quadrature, measured identically. PASS iff
  comoving drift <= 1e-4 (the frozen M2 gate) on both footings AND the improvement factor
  Eulerian/comoving >= 3.
- **A6 (S-cos explicit tau-dependence, exact + measured).** sympy: for a linear-in-X
  background force `A(tau) X` and a time-dependent eta, the exact source terms
  `-(1/2) Adot int dlambda X^2` and `(dF/deta) etadot` make the corrected energy
  stationary to 0 symbolically. Measured witness: a frozen-engine run with `muvar=True`
  (the record's own time-dependent eta, `eta0 (1 + 0.3 sin(0.5 tau/tau_c))`), energy with
  and without the eta-work term; PASS iff with-term drift <= 1e-4 and without-term drift is
  larger (reported).

## 5. Task 2 protocol (R-series) — the continuation regularized

- **R1 (conservation, exact).** Every merge must satisfy: charge residual
  `|sum c - 100| <= 1e-13`; momentum residual `|sum c V - P0| <= 1e-13` relative to
  `max(|P0|, 1)`; energy closure (scheme B) `|E_res + E_int - E0| <= 1e-12` relative on the
  merge events themselves, and the exact defect formula `(c_i^2 + 2 c_i c_{i+1})/X` verified
  symbolically (sympy zero). Scheme A: exact energy closure `<= 1e-12` and the shift printed.
  Rational witnesses: two shells `c = 1, 3`, `X = 2, 2`, `V = 1, -1` and a three-shell case,
  Fraction-exact.
- **R2 (chatter).** Same step cap (60,000), same dt rules, merge OFF vs merge ON at the
  default delta, per footing. PASS iff counting events fall by a factor >= 10 on both
  footings and are reported as absolute counts.
- **R3 (drift).** Comoving-quadrature drift with merging <= 1e-4 on both footings; the
  pre-first-merge segment (identical to the control by construction) and the post-merge
  segment are reported separately.
- **R4 (tau shift).** `tau*_merge` = the time of the FIRST merge event, per footing, with
  the convention stated (delta, scheme, greedy disjoint rule). PASS iff
  `|tau*_merge(delta_default) - tau*_frozen| <= 1.0` tau AND the ladder
  `tau*_merge(delta)` is linear in delta (least-squares R^2 >= 0.99) with intercept within
  0.5 tau of the frozen stop `134.4199` canonical / `154.9558` alt.
- **R5 (fold survives).** Two independent statements, both required: (a) the merge-OFF
  approach law is `J_min ~ (tau*-tau)^alpha` with alpha in [0.8, 1.2] and R^2 >= 0.99 over
  the last 200 steps with dt > 1e-7 (QW5's own window), i.e. the fold is a definite event
  with a finite closing rate; (b) the marginals `d tau*/d delta` predicted by R4's fit are
  consistent with `1/|dV|` at the contact (measured closing speed), i.e. merging at scale
  delta displaces the identification time by delta/v_close and nothing more. PASS iff both.
- **R6 (continuation).** Reaches `tau*_frozen + 1.0` with no breakdown, split residual at
  the frozen solver tolerance, second-variation `lambda_min > 1e-6` at the first
  post-merge state (quadrature order 7, Dirichlet ends). PASS iff all.

## 6. Task 3 protocol (S-series) — the stop rerun and the ledger

- **S1 (stop rerun).** Frozen parameters, both footings, conservative scheme at the
  default delta, scheme B, run to `tau*_frozen + 1.0` and to the step cap, whichever first.
  Report: the first-merge time (the scheme's tau*, convention stated), the frozen stop, the
  MS first crossing, the steps, the wall time, and whether the run continues.
  PASS iff no breakdown and `tau >= tau*_frozen + 1.0`.
- **S2 (signed-delivery ledger).** At `x_surface = x_ta`: outward and inward counting
  events with their charges, net delivered charge `Delta Q`, and the exact ledger residual
  `|Q(x_ta)^{n+1} - Q(x_ta)^n - sum_{crossings} (+/-) c_i| <= 1e-12` over every step.
  PASS iff the residual holds and the counts and net are reported per footing.
- **S3 (control: the device is reproduced).** Merge OFF must reproduce the published
  QW5_FORMATION_CONT multi-stream numbers: first crossing `156.4923` canonical /
  `180.4009` alt (|diff| <= 1e-3 tau), counting events `52179` / `51780` (equal), ledger
  `240` out / `0` in, net `-100.0`, residual `9.49e-15`, Eulerian-quadrature drift
  `1.512e-03`. PASS iff every one of those reproduces within the stated tolerance.
- **S4 (books).** Charge, momentum and internal-energy books closed on the merged run
  (residuals printed); the number of merges and the total `E_int` booked reported.

## 7. Words (fixed here; scope named; no other words used)

- **Task 1 — ENERGY (A-series).** **COVARIANT ENERGY DERIVED (scope: the record's reduced
  local action, THEORY.md; constant-eta sector exact; the S-cos explicit-tau source term
  derived, the device not re-run)** iff A1-A4 and A6 pass and A5 passes; **PARTIAL (which
  half)** iff A1-A4 pass but A5 or A6 fails; **OPEN (exact step)** iff A1-A4 do not all pass,
  with the failing exact step named.
  The word "covariant" is used as the dispatch uses it: derived from the action (a
  Hamiltonian statement), NOT a claim of general covariance. The derivation lives in the
  record's local Newtonian spherical reduction (THEORY.md scope), and the report says so.
- **Task 2 — REGULARIZED (R-series).** **continuation REGULARIZED (numbers: chatter ratio,
  comoving drift, tau shift, fold survival)** iff R1-R6 pass; **PARTIAL (which half)** iff
  R1-R3 pass and R4-R6 do not; **OPEN (exact step)** otherwise.
- **Task 3 — STOP (S-series).** **STOP RERUN (tau* = value under convention C; ledger
  residual r)** iff S1-S2 and S4 pass and S3 reproduces; otherwise the failing half is
  named.
- **Overall, the dispatch's frozen outcome** is assembled mechanically from the three
  above: **COVARIANT ENERGY DERIVED + continuation REGULARIZED (numbers)** iff all three
  parts carry their positive word; **PARTIAL (which half)** iff exactly one of Task 1 and
  Task 2 carries its positive word; **OPEN (exact step)** iff neither does.
- House words for individual checks, exactly: PASS / FAIL (thresholds above), and for
  claims PROVED (scope) / PROVED MODULO <named step> / OPEN (step) / REFUTED /
  NOT EVALUATED / STATEMENT FALSE. A twin that passes means the criteria were wrong and is
  reported in DEPARTURES.md.

## 8. Twins and controls (frozen list)

Each twin must FAIL on CONTENT (an assertion or a printed FAIL, never a crash); each
control must compile and pass.

- **TW1 (volume-form twin).** The comoving weight `X' dlambda` is replaced by `dlambda`
  (the Jacobian dropped). Must fail A1's substitution residual and A5's quadrature check.
- **TW2 (charge twin).** The merge keeps only the inner shell's charge (`c_new = c_i`).
  Must fail R1's charge book by exactly the dropped charge.
- **TW3 (momentum twin).** The merge sets `V_new = (V_i + V_{i+1})/2` (momentum-blind).
  Must fail R1's momentum book.
- **TW4 (phantom twin).** The coefficient of `W'(p)` in the shell force is set to 2.
  Must fail A4 and A5 (energy drift).
- **C1 (instrument control).** All unmutated instruments pass: A1-A4 symbolic zeros, the
  Fraction merge witnesses, the S-cos closed forms.
- **C2 (null control).** Merge OFF reproduces the published QW5 multi-stream run
  (S3 above) — trajectory, counting events, ledger, Eulerian drift.
- **C3 (anchor control).** `formation_core.py`, `qw4_formation.py` and QW4's
  `FROZEN_CRITERIA.md` sha256 unchanged before and after every section (A0), and the
  lane's own files unchanged after the run.

## 9. Hypothesis sets attached to every number

- Every dynamical number: benchmark mu = 198/Mpc (MKV1 CONDITIONAL), RGK1 node LMG = 10.75,
  ZG = 0.3, variant c through the record loader, frozen IC family E1, BC1/BC2 closures,
  velocity-Verlet with the frozen dt rules, N_lambda = 240, N_x = 481, no random draws.
- Every symbolic number: sympy 1.13.1 exact algebra over the rationals, the action and
  `W(p)` exactly as frozen in section 3a; the S-cos closed forms `lambda = u^3`,
  `MX = (4 pi/3) nbar0 X^3` from the read-only device source.
- Every merge number: the frozen trigger, rule and scheme of section 3b, greedy disjoint
  pairing, `delta_merge` as declared, `x_surface = x_ta` never straddled.
- Footings: canonical and alt computed and reported separately whenever a footing enters;
  never averaged, never pooled, never mixed.
- Environment: python 3.13.9, numpy 1.26.4, scipy 1.14.1, sympy 1.13.1, darwin; peak RSS
  per section printed.

## 10. Failure rules

1. A missed threshold is **FAIL**, printed with the measured value; never waived, never
   rounded up, never tuned.
2. A numerical breakdown, a solver failure or a wall cap is reported as measured
   (QH: a wall cap is a cap, not an admissibility loss).
3. If a frozen instrument definition turns out to be inapplicable, the frozen form and the
   substituted form are both printed in the capture and the deviation is declared in
   DEPARTURES.md; the frozen gate is reported FAIL where the frozen text does not hold.
4. No network, no fabricated numbers, no number without a rerunnable script. Scratch stays
   in `_scratch/` and is not committed.
5. No absolute repo paths inside committed outputs; a path fix-up is a separate
   no-number-changed commit.

## 11. Commit discipline

1. This file, alone, first.
2. The result commit on top when the run is complete: `REPORT.md`, `DEPARTURES.md`,
   `SOURCES.md`, the scripts, their `.out` captures, `QW5_FORMATION_ENERGY_results.json`,
   `twins/` and `twins/controls/`.
3. Pathspec commits only, from the repo root, by explicit file path; `git diff --cached
   --name-status` before every commit and foreign files unstaged
   (`git restore --staged <path>`, worktree untouched).
4. `.git/index.lock` held by a sibling: poll in a bounded loop, never delete a live lock.
5. Never rewrite history, never delete a file.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
