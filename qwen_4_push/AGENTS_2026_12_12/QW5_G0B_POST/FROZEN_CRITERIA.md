# QW5_G0B_POST — frozen criteria (post-crossing remeasure of G0b's signed delivery)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST`, wave 2026-12-12. Committed ALONE
first, before any script, number, Lean file or build output exists in this folder.
Read with `../AGENTS_2026_12_11/BRIEF.md` and `WAVE5.md`.

Lane question (codex `astra_63_push/WAVE4_CLOSE.md` item 1; `CLOSURE.md` step 5;
`CODEX_HINTS_2026_12_12.md`): **apply the QW5_FORMATION_CONT post-crossing
continuation (multi-stream, or the pressure channel at `c_s >= 131/133 m/s`) at the
2400-shell S-cos device, through the frozen moving-boundary accounting, and
remeasure G0b's signed delivery `D_3` per footing against 1.**

Read-only baseline (QW4_G0B_FLUX REPORT.md section 3, commit `cadf1c7f78`): at the
benchmark `log10 M_b = 10.75`, `z = 0.3`,
`D_3 = 0.08570` canonical / `0.07770` alt against the frozen target 1, with the
corrected-flux identity `I_corr / Delta Q = 0.9123-1.0068`. Those numbers are inputs
here, never re-derived by assertion; the frozen benchmark is recomputed from the
stored CSD1 JSONs as a control (C2b) before any continuation number is read.

## 1. Why the device cannot be run "exactly as frozen with a continuation" — and the faithful substitution

The device is `fable52_push/FLD1_fold_reach/fld1_shells.py` executed through the
text insertions of `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py`
(`run_csd1.sh`; `A = 11.3`, `z_i = 10`, `N = 2400`, scaled grid, law on). Both files
are committed and unchanged (last device commit 2026-11-10, before the CSD1 runs of
2026-11-14); the device **is** rerunnable exactly as frozen, and this lane proves it
with control C1 (the null arm reproduces the stored S-cos series).

It cannot carry the continuation *exactly as frozen*, and the reason is stated in
CSD1's own header:

1. **Label charge in the force.** Each shell is accelerated with its own Lagrangian
   enclosed charge `MX_i` (fixed per label), not with the enclosed charge at its
   position. CSD1: *"behind the fold FLD1's independent-shell equation is not exact
   (each shell keeps its Lagrangian enclosed charge)"*. The multi-stream continuation
   (QW5_FORMATION_CONT T2(i)) is the opposite statement: the acceleration is the
   position-only field `a(x) = -(1 + Q_tot(x))/x^2 + W'(p(x))`, with
   `Q_tot(x) = dlam * #{X_i <= x}` the sum over streams.
2. **Reflecting wall.** The fold is a wall at
   `r_w = max(FW sqrt(G m/a0), RS)`, `FW = 1.2`, with `m = max(MX_i - (4 pi/3) nbar r^3, 0)`,
   and a shell inside it is reflected with an energy-conservation velocity fix.
   CSD1: *"the central reflection is FLD1's device; the action gives no answer there
   (COL1)"*. A reflection is precisely the post-crossing device the continuation
   replaces.

So a continuation run inside the frozen device would be question-begging, and the
lane states it plainly: **the frozen device's post-crossing sector is not the
continuation.** Faithful substitution (frozen here, before any number):

- **S1 (enclosed charge).** Every occurrence of the label charge `MX_i` in the force
  and in the wall radius is replaced by the position-only enclosed charge
  `Q_tot(r) = sum_{j: r_j <= r} dM_j` (exact rank sum — the device's own counting
  convention, `csd_extra`'s `Q(R)`; the shell at `r` is included, an `O(dM)`
  convention that vanishes in the continuum and is tested as a sensitivity). At the
  initial state the IC map is monotone, so `Q_tot(r_i) = MX_i` exactly: both arms
  start bit-identical (control C3a).
- **S2 (wall).** `ARM = MSW`: the wall formula is kept but fed with `Q_tot(r)`.
  `ARM = MS` (the primary continuation arm): the reflection is **disabled** —
  crossing is an ordinary event, as in the QW5 multi-stream engine. Every other
  ingredient is unchanged: ICs (S-cos `A = 11.3`), background, ramped point baryon,
  KDK leapfrog, adaptive `dt` rules, 0.02 Gyr output cadence, `N = 2400`, columns.
- **S3 (pressure).** `ARM = P`: the frozen force plus the QW5 two-cell symmetric
  pressure acceleration `a_p,i = -(2 c_s2/Dx)(rho_i - rho_{i-1})/(rho_i + rho_{i-1})`
  (`p = c_s2 rho`, vacuum free-surface condition, inner surface inward / outer
  surface outward), `c_s2` in `(km/s)^2`, obtained from QW5's critical value through
  `c_s^2 = c_s2_crit * a0 r_M` with `a0 r_M = 2.6434e10` canonical / `2.9064e10` alt
  `m^2 s^-2` (`c_s = 131 / 133 m/s`), run at 1x and 10x. Switched on live at
  `t_on = 0.8 t_first`, where `t_first` is the run's own first label inversion, so
  the pre-`t_on` trajectory is the frozen one by construction (QW5's `tau_on`
  convention).
- **Stop conditions** (any arm): non-finite state; `r_min < 1e-3` kpc;
  wall cap 2700 s; step cap `4e6`. A termination is printed with its condition and
  time, never silently.

## 2. The accounting surface (frozen)

The record's moving boundary is CSD1's third-crossing radius
`R_3(t)` = max radius among shells with `>= 3` wall hits. **The continuation has no
third caustic of its own** (in `MS` there are no wall hits), so this lane does not
invent one: the surface is **read-only from the stored frozen run of the same
footing and mass** (`R_3(t)` linearly interpolated to the arm's output times), and
the measurement is *"the record's own boundary, the continued flow"*. A
continuation-derived surface (fold-tracking zero of `min_lambda J`, QW5's named open
step) is NOT used here and is named as the remaining step.

- `Q(t) = Q_tot(R_3(t))` in the arm (rank sum, `csd_extra`'s own `Q(R)` convention,
  charge strictly inside `R_3`);
- `C_law(R_3) = mph(R_3)` with the device's own
  `mph(R) = R^2 (law_g(G M_b R/(R^2+eps^2)^{3/2}, a0) - G M_b R/(R^2+eps^2)^{3/2})/G`;
- `D_3(t) = Q(t)/C_law(R_3(t))`, target `D_3 = 1`.
- Benchmark: the same bilinear ledger as QW4's `bench()` — `log M_b` interpolation
  over the three S-cos cells 9 / 10.45 / 11.5, `z` interpolation between the `z = 0`
  and `z = 2.2` cells, target `log10 M_b = 10.75`, `z = 0.3`. A **direct** run at
  `log10 M_b = 10.75` read at `argmin|z - 0.3|` is reported beside it as an
  independent check of the interpolation and never substitutes for the frozen
  comparison. Footings are never pooled.
- Local ledger at the surface: `Delta Q = Q(t1) - Q(t0)` against
  `I = Int 4 pi R_3^2 N_out (Rdot_3 - v_out) dt` with the **corrected** sign;
  `N_out`, `v_out` from the arm's own `w = 0.05` band (CSD1's convention,
  `w = 0.10/0.20` as sensitivity); `Rdot_3` from CSD1's `+-0.25 Gyr` local linear
  fit of the stored `R_3` series (the surface is prescribed, so its `Rdot` is the
  frozen one); the segment runs from the first to the last output where `R_3 > 0`,
  `C_law > 0` and `Rdot_3` is finite, on both arms. The slipped sign
  (`Rdot_3 + v_out`) is the frozen twin T1 and is never used as a reading.
- Exact count ledger: `Delta Q = dM (n_in - n_out)` with `n_out/n_in` counted from
  the arm's shell positions against `R_3(t)` between outputs; residual printed.

## 3. Checks and thresholds (fixed here)

Every check prints `[name] measured: <value> threshold: <rule> PASS/FAIL` with the
measured value and the rule on separate lines.

- **P1 — the harness is the device (control, required first).** Null arm (`ARM=0`,
  substitutions off) against the six stored S-cos JSONs: max relative deviation over
  all 72 columns of every row `<= 1e-6`. PASS iff so; if it fails the lane is OPEN
  and no continuation number is read.
- **P2 — identity on the frozen arm.** `I_corr/Delta Q in [0.75, 1.25]` for both
  footings at `log10 M_b = 10.45` (the lane's own harness); slipped sign
  `I_old/Delta Q <= 0.65`. PASS iff both.
- **P3 — identity on the continuation arm (the frozen question of the record).**
  Same thresholds, both footings, at `log10 M_b = 10.45` and at the benchmark cell
  (`10.75` direct). PASS iff the corrected ratio is in `[0.75, 1.25]` on both
  footings and the slipped sign is `<= 0.65` on both.
- **P4 — frozen target.** `D_3(bench) >= 1` on **each** footing separately. PASS iff
  both. A FAIL is a deliverable.
- **P5 — charitable target.** `D_3(bench) >= 1 - X/(C_law/M_b)`, `X = 5.41`, each
  footing separately. PASS iff both. (Not the frozen target; printed because it is
  the most generous reading.)
- **P6 — donor debit.** For the graded cells: `gain = Q`, `debit = Q` (the same
  charge leaving the donor region), residual `= (gain-debit)/gain`;
  `Q_req = C_law - X M_b <= P_patch = 59.5 M_b`. PASS iff `|residual| <= 1e-12` and
  both availability inequalities hold in every cell. Accounting only.
- **P7 — conservation.** (a) label charge: `sum dM` constant along every run
  (residual `<= 1e-12` relative); (b) the exact count ledger residual
  `Delta Q - dM (n_in - n_out)` equals 0 to `<= 1e-12` relative; (c) the surface
  identity of P3. PASS iff all three.
- **P8 — MOVED / UNCHANGED (the lane's outcome statistic).**
  `delta = |D_3^cont(bench) - D_3^frozen(bench)| / D_3^frozen(bench)`, computed on
  each footing separately. **MOVED** iff `delta >= 0.05` on at least one footing;
  **UNCHANGED** iff `delta < 0.05` on both. The 5% band is the resolution of the
  benchmark construction (the bilinear cell spacing; the direct-10.75 cross-check
  quantifies it).
- **P9 — energy book (QW4 K8 carried).** `E_rest = Q c^2` moved and debited
  (residual `<= 1e-12`); `Q_req <= M_pass = 59.5 M_b`; `Phi_3/c^2` read from
  R6CONV's committed column. PASS iff both. Bookkeeping only.

Twins (each must FAIL on content; exit 1 with the catching numbers):

- **T1 — slipped flux sign.** The identity recomputed with `Rdot_3 + v_out` must give
  `I_old/Delta Q <= 0.65` and lie outside `[0.75, 1.25]` on both footings.
- **T2 — phantom not counted once.** Debit `2Q` must leave residual `-1.000000` and
  debit `0` must leave `+1.000000`, each to `<= 1e-9` relative, and P6 must reject
  both.
- **T3 — label force masquerading as multi-stream.** The `MS` acceleration must be
  invariant under a permutation of the shell labels at fixed positions (`<= 1e-12`
  relative); the frozen label force must change under the same permutation by a
  non-zero amount (`>= 1e-6` relative). The twin is the label arm; it must be
  rejected.

Controls (must COMPILE/pass, exit 0):

- **C1 — null-arm reproduction** of the six stored S-cos runs (P1).
- **C2 — reader controls.** (a) the frozen benchmark recomputed from the stored
  JSONs with QW4's `bench()` reproduces `0.08570` canonical and `0.07770` alt at the
  printed five digits; (b) `v = 0` reduces the identity to
  `dQ/dt = 4 pi R^2 N Rdot` (`<= 1e-10` on the synthetic witness); (c) a comoving
  boundary with `S = 0` gives `dQ/dt = 0` (`<= 1e-10`).
- **C3 — substitution identities.** (a) both arms agree bit-for-bit at the initial
  state (`<= 1e-12` relative); (b) the `MS` force is permutation-invariant (T3's
  control side); (c) `MSW` with `Q_tot -> MX` and the wall restored reproduces the
  null arm (`<= 1e-12`), i.e. the harness reduces to the frozen device when every
  substitution is off.

## 4. Verdict rule (frozen words)

- **MOVED (numbers; PASS or FAIL)** iff P8 gives MOVED on at least one footing **and**
  P1, P2, P3, P7 pass. The word is printed with `D_3` per footing, the target word
  **PASS** iff P4 passes on both footings (`FAIL` otherwise; P5 printed beside), and
  the transport-identity word from P2/P3.
- **UNCHANGED (numbers)** iff P8 gives UNCHANGED on both footings and P1, P2, P3, P7
  pass. `D_3` per footing printed against 1; the target word is **FAIL** unless
  P4 passes (it cannot, the frozen `D_3 < 1` and unchanged).
- **OPEN (exact step)** iff P1 fails, or P2/P3 fail (identity not verified), or P7
  fails, or a continuation run terminates before `z = 0` (the termination condition
  and time printed), or a required cell is missing. The named step is printed; no
  MOVED/UNCHANGED word and no transport claim is made.
- The lane never writes a gate word, never adopts the continuation, and never regrades
  G0b. A continuation that moves `D_3` but not to the target is MOVED + FAIL, and that
  is a complete, honest result. A fit to 5.41 licenses nothing here.

## 5. Doors closed (carried; not reopened)

- QW4_G0B_FLUX: NO-GO RETAINED; corrected sign verified; the failure is the
  integrated flux magnitude; the donor and energy books pass.
- QW5_FORMATION_CONT: T1 fold caustic characterized MODULO C4/C5; T2(i) multi-stream
  continuation EXISTS MODULO the energy gate; T2(ii) pressure continuation EXISTS for
  `c_s2 >= 6.494e-7` canonical / `6.043e-7` alt; A-slot pressure family scoped NO-GO;
  C6 diagnosed (frozen FD under-resolved, BVP well posed); `tau*` is
  convention-dependent, not a physical time.
- CSD1/FLD1/COL1: the S-cos histories, the tuned `A = 11.3`, the device's caveats
  (label charge behind the fold; central reflection not from the action). The record's
  S-cos grid is 9 / 10.45 / 11.5 only; the benchmark is interpolation.
- `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`: 5.41 free; changing rules 5 or 6
  is a new candidate and out of scope.

## 6. Deliverables and commit discipline

FROZEN_CRITERIA.md (this file, alone first); REPORT.md; `DEPARTURES.md`;
`SOURCES.md`; the harness + driver scripts, their `.out` captures and
`QW5_G0B_POST_results.json`; `twins/` and `twins/controls/`. Pathspec commits only;
`_scratch/` untracked; no absolute repo paths in committed outputs; every file ends
with the termination line.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
