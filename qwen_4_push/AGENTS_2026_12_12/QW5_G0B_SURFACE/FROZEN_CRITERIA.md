# QW5_G0B_SURFACE — frozen criteria (continuation-derived fold surface, D_3 remeasured)

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_SURFACE`, wave 2026-12-12. Committed ALONE
first, before any script, number, run output or JSON exists in this folder. Read with
`../AGENTS_2026_12_11/BRIEF.md`, `../AGENTS_2026_12_12/WAVE5.md` and
`../AGENTS_2026_12_12/WAVE5_STATUS.md`.

Lane question (QW5_G0B_POST REPORT.md section 9, open step 1; QW5_FORMATION_CONT
REPORT.md section 7, open step 1): **replace the record's reflection-based accounting
surface `R_3` (CSD1's third wall-hit counter) with a surface the continuation itself
defines — the fold-tracking zero of `min_lambda J` along the flow — and remeasure G0b's
signed delivery `D_3` per footing against 1.**

Read-only baseline (QW4_G0B_FLUX REPORT.md section 3, commit `cadf1c7f78`): at the
benchmark `log10 M_b = 10.75`, `z = 0.3`, `D_3 = 0.08570` canonical / `0.07770` alt
against the frozen target 1. QW5_G0B_POST (result commit `1e7deab602`) measured the same
delivery at the record's `R_3` for the continuation arms: MSW `0.08470` / `0.07849`, P
`0.08591` / `0.07801`, P10 `0.08655` / `0.07833`, and the pure wall-off multi-stream arm
`MS` delivered `0.00546` / `0.00833` canonical and `0.00495` / `0.00754` alt at
`log M_b` 10.45 / 11.5, `z = 0`. Those numbers are inputs and controls here, never
re-derived by assertion.

## 1. The device and the continuation arm

The device is `fable52_push/FLD1_fold_reach/fld1_shells.py` at `0d9227c7d5` executed with
CSD1's own text insertions (`closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/
csd1_shells.py` at `c7b3195af1`): `A = 11.3`, `z_i = 10`, `N = 2400`, scaled grid,
`mode = hubble`, `law = on`, `EPS = 1 kpc`, `FW = 1.2`, KDK leapfrog with the device's
adaptive `dt`, 0.02 Gyr output cadence. The null arm (`ARM = 0`) must reproduce the six
stored S-cos runs bit-for-bit (P1).

The continuation arm is QW5_G0B_POST's `MS` (`ARM = 1`), the device-scale realization of
QW5_FORMATION_CONT T2(i) exactly as frozen there: **S1** — every occurrence of the label
charge `MX_i` in the force and in the wall radius is replaced by the position-only
enclosed charge `Q_tot(r)` (exact rank sum); **S2** — the reflection is disabled and a
shell at `r < 0` is mirrored to `-r` with `v -> -v` (the device's own central passage;
crossing is an ordinary event). Nothing else changes: same ICs, background, ramped point
baryon, integrator, `dt` rules, stop thresholds (`r_min < 1e-3` kpc, wall cap 2700 s,
step cap `4e6`). Only `MS` and the null arm `B` are run; the wall-kept and pressure arms
are QW5_G0B_POST's and are not re-run.

Why this is the faithful continuation: CSD1's own header states that behind the fold the
independent-shell equation is not exact (each shell keeps its Lagrangian charge) and the
central reflection is the device; S1/S2 are the two statements the action makes instead
(QW5_FORMATION_CONT T2(i), carried by QW5_G0B_POST DEPARTURES D1-D3). The lane inherits
that substitution; it changes nothing about it.

## 2. The continuation-derived surface (frozen definition)

At every output time `t_k`, with shell positions `r_i(t_k)` and the fixed label grid
`X_i` (initial Lagrangian radii):

1. **Label-map Jacobian.** `J_i = (r_{i+1} - r_i) / (X_{i+1} - X_i)`, `i = 0..N-2`. The
   piecewise-linear interpolant `r(lambda)` through the shells has this derivative; it is
   the device's exact Lagrangian map, no smoothing applied.
2. **Fold point.** A label `i` (`1 <= i <= N-2`) with `J_{i-1} * J_i < 0`. Its radius is
   `R_i = r_i` — the turning shell of the map, where the continuum interpolant has
   `dr/dlambda = 0`. `R_i` is exact for the piecewise map and convention-free (no
   interpolation of `J` between cells).
3. **Turned-around material.** `r <= R_ta(t_k)`, where `R_ta` is FLD1's own output
   column: the maximum radius among shells with `v <= 0`. The unbound Hubble flow
   outside `R_ta` carries label-map folds of its own (hundreds by `z = 0`) that are not
   caustics of the collapsed object; the delivery question is about the turned-around
   material, and the cut is part of the definition, not a selection of a favourable
   answer.
4. **The fold-tracking surface.** `R_fold(t_k) = max { R_i : R_i <= R_ta(t_k), R_i > 0 }`,
   the outermost fold point of the turned-around material; `R_fold = 0` (undefined) if
   the set is empty.
5. **The formation zero (the zero of `min_lambda J`).** `t_f` is the first time the
   minimum of `J` over all labels crosses zero downward. It is bracketed between two
   consecutive integrator steps and located by linear interpolation in `t` of `min J`;
   the contact cell `c_f = argmin J` and the common shell position at the zero are
   recorded. This is the QW5 fold measure (`J_min = dX/dlambda -> 0`, QW5_FORMATION_CONT
   section 1) applied at the frozen device scale.

**Existence.** (i) At the IC the S-cos map is monotone: `r_i = X_i (1 - delta_i/3)/11`
with `delta_i` monotone in `X_i`, so `J_i > 0` for all `i` (verified numerically before
the run is graded). `min J(t)` is continuous along the integrator away from the
measure-zero rank-charge jumps of S1; a negative `min J` is measured after `t_f`; hence a
zero of `min J` exists between the bracketing steps (IVT). The bracket and both endpoint
values are printed. (ii) At every output from the first post-formation output through
the benchmark output, the set of fold points inside `R_ta` is non-empty — measured, not
proved; P2 requires it and a failure is reported, never repaired.

**Uniqueness.** `R_fold` is the maximum over a finite set and is unique unless two fold
points have exactly equal radius (generic: no). The multiplicity `n_fold(R_ta)` is
recorded at every output. When it exceeds 1, `R_fold` is the outermost fold point and the
innermost one is also measured as sensitivity S-a; the multiplicity is printed beside
every surface number. The formation zero is scoped: the argmin cell at the bracket is
recorded and must be a single cell (P2a); a tie is reported as a scoped non-uniqueness.

**Sensitivity surfaces (same flow, same accounting; reported beside, never substituted):**
S-a the innermost fold point inside `R_ta`; S-b the outermost fold point with no `R_ta`
cut; S-c the record's `R_3(t)` (QW5_G0B_POST's prescribed surface, read-only); S-d the
device's fixed-radius reads 10 / 30 / 100 / 300 kpc; S-e `R_eq`, the equal-charge radius
where `D = 1` by construction (CSD1's own column) — printed to locate where the target
sits, not as a delivery surface.

## 3. Accounting at the derived surface

- `Q(t) = sum dM_i over shells with r_i <= R_fold(t)` (the device's rank sum; the shells
  *at* the caustic are included — a fold point is a shell on the surface, and the
  strict-inside convention would return zero by construction). The convention is fixed
  here and the strict variant is printed as sensitivity.
- `C_law(R) = mph(R) = R^2 (law_g(G M_b R/(R^2+EPS^2)^{3/2}, a0) - G M_b R/(R^2+EPS^2)^{3/2}) / G`
  with the device's own `law_g` and `EPS = 1 kpc` (csd1_shells.py's `mph`, unchanged).
- `D_3 = Q(R_fold)/C_law(R_fold)`, target 1.
- **Benchmark: a direct run at `log10 M_b = 10.75`.** The derived surface needs no stored
  record surface, so the benchmark is measured directly at the output whose `z` is
  closest to `0.3` (not interpolated), on each footing separately. The frozen
  `D_3 = 0.08570/0.07770` is compared against, and QW5_G0B_POST's withdrawn direct-10.75
  cell (its D5) is thereby supplied for the derived surface only.
- **Record comparison.** At `log10 M_b = 10.45` and `11.5` (where CSD1 has stored `R_3(t)`
  for the same footing), the same run is accounted at `R_fold(t)` and at `R_3(t)` at
  `z = 0.3`; `R_fold/R_3`, the radii, and both `D` values are printed.
- **Local ledger.** Segment: the first output with `R_fold > 0` and `C_law > 0` to the
  benchmark output. `Delta Q = Q(t1) - Q(t0)`; the exact count ledger
  `Delta Q = q_in - q_out` counts, between consecutive outputs, the shells whose side
  (`r <= R_fold`) changes; residual printed. The signed flux integral
  `I = Int 4 pi R^2 N_out (Rdot - v_out KMS) dt` uses the `w = 0.05` band (0.10/0.20 as
  sensitivity), `KMS = 1.022712165` (kpc/Gyr per km/s), and `Rdot` from a local linear
  fit of `R_fold(t)` over `+-0.25 Gyr` (CSD1's estimator); the slipped sign
  (`Rdot + v_out`) is the twin, never a reading. `I/Delta Q in [0.75, 1.25]` is the
  identity's PASS. **At a fold caustic the band premise fails by definition** (the
  surface is not material; the band can be empty or carry passing streams), so the
  identity is reported with its own word and the exact count ledger carries the
  conservation word; the failure is a finding, not a waiver (section 6).
- **Donor and energy books (QW4 K7/K8 carried).** `gain = Q(R_fold) = debit`,
  `Q_req = C_law - X M_b`, `X = 5.41`, `P_patch = 59.5 M_b`, `Phi_3/c^2` from R6CONV's
  committed column at 10.75; accounting only.

## 4. Checks and thresholds (fixed here)

Every check prints `[name] measured: <value>` / `threshold: <rule>` / `PASS|FAIL`.

- **P1 — the harness is the device.** Null arm against the six stored S-cos JSONs: max
  relative deviation over all 72 columns and every row `<= 1e-6`; bit-identical required
  in fact (0.000 expected). FAIL ⇒ lane OPEN, no surface number read.
- **P1b — the arm is QW5_G0B_POST's MS.** The `MS` runs at 10.45 / 11.5 reproduce the
  committed QW5_G0B_POST numbers: `Dext(z=0) = 0.00546 / 0.00833` canonical and
  `0.00495 / 0.00754` alt, and the `log M_b = 9` termination (stop condition
  `NONFINITE_OR_RMIN`, 468 / 471 steps) — relative deviation `<= 1e-6` on `Dext`, exact
  step count `+-1`. FAIL ⇒ lane OPEN.
- **P2 — the surface exists.** (a) a downward zero of `min J` is bracketed in each graded
  run and the argmin cell is unique at the bracket; (b) at every output from the first
  post-formation output to the benchmark output a fold point exists inside `R_ta`;
  (c) at the benchmark output `R_fold > 0` and `Q(R_fold) > 0`. PASS iff all three, per
  footing and mass.
- **P3 — the benchmark completes.** Each graded run reaches `z <= 0.05` with no stop and
  the output closest to `z = 0.3` exists. PASS iff both footings.
- **P4 — frozen target.** `D_3(bench) >= 1` on each footing separately. PASS iff both.
- **P5 — charitable target.** `D_3(bench) >= 1 - X/(C_law/M_b)` on each footing
  separately (printed beside; not the frozen target).
- **P6 — donor debit.** `Q_req <= P_patch` and `gain = debit` (residual `<= 1e-12`) in
  every graded cell.
- **P7 — conservation.** (a) label charge `sum dM` constant (`<= 1e-12` relative);
  (b) the exact count-ledger residual `<= 1e-12`; (c) `Q <= q_total` in every output.
  PASS iff all three.
- **P8 — the surface comparison.** At 10.45 / 11.5 (`z = 0.3`): `R_fold` vs the stored
  `R_3`, the ratio, and `D(R_fold)` vs `D(R_3)`, both footings, all printed. No threshold;
  this is the comparison the lane exists for.
- **P9 — energy book (QW4 K8).** `E_rest = Q c^2` moved and debited (residual
  `<= 1e-12`); `Q_req <= M_pass = 59.5 M_b`; `Phi_3/c^2` read from R6CONV. PASS iff both.
- **P10 — transport identity at the derived surface.** Corrected ratio `in [0.75, 1.25]`
  and slipped `<= 0.65`, per footing, on the ledger segment. Its own word
  (HOLDS / FAILS / NOT EVALUABLE), printed; a FAIL is a finding (section 6).

Twins (each must FAIL on content; exit 1 with the catching numbers):

- **T1 — record-surface masquerade.** Recompute `D` at the stored `R_3(t)` and present it
  as the derived surface; the surface gate must catch it: `|R_fold - R_3|/R_3 >= 0.05` at
  10.45 and 11.5 and the two `D` values differ by `>= 1%` (measured numbers printed).
  If the gate cannot distinguish the surfaces the twin passes and the criteria are wrong.
- **T2 — phantom not counted once.** Debit `2Q` leaves `-1.000000` and debit `0` leaves
  `+1.000000`, each `<= 1e-9` relative.
- **T3 — label force masquerading as multi-stream.** The `MS` acceleration is invariant
  under a permutation of the shell labels at fixed positions (`<= 1e-12` relative); the
  frozen label force changes under the same permutation (`>= 1e-6`). The label twin is
  rejected.
- **T4 — fold detector with a flipped sign.** A tracker that treats maxima as fold points
  must fail the analytic control C2 (wrong `R_fold(t)` and wrong formation time).

Controls (must compile/pass, exit 0):

- **C1 — null-arm reproduction** (P1).
- **C1b — MS-arm reproduction** (P1b).
- **C2 — analytic fold tracker.** A synthetic map `r(lambda,t) = lambda + A(t) lambda^2`,
  `A(t) = -t/(2 lambda_0)` over `lambda in [0.2 lambda_0, 1.8 lambda_0]` has the
  formation time `t = 1` and the analytic fold trajectory `R_f(t) = lambda_0/(2t)`,
  `t >= 1`. The lane's tracker (same code path as the device) must recover both to
  `<= 1e-6` relative; the flipped-sign twin must miss by `>= 0.1`.
- **C3 — identity reductions.** `v = 0` reduces to `dQ/dt = 4 pi R^2 N Rdot` and a
  comoving boundary (`v = Rdot`, `S = 0`) gives `dQ/dt = 0`, each `<= 1e-10` on the
  smooth synthetic witness (QW5_G0B_POST's C2a/C2c, re-run).
- **C4 — reader control.** The frozen benchmark recomputed from the stored CSD1 JSONs
  reproduces `0.08570` canonical / `0.07770` alt at five digits (`<= 1e-4`).

## 5. Verdict rule (frozen words)

- **SURFACE DERIVED + D_3 REMEASURED (numbers; PASS|FAIL)** iff P1, P1b, P2, P3, P7 and
  C1/C1b/C2/C4 pass. The word after the semicolon is the target word: **PASS** iff P4
  passes on both footings, **FAIL** otherwise. The REPORT prints `D_3` per footing
  against 1, the charitable value, the surface radii, the ledger, and the identity's own
  word. A derived surface that delivers less than the record's is a complete, honest
  result; so is one that delivers more.
- **OPEN (exact step)** iff P1/P1b fails, or P2 fails (no fold / no unique bracket / no
  non-degenerate surface), or P3 fails (a graded run stops before `z = 0.05`), or P7
  fails. The exact failing condition and the step are printed.
- **NO-GO (named family)** iff the fold-point family is empty by proof over a named
  family of device-scale continuations (not the case for the declared `MS` family unless
  P2 says so, and then P2's OPEN is the word, not a no-go).
- The lane never writes a gate word, never adopts the continuation, never regrades G0b.

## 6. Why P10 does not gate the surface word (stated before the fact)

The transport identity of QW4 is a smooth-field statement: `N(R)` and `v(R)` are the
density and radial velocity at the surface. A fold caustic is by definition a locus where
the label map is critical and the density is a sum of delta functions; the `w = 0.05`
band is not a realization of `N(R)` there, and at the collapsed core it can be empty or
carry streams that do not cross the surface. The identity's exact discrete content — the
count ledger — is measured and gated (P7). P10 is therefore reported with its own word,
and a FAIL there is a finding about the band estimator at a caustic, printed prominently,
not a reason to suppress the surface result. This rule is frozen before any number and
is not a waiver of QW4: the identity at the record's `R_3` remains QW4's and
QW5_G0B_POST's (0.935-1.002 in the completing arms).

## 7. Deliverables and commit discipline

`FROZEN_CRITERIA.md` (this file, alone first); `REPORT.md`; `DEPARTURES.md`;
`SOURCES.md`; the engine, analysis, twin and control scripts with their `.out` captures
and `QW5_G0B_SURFACE_results.json`; `twins/` and `twins/controls/`. `_scratch/` holds the
run JSONs and is untracked. Pathspec commits only; `git diff --cached --name-status`
before every commit; no absolute repo paths in committed outputs; every committed file
ends with the termination line. Footings never pooled. No network.

## 8. Doors closed (carried; not reopened)

- QW4_G0B_FLUX: NO-GO RETAINED; corrected sign verified; failure is the integrated flux
  magnitude; donor and energy books pass; best cell `0.12076` canonical / `0.10930` alt.
- QW5_G0B_POST: the device reproduces bit-for-bit; the continuation moves `D_3` by
  `<= 1.168 %` at the record's surface; the target FAILs 11.5-12.8x short; the wall-off
  arm terminates at `log M_b = 9`; the band identity holds 0.935-1.002 where the arms
  complete. This lane supplies the surface named there and never re-reads those numbers.
- QW5_FORMATION_CONT: fold caustic at the inner material edge (`J_min -> 0`, pair (0,1));
  `tau*` convention-dependent; multi-stream continuation EXISTS modulo the energy gate;
  pressure at `c_s >= 131/133 m/s`; the A-slot pressure family is a scoped NO-GO.
- CSD1/FLD1/COL1: the S-cos histories, `A = 11.3`, the device caveats (label charge
  behind the fold; central reflection not from the action); the record's S-cos grid is
  9 / 10.45 / 11.5 only.
- `CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`: 5.41 free; changing rules 5 or 6 is a
  new candidate and out of scope.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
