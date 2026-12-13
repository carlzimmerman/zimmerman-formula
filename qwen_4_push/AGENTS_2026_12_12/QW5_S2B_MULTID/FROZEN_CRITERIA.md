# QW5_S2B_MULTID — FROZEN CRITERIA (frozen before any Lean, script, number or build output)

Lane: QW5_S2B_MULTID, folder `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_MULTID/`.
Commit discipline: this file is committed ALONE, before any Lean module, script, number or
build output exists in this folder. Everything after it is the result commit.

## The frozen question

The record's S2b existence theory was proved on the **interval class only**: the admissible
space is `H = UniformSpace.Completion(GraphSpace)` of `C_c^inf((a,b))` under the graph norm
(QW5_S2B_BUILD), and `WeakSeqCompact` + `ExistsUniqueMin` are closed on `(a,b)`
(QW5_S2B_CLOSE / QW5_WSEQ). WAVE5_STATUS names the remaining S2b hole as "S2b's ball/cube
multi-D floor (the interval class is CLOSED outright)".

FROZEN QUESTION. Replace the interval `(a,b)` by a bounded domain `Omega` in `R^d`, defining the
graph-norm completion of `C_c^inf(Omega)` against the measure `volume.restrict Omega`, and ask:

  Q1. Do the five frozen statements of the S2b floor (MidpointGap, StrictConvexQ, WLSC,
      PoincareTest, ExistsUniqueMin) and `WeakSeqCompact` port from `(a,b)` to `Omega`, for the
      ball and the cube, in `d = 1, 2, 3`?
  Q2. For which dimension classes `(d, Omega)` does `ExistsUniqueMin` actually CLOSE?
  Q3. Is `L^2(volume.restrict Omega)` separable in the pinned Mathlib, or is an instance missing?

The formalisation is carried over a **general finite-dimensional real inner product space `E`**
(`Omega : Set E`), of which `R` (d = 1) and `EuclideanSpace R (Fin d)` (d = 2, 3) are instances;
`d` in the scope table is `finrank R E`. This is stronger than, and implies, the ball/cube
statements: `PoincareTest`/`ExistsUniqueMin` are stated for an arbitrary measurable `Omega` with
finite volume, and the ball and the cube are such sets.

## What is frozen (the exact statements, fixed here, not to be altered afterwards)

Let `E` be a finite-dimensional real inner product space with `[MeasurableSpace E] [BorelSpace E]`
and `volume` its Haar measure; let `Omega : Set E` be measurable; `muOmega := volume.restrict Omega`.
`SmoothCC Omega = {u : E -> R // ContDiff R inf u and HasCompactSupport u and tsupport u ⊆ Omega}`,
`graphFun u = (u, gradient u)` in `WithLp 2 (L^2(muOmega;R) x L^2(muOmega;E))`,
`GraphSpace = span (range graphFun)` (proved equal to the range itself),
`H = UniformSpace.Completion GraphSpace`, `emb : H ->L Ambient` the isometric extension,
`incl`/`grad` the two `L^2` components.

F1  `emb_isometry`         : `||emb x|| = ||x||` for every `x : H`.
F1b `norm_sq_decomp`       : `||x||^2 = ||incl x||^2 + ||grad x||^2`.
F2  `dense_range_graphFun` : `C_c^inf(Omega)` is dense in `H`, and the two universal properties hold.
F3  `has_weak_deriv`       : every `x : H` has a weak derivative: for every test `phi` and every
                             direction `v : E`,
                             `integral (incl x) * (fderiv phi . v) + integral (grad x . v) * phi = 0`.
F4a `Qfun_le`, `Qfun_nonneg`, `Qfun_coercive` : energy bounds with the exact offset
                             `2 * K.c * (muOmega.real univ)`.
F4c `midpointGap`          : frozen `MidpointGap K Omega`,
                             `(K.c/K.a0^2) * phidens K (x-y) <= (Qfun K x + Qfun K y)/2 - Qfun K (midpoint)`.
F4d `strictConvexQ`        : frozen `StrictConvexQ K Omega`.
F4e `wlsc`                 : frozen `WLSC K Omega`, weak convergence stated by the duality pairing.
F5  `poincareTest`         : frozen `PoincareTest`, `integral u^2 <= C * integral ||gradient u||^2`
                             for test `u`, with `C` an explicit real constant (no hypothesis on `u`
                             beyond membership in `SmoothCC Omega`).
F6  `existsUniqueMin`      : frozen `ExistsUniqueMin K Omega ell`.
W   `weakSeqCompact`       : sequential Banach-Alaoglu on `H` for every `Omega`.
S   separability           : `TopologicalSpace.SeparableSpace (Lp R 2 muOmega)` and
                             `TopologicalSpace.SeparableSpace (Lp E 2 muOmega)`, and `SeparableSpace (H)`.

## Frozen thresholds (mechanical; nothing is tuned)

T1  Zero `sorry`/`admit`; no `axiom`, no `native_decide`, no `implemented_by`, no `unsafe` in any
    lane module (source scan, code lines only).
T2  Every `#print axioms` set over every theorem under the lane namespace is exactly
    `[propext, Classical.choice, Quot.sound]`; non-standard count printed and must be 0.
T3  Build from source into an EMPTY folder OUTSIDE the repository, one `lean` process at a time,
    with the record's `lake/build` folder taken off `LEAN_PATH`; every imported record module
    rebuilt from source; SHA-256 anchors of every imported source printed before = after.
T4  Twins: every twin file must FAIL to compile on content (non-zero exit and an error inside the
    twin file); every control (the twin with its mutation undone) must COMPILE. Counts printed.
T5  Peak child resident memory reported. Run ends with `QW5_S2B_MULTID BUILD OK` only if all hold.
T6  No absolute repository path in any committed output; `_scratch` untracked and not committed.

## Frozen words (the only verdicts this lane may return)

V1  `S2B MULTI-D CLOSED (scope: d = <list>; Omega = ball, cube, and every measurable set of finite
    volume)` — iff `ExistsUniqueMin` is proved for every `K`, every such `Omega`, and every such
    `d`, with T1-T6 holding.
V2  `PROVED MODULO one named gap (exact)` — iff exactly ONE named `def ... : Prop` remains between
    the proved machinery and `ExistsUniqueMin`, its Lean text is printed in REPORT.md, it is a
    `def` and never an axiom, and every other statement of F1-F6/W is proved.
V3  `OPEN (step)` — otherwise, with the failing step named.
A negative result is a deliverable. Claiming closure for a scope not established is the one fatal
error. Per-dimension words are reported separately in the scope table; the headline word is the
weakest word consistent with the scope table.

## Failure rules (first kill)

K1  If any lane module uses `sorry`/`admit`/an axiom, the run is FAILED at T1 and no word above
    `OPEN` may be claimed.
K2  If a twin COMPILES, the criteria are wrong: the twin, its mutation and the departure are
    printed in DEPARTURES.md and the affected claim is downgraded to `OPEN (step)`.
K3  If a named gap proves to be FALSE (a counterexample is produced), the word is
    `STATEMENT FALSE` for that statement, not `PROVED MODULO`.
K4  If `L^2(volume.restrict Omega)` is NOT separable in the pinned Mathlib and no instance can be
    constructed from pinned facts, `WeakSeqCompact` is `OPEN (step)` and V1 is unavailable; the
    missing instance is named exactly.

## House style (standing)

kappa = 1/2, the share 5.41 and L* are FITTED, never derived. Footings never pooled
(canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2). Every number printed with its
source file. This lane adopts nothing and changes no gate word; it is a Lean/functional-analysis
floor, not a measurement.

## Deliverables frozen

FROZEN_CRITERIA.md (this file), REPORT.md, DEPARTURES.md, SOURCES.md, Lean modules, build script,
axiom/sorry captures, `QW5_S2B_MULTID_results.json`, `twins/` (each fails) and `twins/controls/`
(each compiles).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
