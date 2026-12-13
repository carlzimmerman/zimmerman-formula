# QW8_LEAN_S14B · FROZEN_CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_LEAN_S14B/`. Pillar 29 (`QW8_LEAN_LAGRANGE_S14B_CLOSE`,
`qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`, pin `f6b9c00084`), scoped to its second leg:
the `S14b` spine discharge of `QW5_S14B_TRACE` residual **R2**, first half — the **`W`-level
inner-face Neumann trace**.

This file is committed ALONE, before any script, Lean file, number or build output exists in the
folder. It is not edited afterwards; any departure is recorded in `DEPARTURES.md`.

Information only: this lane adopts nothing, changes no gate word, edits no record file and no
sibling lane. kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled. No network;
no fabricated number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## 1 · The frozen question

`QW5_S14B_TRACE` (pin `109eb835dd`) closed O1 and refuted O2 as frozen; its residual list names
**R1** (injectivity and dense range of `J`) and **R2** (the `W`-level trace and the `W`-level
corrected identity) as the pieces `SPINE4.S14b.chain_of_dense_form_domain` needs. R2's first half
is stated there as:

> "the same 1-D `trace_eval_bound` as C7 but at `r = a`, extended to `W` by continuity"
> (`QW5_S14B_TRACE/REPORT.md` §7, item 2).

**Q:** Is the inner-face (Neumann) trace of the free-inner-face form domain `W a b` a theorem —
i.e. does there exist a continuous complex-linear map `W a b → L²(S²)` whose value on every core
gradient class is the smooth trace `θ ↦ u(a·θ)`, with a bound in the graph norm and an explicit
constant?

Scoped out deliberately, with reasons stated in `REPORT.md` (not silently dropped):

- **R2 second half** — the `W`-level corrected identity. It consumes the flux (Gauss) formula on
  the inner ball for a smooth compactly supported product; Mathlib's divergence theorem is the
  **box** version only (`Mathlib/MeasureTheory/Integral/DivergenceTheorem.lean`,
  `integral_divergence_of_hasFDerivAt_off_countable`, rectangular box). The exact missing piece and
  the minimal hypothesis that would close it are named in the report.
- **R1** — injectivity and dense range of `J`. Both reduce to density/duality facts about
  `C_c^∞(Ω)` in `L²(Ω)` that the pinned Mathlib lacks in the form needed; named in the report.
- **the Morawetz / light-cone leg** — galaxy local energy decay is OPEN in the record at the centre
  (`QW5_ELV1_FINISH/REPORT.md` pin `482baa2616`, §"remaining open steps"), so the light-cone
  monotonicity `d/dt E(B_{R−ct}) ≤ 0` is not reachable in this lane on top of an open Morawetz
  input. NOT EVALUATED; named, not attempted.
- **`hC1Slice`** (`QW6_LEAN_LAGRANGE`, pin `54e4f9f8b2`) — its residual `QW6Lag.Residual` has 27
  named fields (11 data, 16 propositions) by the record's own count; not attempted here.

## 2 · The frozen Lean statements

All in namespace `QW8.S14bTr`, importing the lane-frozen modules `QW5.S14bT` (from the record's
`QW5_S14B_TRACE`, byte-identical, pin `7c7c4ff736` rescue / `109eb835dd` report; **read-only**).
Constants are symbolic in `a`, `b`; the only numerals admitted are the rational witness `a = 1,
b = 2`.

**F1 — 1-D inner-endpoint trace bound.**
```
theorem trace_eval_bound_left {u u' : ℝ → ℂ} {a b : ℝ} (hab : a < b)
    (hderiv : ∀ x ∈ uIcc a b, HasDerivAt u (u' x) x)
    (hint : IntervalIntegrable u' volume a b) (hcu : Continuous u) (hcu' : Continuous u') :
    ‖u a‖ ^ 2 ≤ 2 * (1 / (b - a)) * (∫ x in a..b, ‖u x‖ ^ 2)
      + 2 * (b - a) * (∫ x in a..b, ‖u' x‖ ^ 2)
```
i.e. the record's `SPINE3.trace_eval_bound` with the endpoint `b` replaced by the endpoint `a`.

**F2 — 3-D inner-face trace bound on the graded shell.**
```
theorem shell_trace_bound_inner {f : X → ℂ} (ha : 0 < a) (hab : a < b)
    (hf : ContDiff ℝ 1 f) (hs : tsupport f ⊆ ball (0 : X) b) :
    ∫ θ : sphere (0 : X) 1, ‖f (a • (θ : X))‖ ^ 2 ∂(volume : Measure X).toSphere
      ≤ 2 / (a ^ 2 * (b - a)) * (∫ x in gradedShell a b, ‖f x‖ ^ 2)
        + 2 * (b - a) / a ^ 2 * (∫ x in gradedShell a b, ‖gradVec f x‖ ^ 2)
```

**F3 — the core trace as an `L²(S²)` class.**
```
noncomputable def trAfun (u : SmoothShell b) : Lp ℂ 2 ((volume : Measure X).toSphere)
theorem trAfun_memLp (u : SmoothShell b) : MemLp (fun θ => u.1 (a • (θ : X))) 2 ((volume : Measure X).toSphere)
```

**F4 — well-definedness on gradient classes.**
```
theorem trAfun_congr (ha : 0 < a) (hab : a < b) {u v : SmoothShell b}
    (h : gradFun (a := a) u = gradFun (a := a) v) : trAfun (a := a) u = trAfun (a := a) v
```

**F5 — the trace is bounded by the graph (gradient) norm, with the explicit constant.**
```
theorem trAfun_bound (ha : 0 < a) (hab : a < b) (u : SmoothShell b) :
    ‖trAfun (a := a) u‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2
      * ‖gradFun (a := a) u‖
```

**F6 — the `W`-level inner-face Neumann trace.**
```
noncomputable def trA (ha : 0 < a) (hab : a < b) :
    W a b →L[ℂ] Lp ℂ 2 ((volume : Measure X).toSphere)
theorem trA_coe (ha) (hab) (v : GradImage a b) : trA ha hab (v : W a b) = preTr ha hab v
theorem trA_bound (ha) (hab) (x : W a b) :
    ‖trA ha hab x‖ ≤ Real.sqrt (2 * (b - a) * (a ^ 2 + b ^ 2)) / a ^ 2 * ‖x‖
theorem trA_graphFun (ha) (hab) (u : SmoothShell b) :
    trA ha hab ((⟨gradFun (a := a) u, gradFun_mem u⟩ : GradImage a b) : W a b) = trAfun (a := a) u
```
where `preTr` is the well-defined linear map `GradImage a b →ₗ[ℂ] L²(S²)` read off a representative
through F4, exactly as `preJ` is read off through the shell's gap in `S14bT_Close.lean`.

**F7 — the frozen constant identity.** With the shell's gap `b(b−a)/a` inserted, F2 + the record's
`shell_gap` give
`C_tr ^ 2 = 2/(a^2 (b-a)) * (b(b-a)/a)^2 + 2 (b-a)/a^2 = 2 (b-a) (a^2 + b^2) / a^4`,
so `C_tr = sqrt(2 (b-a) (a^2 + b^2)) / a^2`; at `a = 1, b = 2`: `C_tr = sqrt(10) = 3.162277660...`.
The lane prints both sides and checks the rational witness exactly.

**F8 — the trace is not the zero functional.** A radial witness with trace `≡ 1` on the sphere
(`(volume : Measure X).toSphere` is `IsOpenPosMeasure`, `HaarToSphere.lean:75`) is exhibited, so
`trA` is a **nonzero** continuous linear map — the inner face carries data (no Dirichlet condition).

## 3 · Words and decision order

Words are the house words, exactly: **PROVED (scope)** / **PROVED MODULO `<named step>`** /
**PARTIAL** / **OPEN (step)** / **REFUTED** / **STATEMENT FALSE** / **NOT EVALUATED**.

Decision order, applied without discretion:

1. Any non-standard axiom, any `sorry`/`admit`/`axiom`/`native_decide`/`unsafe` code line, any
   twin that compiles, any control that fails, any record anchor changed, or a build that exits
   non-zero in a lane module ⇒ the lane's theorem word is **OPEN** and the failing item is the
   first kill, printed by name.
2. F1–F7 all proved, 0 sorry, standard axioms only, twins 5/5 fail and controls 5/5 compile ⇒
   **R2 first half CLOSED (scope: the frozen F1–F6), the `W`-level inner-face Neumann trace**.
3. F1–F5 proved but the `W`-level extension F6 not ⇒ **PARTIAL (scope: core-level trace bound)**.
4. F2 not proved ⇒ **OPEN (step)** with the failed step named.

R2's second half (the `W`-level corrected identity) is worded independently: **OPEN (step: the flux
formula on the inner ball)** unless proved, and **PROVED MODULO (flux formula)** if it is reduced to
that single named hypothesis with all continuity ingredients proved. R1 is **NOT EVALUATED** here,
with the missing pieces named. No gate word moves in any case.

## 4 · Controls and content-failing twins (frozen)

Each twin is a copy of a frozen statement with one mutation; each twin must FAIL to compile with an
error **inside the twin file** (not an import error). Each control is the same file with the
mutation undone and must COMPILE. Frozen mutations:

| # | twin file | mutation (must fail) |
|---|---|---|
| T1 | `QW8Tr_T1_no_pos_a.lean` | F2 with `ha : 0 < a` deleted (division by `a²` at `a ≤ 0`) |
| T2 | `QW8Tr_T2_no_lt.lean` | F1 with `hab : a < b` deleted (`b − a ≤ 0`: the sign of the factor flips) |
| T3 | `QW8Tr_T3_wrong_constant.lean` | F5 with the constant `Real.sqrt (2 * (b - a)) / a ^ 2` (the `a² + b²` replaced by `1`) |
| T4 | `QW8Tr_T4_no_gap.lean` | F4 with `hab : a < b` deleted (the gap cannot be applied) |
| T5 | `QW8Tr_T5_trace_by_L2.lean` | F6's bound claimed with `‖Jinc ha hab x‖` in place of `‖x‖` (the trace is **not** bounded by the `L²(Ω)` norm alone) |

Controls `QW8Tr_C1..C5.lean` are the same five files with the mutation undone; they must compile.

## 5 · Build of record

From source, one Lean process at a time, into an **empty** folder outside the repository, with the
record's own lake build folder removed from `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`.
Captures: `qw8_s14b_build.out`, `qw8_s14b_axioms.out`, `qw8_s14b_twins.out`,
`qw8_s14b_anchors.out`; results `QW8_LEAN_S14B_results.json`, every number parsed from the four
captures by a committed script. `#print axioms` over every theorem under `QW8.S14bTr`; the run ends
with `QW8_LEAN_S14B BUILD OK` only if every item holds. Peak child resident memory in the report.

## 6 · Invariants

- No record file, no sibling lane, no lakefile, no root `ELV1.lean`, no `DRV1` file is edited; the
  lane writes only inside its own folder (scratch in `_scratch/`, not committed).
- kappa = 1/2, the share 5.41 and L* FITTED; footings never pooled; this lane prints no footing
  number at all (pure mathematics on the graded shell).
- Adopts nothing; changes no gate word; no network; no fabricated number.
- Every deliverable file ends with the termination line:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
  nothing; changes no gate word.`

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
