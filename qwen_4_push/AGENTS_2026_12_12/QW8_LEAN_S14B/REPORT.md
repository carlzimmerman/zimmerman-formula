# QW8_LEAN_S14B · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_LEAN_S14B/` — pillar 29 (`QW8_LEAN_LAGRANGE_S14B_CLOSE`,
`qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`, pin `f6b9c00084`), scoped to its second leg:
the `S14b` spine discharge of `QW5_S14B_TRACE` residual **R2**, first half.

Frozen criteria: `FROZEN_CRITERIA.md`, commit `ea66d74316`, committed **alone** before any script,
Lean file, number or `.out` existed in the folder; not edited since. Branch `main`; pathspec commits
only, through a private index. Departures D1–D2 in `DEPARTURES.md`; inputs pinned in `SOURCES.md`.

Information only: this lane adopts nothing, writes no gate word, edits no record file and no sibling
lane. kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled (this lane prints no
footing number at all — it is pure mathematics on the graded shell). No network; no fabricated
number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

## 1 · The word

**R2 FIRST HALF CLOSED (scope: F1–F6 and F8 of `FROZEN_CRITERIA.md`): the `W`-level inner-face
Neumann trace.** There is a continuous complex-linear map

```
trA : W a b →L[ℂ] Lp ℂ 2 ((volume : Measure X).toSphere)
```

whose value on a core gradient class is that core element's smooth trace `θ ↦ u(a·θ)`, with the
explicit graph-norm bound `‖trA x‖ ≤ sqrt(2 (b−a) (a²+b²)) / a² · ‖x‖`, and it is nonzero.

**R2 SECOND HALF OPEN (step: the flux (Gauss) formula on the inner ball).** The `W`-level corrected
identity (the one carrying the natural Neumann term of QW4_S14B_DOMAIN C6) needs one classical lemma
the pinned Mathlib does not have — the divergence theorem for a ball, in flux form. The exact
statement, the exact gap and the minimal hypothesis that closes it are §5.

**R1 NOT EVALUATED** (injectivity and dense range of `J`), **the Morawetz / light-cone leg NOT
EVALUATED**, **`hC1Slice` NOT EVALUATED** — each scoped out in `FROZEN_CRITERIA.md` §1, each with its
missing piece named below (§6, §7). No gate word moves.

## 2 · Per-item words

| item | word | Lean name(s) |
|---|---|---|
| F1 — 1-D trace bound at the inner endpoint `r = a` | **PROVED** | `trace_eval_bound_left` |
| F2 — 3-D inner-face trace bound on the graded shell | **PROVED** | `shell_trace_bound_inner` |
| F3 — core trace as an `L²(S²)` class | **PROVED** | `trAfun`, `memLp_traceOnSphere`, `continuous_traceOnSphere`, `coeFn_trAfun` |
| F4 — well defined on gradient classes | **PROVED** | `trAfun_congr`, `trace_eq_on_ray`, `eqOn_closedShell_of_gradFun_eq` |
| F5 — graph-norm bound, explicit constant | **PROVED** | `trAfun_bound` |
| F6 — the `W`-level map `trA`, its core value and its bound | **PROVED** | `preTrfun`, `preTr`, `preTr_bound`, `Trcont`, `trA`, `trA_coe`, `trA_bound`, `trA_graphFun` |
| F7 — the constant identity `C_tr² = 2(b−a)(a²+b²)/a⁴` | **CHECKED (exact arithmetic)** | `QW8_LEAN_S14B_results.json`, four rational witnesses |
| F8 — the inner face carries data (`trA ≠ 0`) | **PROVED** | `innerWitness`, `innerWitness_trace_one`, `sphereMeas_univ_pos`, `trAfun_innerWitness_ne_zero`, `trA_ne_zero` |
| R2 second half — `W`-level corrected identity | **OPEN (step: flux/Gauss formula on the inner ball)** | §5 |
| R1 — injectivity and dense range of `J` | **NOT EVALUATED** | §6 |
| Morawetz certificate / light-cone energy monotonicity | **NOT EVALUATED** | §7 |
| `hC1Slice` (`QW6Lag.Residual`, 27 fields) | **NOT EVALUATED** | §7 |

F1–F6 are new theorems about the record's own frozen objects `QW5.S14bT.W`, `GradImage`, `gradFun`,
`smoothShell`, `shellMeasure`, `shell_gap`, `shell_integral_polar`, `denseRange_toW` — the QW5 lane's
modules are imported read-only and are byte-identical before and after this run (28/28 anchors,
`qw8_s14b_anchors.out`).

## 3 · What the build certifies

Build from source, one Lean process at a time, into an **empty** folder outside the repository; the
record's own lake build folder is off `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`. Command of
record: `python3 build_qw8.py <empty folder outside the repo>`.

- toolchain Lean `4.34.0-rc2` (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
- record modules compiled from source: **28** (including the seven `S14bT_*` modules of
  `QW5_S14B_TRACE`, the SPINE3 `S14b_formdomain`, the SPINE4 `S14b` pair `EuclideanRay`/`PolarGap`,
  the `SOB1.Direct`/`Diag` pair and the fifteen `DRV1.*` modules) — all exit 0, zero sorry warnings.
- lane modules compiled from source: **3** — `QW8Tr_Trace`, `QW8Tr_TraceW`, `QW8Tr_Nonzero` — all
  exit 0, **zero sorry warnings** (`qw8_s14b_build.out`).
- axiom audit: **26 theorems under `QW8.S14bTr`**, **non-standard 0**; every printed line is exactly
  `[propext, Classical.choice, Quot.sound]` (`qw8_s14b_axioms.out`).
- source scan: **0** code lines with `sorry / admit / axiom / native_decide / unsafe /
  implemented_by` (`qw8_s14b_build.out`).
- twins: **5/5 fail as required**, each with an error *inside the twin file*; controls: **5/5
  compile** (`qw8_s14b_twins.out`).
- anchors: **28/28** record sources SHA-256 unchanged, before = after (`qw8_s14b_anchors.out`).
- peak child resident memory: **3160.3 MiB**; module wall seconds **234** in total (record 196,
  lane 38; slowest lane module `QW8Tr_Trace`, 20 s).
- The run ends `QW8_LEAN_S14B BUILD OK`.

## 4 · The mathematics, one line per claim

- **F1** (`QW8Tr_Trace`). For `C¹` `u` on `[a,b]`, the fundamental theorem on `[a,x]` gives
  `u a = u x − ∫_a^x u'`, hence `‖u a‖ ≤ ‖u x‖ + ∫_a^b ‖u'‖`; squaring and integrating over
  `x ∈ [a,b]`, then 1-D Cauchy–Schwarz (`SPINE3.interval_cs`, reused) gives
  `‖u a‖² ≤ 2/(b−a) ∫‖u‖² + 2(b−a) ∫‖u'‖²`. This is `SPINE3.trace_eval_bound` (whose endpoint is
  `b`) **mirrored** to the endpoint `a`, line for line; the two lemmas are separate theorems with
  separate proofs, so nothing about the outer face is re-used as an assumption.
- **F2**. The record's `ray_weighted_le` (from `QW5.S14bT`) weights both ray integrals by `r² ≥ a²`;
  applying F1 raywise and integrating over `S²` with `shell_integral_polar` gives
  `∫_{S²}‖f(aθ)‖² ≤ 2/(a²(b−a))∫_Ω‖f‖² + 2(b−a)/a² ∫_Ω‖∇f‖²` — the outer-face C7 bound's
  constants at the inner face.
- **F3**. `θ ↦ u(a·θ)` is continuous (`continuous_traceOnSphere`), bounded by `u`'s sup bound, and
  `volume.toSphere` is a finite measure (the unit sphere is compact); `MemLp.of_bound` gives the
  class, `trAfun` is its `toLp`.
- **F4**. Equal gradient classes give `u =ᵐ[shellMeasure] v` (`ae_eq_of_gradFun_eq`, QW5), hence
  `u = v` on the **open** shell (`Measure.eqOn_open_of_ae_eq`, `OpenPos.lean:116`, `volume` is
  open-positive). On each ray `t ↦ t•θ` the two functions are continuous and agree on `Ioo a b`,
  hence on its closure `Icc a b` (`EqOn.closure`, `closure_Ioo`) — so they agree at `t = a`, i.e. on
  the inner sphere. `MemLp.toLp_congr` then gives `trAfun u = trAfun v`. The endpoint propagation is
  exactly the point the outer-face certificate did not need.
- **F5**. F2 plus the shell's gap `∫_Ω‖u‖² ≤ (b(b−a)/a)² ∫_Ω‖∇u‖²` (`shell_gap`, QW5) and
  `2/(a²(b−a))·(b(b−a)/a)² + 2(b−a)/a² = 2(b−a)(a²+b²)/a⁴`; taking square roots gives the bound
  with `C_tr = sqrt(2(b−a)(a²+b²))/a²`.
- **F6**. `preTrfun` reads the trace off a representative of a gradient class; F4 makes it well
  defined, `MemLp.toLp_add`/`toLp_const_smul` make it linear, F5 bounds it by `C_tr‖v‖`;
  `mkContinuous` + `fromCompletion` extend it to `W`, and the bound is transported to the completion
  by the `isClosed_le`/`denseRange_toW` argument of QW5's `Jinc_bound` (not a new argument).
  `trA_graphFun` identifies the value on core classes with `trAfun`.
- **F7**. At `a = 1, b = 2`: `C_tr² = 10`, `C_tr = sqrt(10) = 3.1622776601683795`; the identity is
  checked exactly (as rational arithmetic) at `(1,2)`, `(1,3)`, `(3/2,5/2)`, `(2,7)` —
  `10`, `40`, `272/81`, `265/8`, both sides equal at each (`QW8_LEAN_S14B_results.json`).
- **F8**. `ψ(‖x‖²)` with `ψ = ContDiffBump (a²) ((b²−a²)/4) ((b²−a²)/2)`: smooth (composition with
  the smooth `‖·‖²`), supported in `ball 0 b` (because `‖x‖² ≤ (a²+b²)/2 < b²`), and `ψ(a²) = 1`,
  so the trace is the class of the constant `1`. `volume.toSphere` is `IsOpenPosMeasure`
  (`HaarToSphere.lean:75`) and finite, so `sphereMeas.real univ > 0` and the trace is nonzero;
  consequently `trA (a:=1) (b:=2) ≠ 0` (`trA_ne_zero`). **The inner face carries data.**

## 5 · R2 second half: the exact missing piece

**What is needed.** The flux (Gauss) formula on the inner ball, for a smooth compactly supported
product:

```
for u φ : SmoothShell b and j : Fin 3,
    ∫ x in closedBall 0 a, fderiv ℝ (fun y => u.1 y * φ.1 y) x (EuclideanSpace.single j 1)
      = a ^ 2 * ∫ θ : sphere 0 1, u.1 (a • θ) * φ.1 (a • θ) * (θ : X) j
```

(equivalently `∫_{ball} div F = ∫_{S²} F·n` with `F = u φ e_j`, `n = x/‖x‖`).

With it, the **`W`-level corrected identity** follows by density with every continuity ingredient of
this lane already in place: for `w ∈ W` and core `φ`, `j`,

```
∫_Ω (J w) ∂_j φ  =  − ∫_Ω (Gr w)_j φ  −  a² ∫_{S²} (trA w)(θ) φ(aθ) θ_j dθ ,
```

because (i) the core case is `core_ibp_inner_term` (QW5, PROVED) plus the flux lemma; (ii) each of
the three terms is continuous in `w` in the graph norm — `J`, `Gr`, `trA` are continuous linear maps
(`trA` is F6), and the pairings against the fixed bounded test data `∂_j φ`, `φ`, `φ(a·)θ_j` are
bounded by `‖φ‖_{C¹}` times the `L²` norms; (iii) the core gradient classes are dense in `W`
(`denseRange_toW`, QW5). So the whole `W`-level identity is **one classical lemma away**, and that
lemma is the only thing this lane does not prove.

**The exact Mathlib gap.** `Mathlib/MeasureTheory/Integral/DivergenceTheorem.lean` proves the
divergence theorem **only for rectangular boxes** (`integral_divergence_of_hasFDerivAt_off_countable`,
hypothesis `hle : a ≤ b` on a box `[a,b] ⊆ ℝⁿ⁺¹`). There is no divergence theorem for a ball, and no
Stokes/divergence theorem on `S²` (the vanishing of the tangential divergence that the ball flux
formula needs, `∫_{S²} ∂_j F(aθ) dθ = ∫_{S²} θ_j ∂_r F(aθ) dθ`). Mathlib's `toSphere` measure is
constructed abstractly (`HaarToSphere.lean`), not through the graph parameterisation that the flux
formula would use.

**The minimal hypothesis that closes it.** `u, φ ∈ SmoothShell b` (i.e. `C^∞`, compactly supported
in `ball 0 b`) — the classical Gauss theorem for a smooth compactly supported vector field, with the
ball's outward normal `n = x/‖x‖`. No regularity beyond `C¹` and compact support is needed; the
record's core is `C^∞`. Proving that one lemma (a self-contained divergence theorem for the ball, or
the equivalent flux form) and adding it to the core-level identity is the whole of R2's second half;
the `W`-level extension then needs no new analysis (the three functionals are already continuous and
the core is already dense).

## 6 · R1: NOT EVALUATED, with the exact missing pieces

R1 is injectivity and dense range of `Jinc` (QW5's residual list, `REPORT.md` §7 item 1); the record's
chain `SPINE4.S14b.chain_of_dense_form_domain` consumes `hi : Function.Injective J` and
`hd : DenseRange J`.

- **Injectivity** needs: if `g ∈ L²(Ω;ℂ³)` pairs to zero against every core test derivative, then
  `g = 0` — the fundamental lemma of the calculus of variations for `L²` vector fields. The pinned
  Mathlib has `integral_eq_zero_of_forall_integral_inner_eq_zero` (`L2Space.lean:94`) only against
  **all** of `L²`, not against `C_c^∞` test functions; it has no `L²`-test-function version.
- **Dense range** needs the density of `C_c^∞(Ω)` in `L²(Ω)` (for the open graded shell). Mathlib
  has the continuous-compactly-supported approximation `MemLp.exists_hasCompactSupport_eLpNorm_sub_le`
  (`ContinuousMapDense.lean:135`) and convolution smoothing (`ContDiffBump.convolution_tendsto_right`,
  `BumpFunction/Convolution.lean:87`), but not the composite `C_c^∞`-density statement for `L²` of an
  open set in `ℝⁿ`.

Both are standard; neither is a frozen claim of this lane. R1 is left **NOT EVALUATED** honestly, not
passed over silently.

## 7 · The other scoped-out legs, with the record's own status

- **Morawetz certificate / light-cone energy monotonicity** (`d/dt E(B_{R−ct}) ≤ 0`): `QW5_ELV1_FINISH`
  (pin `482baa2616`) leaves galaxy local energy decay **OPEN at the centre** — the record's M-c
  outcome B (four natural multiplier families) stands, and "the integration step from a bulk bound to
  decay remains OPEN" (`QW5_ELV1_FINISH/REPORT.md`, remaining open steps). On top of an open Morawetz
  input, light-cone monotonicity additionally needs (a) a Lean wave equation with its conserved
  energy functional, and (b) monotonicity of that energy under a shrinking domain; the record's Lean
  has neither. **NOT EVALUATED.**
- **`hC1Slice`** (`QW6_LEAN_LAGRANGE`, pin `54e4f9f8b2`): its residual `QW6Lag.Residual` carries
  **27 named fields** (11 data, 16 propositions) by the record's own count; the Volterra carrier `R1`
  and the `λ`-derivative label lift `R2` are not formalised objects in the record's Lean. **NOT
  EVALUATED.**
- **Note on the master certificate.** `QW6_MASTER_CERT` (pin `599dac6cf8`) wires `hC1Slice` as a named
  hypothesis of `TheoryOfGravity.certified` and its C23 conjunct is QW5's
  `frozen_identity_imp_inner_term_zero` (a *conditional*: if the frozen weak-gradient identity held,
  the inner-face term would vanish). This lane's `trA` is the object that statement is missing: the
  `W`-level inner-face pairing. Nothing in the master certificate is changed here; the theorem names
  available for the integration lane (`QW8_LEAN_UNIFIED_CLOSURE`) are `QW8.S14bTr.trA`, `trA_coe`,
  `trA_bound`, `trA_graphFun`, `trA_ne_zero`, `shell_trace_bound_inner`, `trace_eval_bound_left`.

## 8 · Numbers, each with its source

Parsed by `qw8_s14b_results.py` from `qw8_s14b_build.out`, `qw8_s14b_axioms.out`,
`qw8_s14b_twins.out`, `qw8_s14b_anchors.out` into `QW8_LEAN_S14B_results.json`:

| number | value | source line |
|---|---|---|
| record modules from source | 28 | `qw8_s14b_build.out`, `# record modules in the import closure` |
| lane modules from source | 3 | same line |
| lane module wall seconds | 38 (20 + 13 + 5) | per-module rows |
| record module wall seconds | 196 | per-module rows |
| theorems audited under `QW8.S14bTr` | 26 | `qw8_s14b_axioms.out`, `AUDIT` line |
| non-standard axioms | 0 | same line |
| axiom set of every theorem | `[propext, Classical.choice, Quot.sound]` | every line of `qw8_s14b_axioms.out` |
| `sorry / admit / axiom / native_decide / unsafe` code lines | 0 | `qw8_s14b_build.out`, source-scan line |
| twins failing as required | 5/5 | `qw8_s14b_twins.out` |
| controls compiling as required | 5/5 | `qw8_s14b_twins.out` |
| record anchors unchanged | 28/28 | `qw8_s14b_anchors.out` |
| constant identity, exact rational witnesses | `10`, `40`, `272/81`, `265/8` (both sides) | `QW8_LEAN_S14B_results.json` |
| `C_tr` at `a = 1, b = 2` | `sqrt(10) = 3.1622776601683795` | same |
| peak child resident memory | 3160.3 MiB | `qw8_s14b_build.out` |
| run line | `QW8_LEAN_S14B BUILD OK` | last line of the build log |

These are build and proof statistics only: no measurement, no fit, no gate number, no footing. The
Lean constants are symbolic in `a, b`; the only numerals are the rational witnesses.

## 9 · Remaining open steps, named

1. **R2b** — prove the flux (Gauss) formula on the inner ball for `F = u·φ`, `u, φ ∈ SmoothShell b`
   (§5); then the `W`-level corrected identity follows by the density argument of §5 with `trA` (F6)
   already in place.
2. **R1** — injectivity and dense range of `J`, via the two named Mathlib-level facts of §6.
3. **R3** — `W = {u : tr u = 0}` inside the graph-norm completion of the free core (QW5's
   report-only gap; unchanged).
4. **R4** — the mixed-norm packaging `‖u‖² + ‖∇u‖² + ‖tr u‖²` as a norm on `W` (QW5's R4; F2/F3 now
   supply the trace term's bound on the core, but the packaging is not done).
5. **Morawetz / light-cone energy monotonicity**, and **`hC1Slice`** — §7.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
