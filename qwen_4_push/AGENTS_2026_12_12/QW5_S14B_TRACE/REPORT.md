# QW5_S14B_TRACE — REPORT (row S14b: the three-dimensional mixed Sobolev domain on the graded shell, and its trace)

Lane QW5_S14B_TRACE, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing,
writes no gate word, and edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED.
Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled; this
lane is pure mathematics on the graded shell and prints no footing number at all.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `044d4078be`, not edited. The lane was
rescued as found at `7c7c4ff736` (six Lean modules, no twins, an empty `twins/controls/`, no build
script, no capture, no word) and continued from disk; the six rescued modules are byte-identical
to the rescue commit and are not edited. Build: `build_s14bt.py`; captures
`qw5_s14bt_build.out`, `qw5_s14bt_axioms.out`, `qw5_s14bt_twins.out`, `qw5_s14bt_anchors.out`;
results `QW5_S14B_TRACE_results.json`, every number in it parsed from those four captures by
`qw5_s14bt_results.py`.

## 1. Verdict — lane word

**O1 CLOSED (scope: the frozen form domain `W` of `S14bT_Space.lean`).
O2 STATEMENT FALSE as frozen: the exact identity carries one more term, over the inner ball —
the inner-face (natural Neumann) boundary term of QW4_S14B_DOMAIN C6 — and the frozen statement
is *proved* to force that term to vanish for every pair of core functions.**

C1–C10: PROVED (C7, the outer-face trace certificate, ported to three dimensions). No gate
word is written; row S14b is not claimed closed.

## 2. Per-claim words

| item | word | Lean name(s) |
|---|---|---|
| C1 shell measure space | **PROVED** | `isOpen_gradedShell`, `gradedShell_measurable`, `gradedShell_nonempty`, `gradedShell_measure_pos`, `isFiniteMeasure_shellMeasure`, `gradedShell_measure_ne_top` |
| C2 core and carrier | **PROVED** | `SmoothShell.memLp`, `SmoothShell.memLp_gradVec`, `memLp_gradVec_volume`, `gradVec`, `gradVec_apply`, `norm_gradVec_sq` |
| C3 ℓ² carrier bound | **PROVED** | `norm_fderiv_apply_le` |
| C4 polar bridge | **PROVED** | `shell_integral_polar` (record's `integral_euclidean_shell_iterated`, integrability discharged from compact support on a finite measure) |
| C5 shell's positive gap | **PROVED** | `shell_gap` |
| C6 form domain | **PROVED** | `W`, `GradImage`, `toW`, `denseRange_toW`, `embW_norm`, `Gr`, `Gr_coe`, `ae_eq_of_gradFun_eq` |
| C7 outer-face trace certificate | **PROVED** (ported) | `trace_zero_of_core`, `shell_trace_bound` |
| C8 witnesses | **PROVED** | `witnessCore`, `witnessCore_ne_zero`, `gap_constant_witness`, `trace_constant_witness` |
| C9 build hygiene | **PROVED** (this run) | §4 below |
| C10 twins and controls | **PROVED** | 5/5 fail on content, 5/5 controls compile |
| **O1** `HasBoundedInclusion` | **PROVED** | `hasBoundedInclusion` (`S14bT_Close.lean`) |
| **O2** `HasWeakGradient` | **STATEMENT FALSE as frozen** | `core_ibp_inner_term` (corrected identity) and `frozen_identity_imp_inner_term_zero` (`S14bT_Close.lean`); refutation §6 |
| §2(1) complete normed space over ℂ | **PROVED** (by construction) | `W a b := UniformSpace.Completion (GradImage a b)` |
| §2(2) isometric weak gradient | **PROVED** | `embW_norm`, `Gr` |
| §2(3) inclusion `J` | **PROVED for the bound + core property** (O1); injectivity and dense range **NOT PROVED** (residual R1) | `Jinc`, `Jinc_bound`, `Jinc_coe` |
| §2(4) weak-gradient identity | **STATEMENT FALSE as frozen**, corrected identity **PROVED** (scope: core pairs) | §6 |
| §2(5) mixed norm with the trace term | **PROVED** on the core: all three terms finite (C2, C7) and the trace term bounded by the mixed norm with the shell's weight (`shell_trace_bound`) | `shell_trace_bound` |
| §2(6) density + Friedrichs completeness | **PROVED** | `denseRange_toW`, `UniformSpace.Completion.denseRange_coe`, completion completeness |
| trace as the continuous extension of the smooth trace functional (task wording; not a frozen §2 item) | **PARTIAL** — the smooth trace and its bound are PROVED (C7); the extension as an operator on `W` is residual R2 | `shell_trace_bound`, `trace_zero_of_core` |

## 3. The record's chain, quoted unedited

The chain that the constructed domain must feed is `SPINE4.S14b.chain_of_dense_form_domain`
(`closure_2026_12_11/SPINE4_lean_foundations/S14b/ShellChain.lean`). Its statement, verbatim:

> theorem `chain_of_dense_form_domain`
> `(Gr : W →ₗᵢ[ℂ] Y) (J : W →L[ℂ] E) (hi : Function.Injective J) (hd : DenseRange J)`
> `(M : α → F →L[ℂ] F) (hm : AEStronglyMeasurable M μ)`
> `{C δ K c₀ : ℝ} (hC : ∀ᵐ x ∂μ, ‖M x‖ ≤ C) (hδ : 0 < δ) (hK : 0 < K)`
> `(hlo : ∀ᵐ x ∂μ, (δ : ℂ) • (1 : F →L[ℂ] F) ≤ M x)`
> `(hhi : ∀ᵐ x ∂μ, M x ≤ ((K⁻¹ : ℝ) : ℂ) • (1 : F →L[ℂ] F))`
> `(G : E →L[ℂ] E) (hG : (c₀ : ℂ) • (1 : E →L[ℂ] E) ≤ G) :`
> `∃ T : (W →L[ℂ] W)ˣ, IsSelfAdjoint (operator J T) ∧ IsSelfAdjoint (operator J 1) ∧ …`

The chain consumes `Gr` (isometry), `J` (injective, dense range) and the two quadratic
identities; it does **not** consume the weak-gradient identity of §2(4). The O2 finding of
this lane therefore leaves the chain unaffected — and it also means the chain is not (yet)
instantiable on this `W`, because injectivity and dense range of `J` are residual R1.

## 4. What the build certifies

Build from source, one Lean process at a time, into an empty folder outside the repository;
the record's own lake build folder is off `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`.

- toolchain Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`); no module with two
  different sources among those used.
- record modules compiled from source: **21** — `EuclideanRay`, the `SOB1.Direct`/`Diag`
  pair, the fifteen `DRV1.*` modules of the `SOB1.Torus` closure, `SOB1.Torus`,
  `S14b_formdomain`, `PolarGap` — all exit 0, zero sorry warnings.
- lane modules compiled from source: **7** — `S14bT_Shell`, `S14bT_Polar`, `S14bT_Gap`,
  `S14bT_Space`, `S14bT_Trace`, `S14bT_Witness`, `S14bT_Close` — all exit 0, zero sorry
  warnings.
- axiom audit: **101 theorems under the lane namespace `QW5.S14bT`, non-standard 0**; every
  line is exactly `[propext, Classical.choice, Quot.sound]` (`qw5_s14bt_axioms.out`).
- source scan: 0 code lines with `sorry / admit / axiom / native_decide / unsafe /
  implemented_by`.
- twins: **5/5 fail as required**, each with an error inside the twin file; controls:
  **5/5 compile** (`qw5_s14bt_twins.out`).
- anchors: **21/21 record sources unchanged**, SHA-256 before = after
  (`qw5_s14bt_anchors.out`).
- peak child resident memory: **3161.1 MiB**; module wall seconds 118 s in total (record 76 s,
  lane 42 s; the slowest modules are `SOB1.Torus` and `S14bT_Trace`, 12 s each). The run ends
  `QW5_S14B_TRACE BUILD OK`.

## 5. The mathematics, one line per claim

- **C1** (`S14bT_Shell`). `Ω = {a < ‖x‖ < b}` is an open preimage of `Ioo a b` under
  `continuous_norm`, hence measurable; it contains `((a+b)/2) • e₀`; being open and nonempty in
  finite-dimensional volume it has positive measure, and it sits in `closedBall 0 b` whose
  measure is finite.
- **C2**. The core's `L²` membership is `Continuous.memLp_of_hasCompactSupport` restricted to
  the shell; `gradVec u x = (∂_j u(x))_j` is `WithLp.toLp` of the partial derivatives, its
  support inside `tsupport u`, and `MemLp.of_eval_piLp` gives the vector class.
- **C3**. `‖Df(x)θ‖ ≤ ‖θ‖‖gradVec f x‖` is finite-dimensional Cauchy–Schwarz in the
  orthonormal frame `EuclideanSpace.single j 1` (`Finset.sum_mul_sq_le_sq_mul_sq`).
- **C4**. `shell_integral_polar` applies the record's `integral_euclidean_shell_iterated`
  (`SPINE4.S14b`) with its integrability hypothesis discharged from continuous compact support
  on the finite measure `volumeIoiPow 2` restricted to `(a,b)`.
- **C5**. Ray by ray, the record's `volume_weighted_ray_gap` gives
  `a²/(b²(b−a)²) ∫ r²|f|² ≤ ∫ r²|f′|²`; the derivative is controlled by the gradient carrier
  (C3); integrate the raywise bound over the sphere with `shell_integral_polar` and invert the
  constant. The result is `∫_Ω |f|² ≤ (b(b−a)/a)² ∫_Ω |∇f|²`.
- **C6**. `GradImage a b = range gradFun` is a submodule (additivity and homogeneity of
  `gradVec` through `MemLp.toLp_add`/`toLp_smul`); `W = Completion (GradImage a b)`;
  `embW = (subtypeL).fromCompletion` is an isometry by density and closedness, so
  `Gr : W →ₗᵢ[ℂ] L²(Ω;ℂ³)`; `ae_eq_of_gradFun_eq` is C5 applied to `u − v`.
- **C7**. `trace_zero_of_core`: a core function is zero on the outer face because its
  topological support lies strictly inside `ball 0 b`. `shell_trace_bound`: the record's 1-D
  `SPINE3.trace_eval_bound` on each ray, with both ray energies weighted by `r² ≥ a²`, then
  integrated over the sphere — the three-dimensional bound
  `∫_{S²}|f(bθ)|² ≤ 2/(a²(b−a))∫_Ω|f|² + 2(b−a)/a²∫_Ω|∇f|²`.
- **C8**. `witnessCore` is `ContDiffBump 0 (b/3) (b/2)` cast to ℂ, value 1 at the origin, so
  not the zero function; at `a = 1, b = 2` the gap constant is `4` and both trace constants
  are `2`.
- **O1** (`S14bT_Close`). The map "gradient class ↦ function class" on `GradImage` is
  well defined by C5 (`funClass_congr`) and linear (`funClass_add`, `funClass_smul`); C5 bounds
  it by `b(b−a)/a` (`preJ_bound`); `LinearMap.mkContinuous` makes it continuous and
  `ContinuousLinearMap.fromCompletion` extends it to `W`; the bound is transported to `W` by
  density (`Jinc_bound`). On a core gradient class, injectivity of the isometry `Gr` identifies
  the point of `W` with the core's own class, and `J` is that class (`hasBoundedInclusion`).
- **O2** (`S14bT_Close`). `core_ibp_inner_term` is the exact integration by parts:
  Mathlib's `integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable` on `volume`, split at the
  inner ball (`integral_eq_shell_add_closedBall`), with Leibniz inside the ball
  (`fderiv_mul_apply`). The frozen identity is that statement with the last term deleted.

## 6. O2: the exact finding, and why the frozen statement fails

**What is proved.** For every pair of core functions `u, φ` and every `j`:

```
∫_Ω u ∂_j φ  =  −∫_Ω ∂_j u φ  −  ∫_{closedBall 0 a} ∂_j (u φ)          (core_ibp_inner_term)
```

and, consequently,

```
(∀ u φ j,  ∫_Ω u ∂_j φ = −∫_Ω ∂_j u φ)  ⟹  ∀ u φ j,  ∫_{closedBall 0 a} ∂_j (u φ) = 0
```

(`frozen_identity_imp_inner_term_zero`). So the frozen `HasWeakGradient` is exactly the
assertion that the last term vanishes identically on core pairs.

**Why it does not vanish.** The last term is a boundary term. For a `C¹` function `F`
compactly supported in the ball of radius `b`, the divergence theorem on the inner ball gives

```
∫_{closedBall 0 a} ∂_j F = ∫_{sphere 0 a} F · n_j dS,        n = x/a (outward normal of the ball).
```

Take `a = 1, b = 2`, a point `p` on the inner sphere with `p₁ > 0`, and let `u = φ` be the
smooth nonnegative bump `ψ(‖x − p‖)` of radius `1/4` with `ψ(0) = 1` and `tsupport ⊆ ball 0 (5/4)`
— a core element. Then `u φ = ψ² ≥ 0` is strictly positive on the relatively open patch
`S = {‖x‖ = 1 : ‖x − p‖ < 1/8, x₁ > 0}` of the inner sphere, on which `n₁ > 0`. The sphere
measure of `S` is positive (a nonempty relatively open subset of the sphere carries positive
surface measure), hence

```
∫_{sphere 0 1} u φ n₁ dS > 0,
```

so with `j = 1` the term the frozen identity wants to vanish is nonzero and the identity fails.
(For radially symmetric `u, φ` the term does vanish — `∫_{S²} n_j = 0` — which is why the
failure is invisible to the shell's radial model: it is a genuinely three-dimensional,
non-radial, inner-face effect.)

**What the correct statement is.** The free inner face means `u φ` need not vanish on
`‖x‖ = a`, so the weak-gradient identity of the free-inner-face domain is the one carrying the
inner-face term; at the level of `W` that term is the pairing of the inner-face trace of `w`
with `φ`, which is precisely the natural Neumann condition recorded in QW4_S14B_DOMAIN C6.
The frozen O2 is not that statement. It is withdrawn as stated (`DEPARTURES.md` D1); the exact
statement that replaces it at the core level is `core_ibp_inner_term`, which is proved. The
`W`-level form is residual R2.

## 7. The residual list (exact, in the order the next wave picks them up)

1. **R1 — injectivity and dense range of `J`.** `O1` proves the bound and the core property
   only. Injectivity needs: `funClass u = 0` on the open shell with `u` smooth implies
   `gradVec u =ᵐ 0` there (a derivative vanishing on an open set), hence `x = 0` by the
   isometry. Dense range needs the density of `C_c^∞(Ω)` in `L²(Ω)` (restricted core) and
   `denseRange_toW`. Both are standard; neither is a frozen claim and neither is proved here.
   Until R1 is closed, the record's `chain_of_dense_form_domain` is not instantiable on this
   `W` (it needs `hi : Injective J` and `hd : DenseRange J`).
2. **R2 — the `W`-level trace and the `W`-level corrected identity.** For `w ∈ W` the
   corrected identity needs the inner-face trace of `w`: the same 1-D `trace_eval_bound` as C7
   but at `r = a`, extended to `W` by continuity, plus the divergence theorem on the ball for
   the `W`-level pairing. The core-level statement is proved; the extension is not.
3. **R3 — `W = {u : tr u = 0}`** inside the graph-norm completion of the free core (the frozen
   §4 reported-only gap): unchanged, still reported-only.
4. **R4 — the mixed-norm packaging.** `W` carries the gradient norm by construction; the mixed
   norm `‖u‖² + ‖∇u‖² + ‖tr u‖²` is bounded on the core (C7), but it is not packaged as a norm
   on `W`. A Friedrichs operator (the `T` of the record's chain) would need that packaging plus
   R1 and R2.

## 8. Numbers, each with its source

Source `qw5_s14bt_build.out` / `qw5_s14bt_axioms.out` / `qw5_s14bt_twins.out` /
`qw5_s14bt_anchors.out`, parsed into `QW5_S14B_TRACE_results.json` by `qw5_s14bt_results.py`:

| number | value | source line |
|---|---|---|
| record modules from source | 21 | `qw5_s14bt_build.out`, `# record modules in the import closure` |
| lane modules from source | 7 | same line |
| theorems audited under `QW5.S14bT` | 101 | `qw5_s14bt_axioms.out`, `AUDIT` line |
| non-standard axioms | 0 | same line |
| axiom set of every theorem | `[propext, Classical.choice, Quot.sound]` | every line of `qw5_s14bt_axioms.out` |
| `sorry / admit / axiom / native_decide / unsafe` code lines | 0 | `qw5_s14bt_build.out`, source-scan line |
| twins failing as required | 5/5 | `qw5_s14bt_twins.out` |
| controls compiling as required | 5/5 | `qw5_s14bt_twins.out` |
| record anchors unchanged | 21/21 | `qw5_s14bt_anchors.out` |
| peak child resident memory | 3161.1 MiB | `qw5_s14bt_build.out` |
| module wall seconds, total | 118 (record 76, lane 42) | per-module rows of `qw5_s14bt_build.out` |
| slowest modules | `SOB1.Torus` and `S14bT_Trace`, 12 s each | per-module rows |
| run line | `QW5_S14B_TRACE BUILD OK` | last line of `qw5_s14bt_build.out` |

These are build and proof statistics only: no measurement, no fit, no gate number, no footing.
The constants in the Lean statements are symbolic (`b(b−a)/a`, `2/(a²(b−a))`, `2(b−a)/a²`); the
rational witness `a = 1, b = 2` is the only place a numeral appears, and it appears in the
rescued witness module, not here.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
