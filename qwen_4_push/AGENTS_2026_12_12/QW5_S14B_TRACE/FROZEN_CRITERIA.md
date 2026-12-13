# FROZEN_CRITERIA — QW5_S14B_TRACE (lane QW5, wave 2026-12-12)

Row **S14b** of the gravity spine, second attempt (lane QW4_S14B_DOMAIN closed the
boundary-condition half only; its O1 and O2 are the object of this lane).

Committed **ALONE first**, before any script, number, Lean file or build output exists in
`qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/`. Everything below is frozen as of this
commit; the run either meets it or reports the failure. This lane adopts nothing, writes
no gate word, and edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED.
Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled;
this lane is pure mathematics on the graded shell and prints no footing number at all.

## 0. Information read before freezing (read-only)

- `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (house style, commit discipline, deliverable list).
- `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` (lane table; S2b completion machinery).
- `qwen_4_push/AGENTS_2026_12_11/QW4_S14B_DOMAIN/REPORT.md` — O1 and O2 as named open steps,
  C1–C4 (shell geometry, chain), C5 (outer-face trace certificate), C6 (inner natural Neumann).
- `closure_2026_12_11/SPINE4_lean_foundations/README.md` — the S14b requirement quoted in §1.
- `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/REPORT.md` + `QW5S2B_Space.lean` — the
  completion technique `H = UniformSpace.Completion(GraphSpace)` and the F3 continuity pattern.
- `qwen_4_push/AGENTS_2026_12_12/QW5_WSEQ/REPORT.md` — the Hilbert assembly on top of S2b.
- `closure_2026_12_11/SPINE4_lean_foundations/S14b/{EuclideanRay,PolarGap,ShellChain}.lean`,
  `deepseek_push/AGENTS_2026_12_10/SPINE3/S14b_formdomain.lean` — the record's estimates
  (`trace_eval_bound`, `shell_graded_gap`, `volume_weighted_ray_gap`, `integral_euclidean_shell_iterated`).
- `fable_independent_2026/lean_2026/SOB1/Torus.lean` — `FormDomain` (the narrow packaging) and
  `chain_of_dense_form_domain` (the record's chain), `SPINE4.S14b.chain_of_dense_form_domain`.

## 1. The frozen question (verbatim, SPINE4 row S14b)

"Construct the actual three-dimensional mixed Sobolev domain on the graded shell and
identify its closure and boundary conditions. The bounded shell argument uses a positive
gap. The whole-space case requires a separate gapless formulation."

SPINE4's own named residue, verbatim: "Combining these estimates and completing the smooth
core with outer Dirichlet data and the free inner face giving the natural Neumann condition
in the weak equation remain to be formalized. **The physical interpretation requires that
`J` and `Gr` be the inclusion and weak gradient for that shell.**"

## 2. The frozen object: `W` (what must exist, and with which structure)

The **graded shell** is `Ω = gradedShell a b := {x ∈ X | a < ‖x‖ ∧ ‖x‖ < b}` on
`X = EuclideanSpace ℝ (Fin 3)`, with `μ = volume.restrict Ω`, `0 < a < b` printed in every
statement. The **smooth core** is
`SmoothShell b := {u : X → ℂ | ContDiff ℝ ∞ u ∧ tsupport u ⊆ ball 0 b}`: smooth, compactly
supported, supported strictly inside the outer face `‖x‖ = b` (outer Dirichlet data) and
subject to **no** condition at the inner face `‖x‖ = a` (free inner face).

The required domain `W` must carry, **with its norm**, the boundary/trace structure:

1. `W` a complete normed space over ℂ (Hilbert),
2. `Gr : W →ₗᵢ[ℂ] Lp (EuclideanSpace ℂ (Fin 3)) 2 μ` — an **isometric** weak gradient
   (this is why the norm of `W` is the gradient norm `‖u‖_W = ‖∇u‖_{L²(Ω)}`),
3. `J : W →L[ℂ] Lp ℂ 2 μ` — the inclusion, with `‖J u‖_{L²} ≤ (b(b−a)/a) ‖Gr u‖`
   (the shell's positive gap), injective, densely ranged,
4. the weak-gradient identity: for every `w ∈ W`, every core test `φ` and every `j`,
   `∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ`,
5. the **mixed Sobolev norm including the trace term**
   `‖u‖²_mix+tr = ‖u‖²_{L²(Ω)} + ‖∇u‖²_{L²(Ω)} + ‖tr u‖²_{L²(S²)}`, all three terms finite
   and the trace term bounded by the mixed norm with the shell's weight,
6. density of the smooth core in `W` and Friedrichs completeness: the graph norm is closed
   and complete on `W`.

The record's chain that consumes exactly (1)–(4) is
`SPINE4.S14b.chain_of_dense_form_domain` (`closure_2026_12_11/SPINE4_lean_foundations/S14b/ShellChain.lean`),
quoted unedited in the report.

## 3. Frozen claims (each either PROVED in Lean or reported as a named step)

- **C1 shell measure space.** `Ω` open, measurable, nonempty, finitely measured,
  `0 < μ univ`, `μ univ < ⊤`, for `0 < a < b`.
- **C2 core and carrier.** Every core element has `MemLp` function and gradient class over
  `μ`; the gradient carrier is `gradVec f x = (∂_j f(x))_j ∈ EuclideanSpace ℂ (Fin 3)`.
- **C3 ℓ² carrier bound.** For every direction `θ`: `‖Df(x)θ‖ ≤ ‖θ‖ ‖gradVec f x‖`.
- **C4 polar bridge.** For continuous compactly supported `F`,
  `∫_Ω F = ∫_{S²} ∫_a^b r² F(rθ)`, the record's `integral_euclidean_shell_iterated`
  with its integrability hypothesis discharged from compact support on a finite measure.
- **C5 the shell's positive gap.** For `C¹` `f` with `tsupport f ⊆ ball 0 b` and `0 < a < b`,
  `∫_Ω ‖f‖² ≤ (b(b−a)/a)² ∫_Ω ‖∇f‖²`. (The graded shell's own constant; `R³` has none.)
- **C6 the form domain.** `W := UniformSpace.Completion (GradImage a b)` with
  `GradImage a b` the span of the gradient classes of the core; the embedding is norm
  preserving (`Gr` is a `LinearIsometry`), the core is dense, `W` is complete, and equal
  gradient classes force a.e.-equal function classes (C5).
- **C7 the outer-face trace certificate, ported.** (i) every core element's trace on
  `‖x‖ = b` is zero; (ii) for `C¹` `f` supported in `ball 0 (b+1)`, the 3-D bound
  `∫_{S²} ‖f(bθ)‖² ≤ (2/(a²(b−a))) ∫_Ω ‖f‖² + (2(b−a)/a²) ∫_Ω ‖∇f‖²`.
- **C8 witnesses.** A genuine non-zero `C_c^∞` bump in the core (no statement is vacuous),
  and the constants at the rational witness `a = 1`, `b = 2`.
- **C9 build hygiene.** Build from source, one Lean process at a time, into an empty folder
  outside the repository with the record's lake build folder off `LEAN_PATH`; Lean
  4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0`; axiom audit over every theorem under the lane
  namespace: axioms exactly `[propext, Classical.choice, Quot.sound]`, non-standard 0;
  zero `sorry`/`admit`/`axiom`/`native_decide`/`unsafe` code lines; peak child RSS reported;
  the run ends `QW5_S14B_TRACE BUILD OK` only if all of the above hold.
- **C10 twins and controls.** Each twin must FAIL on content (non-zero exit with an error
  inside the twin file); each control must COMPILE.

## 4. The two frozen named steps (exact statements, not axioms)

These are frozen as `Prop`-valued definitions; nothing in the lane depends on them, and a
`Prop` is not an axiom. If the build cannot assemble them they are the lane's named gap.

- **N1 `HasBoundedInclusion ha hab`**: there is `J : W →L[ℂ] L²(Ω)` with
  `‖J x‖ ≤ (b(b−a)/a)‖x‖` and `J` equal to the core's function class on every core
  gradient class.
- **N2 `HasWeakGradient ha hab J`**: the weak-gradient identity of §2(4) for every
  `w ∈ W`, every core test `φ`, every `j`.

Reported-only named gap (not Lean-encodable at this budget): the identification
`W = {u : tr u = 0}` inside the graph-norm completion of the free core, i.e. the density of
the outer-Dirichlet core in the trace kernel (the "additional closedness of the form
domain" the task asks to state).

## 5. Failure rules

- A twin that passes means the criteria were wrong: recorded in `DEPARTURES.md`, and the
  affected claim is withdrawn.
- Any non-standard axiom, any `sorry`, any changed record source (SHA-256 before = after),
  or a failed module stops the run: the result line is `QW5_S14B_TRACE BUILD FAILED` and the
  report says so, with the first kill printed.
- No number is typed into the report by hand: every number in `QW5_S14B_TRACE_results.json`
  is parsed from a captured `.out`.
- Footings are never pooled; no fitted quantity appears in any Lean statement or threshold.

## 6. Lane words (exactly, and only for the scope established)

`PROVED (scope)` / `PROVED MODULO <named step>` / `OPEN (step)` / `REFUTED` /
`NOT EVALUATED` / `STATEMENT FALSE`. Claim closure only for the scope actually established.
A negative result is a deliverable, not a failure. **This lane does not claim S14b closed,
does not adopt anything, and changes no gate word.**

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
