# QW9_S14B_FLUX · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_S14B_FLUX/` — successor of `QW8_LEAN_S14B`
(pin `196ea91a42`) on the `S14b` spine discharge of `QW5_S14B_TRACE` (pin `109eb835dd`)
residual **R2**, second half: the ball/S² Gauss flux lemma.

Frozen criteria: `FROZEN_CRITERIA.md`, commit `b63c6d3887`, committed **alone** before any
script, Lean file, number or `.out` existed in the folder; not edited since. Decorations:
`DEPARTURES.md` (D1–D4), `SOURCES.md`. Branch `main`; pathspec-only commits through a private
index (`GIT_INDEX_FILE` in a scratch directory; the shared `.git/index` was never written).

Information only: this lane adopts nothing, writes no gate word, edits no record file and no
sibling lane. kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled (this lane
prints no footing number at all — pure mathematics on the graded shell). No network; no
fabricated number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

## 1 · The word

**R2 SECOND HALF OPEN (step: the flux / Gauss formula on the inner ball).**

Per `FROZEN_CRITERIA.md` §3 item 5, F7 (the flux lemma) is not proved, so the lane's theorem
word is **OPEN** and the failed step is named in §4 below. Everything the flux lemma consumes
that is *pure calculus and measure theory on the shell* **is** proved, and the six remaining
statements are frozen as exact `def : Prop`s (`FROZEN_CRITERIA.md` §2, F4–F8) — never axioms,
consumed by nothing.

**Per-item words**

| item | word | Lean name(s) |
|---|---|---|
| F1 — derivative of `‖·‖` at `x ≠ 0` | **PROVED** | `hasFDerivAt_norm`, `fderiv_norm_apply` |
| F2 — derivative of `y ↦ ‖y‖⁻¹ • y` | **PROVED** | `hasFDerivAt_unitVec`, `fderiv_unitVec_apply` |
| F3 — derivative of the `0`-homogeneous extension | **PROVED** | `fderiv_homog_smul`, `fderiv_homog_apply` |
| the degree-one extension `x ↦ ‖x‖ Ũ x` | **PROVED** | `fderiv_prodRadial_apply` |
| the radial cutoff `x ↦ ρ ‖x‖` | **PROVED** | `fderiv_bumpNorm_apply` |
| polar decomposition of a closed shell | **PROVED** | `integral_eq_polar_closed`, `ae_iff_closedShellQ_gradedShell` |
| the explicit cutoff and its weight | **PROVED** | `sphereBump_eq_one`, `sphereBump_eq_zero`, `sphereBump_support`, `sphereBump_weight_pos` |
| F4 — the `S²` tangential-divergence identity | **OPEN (step)** — frozen as `SphereTangentialDivergence` | — |
| F5 — the ray FTC identity | **OPEN (step)** — frozen as `RayFTC` | — |
| F6 — the flux lemma, real | **OPEN (step)** — frozen as `BallFluxReal` | — |
| F7 — the flux lemma, complex | **OPEN (step)** — frozen as `BallFlux` | — |
| F7′ — the record's product form | **OPEN (step)** — frozen as `BallFluxProduct` | — |
| F8 — the `W`-level corrected identity (R2 proper) | **OPEN (step)** — frozen as `WLevelCorrectedIdentity` | — |
| R1, R3, R4, Morawetz / light-cone, `hC1Slice` | **NOT EVALUATED** (scoped out in the criteria) | — |

## 2 · What was actually proved

Five theorems and the shell machinery, all `#print axioms`-clean:

- **`hasFDerivAt_norm`**: at `x ≠ 0`, `HasFDerivAt (fun y : X => ‖y‖) ((‖x‖)⁻¹ • innerSL ℝ x) x`,
  by `‖y‖ = √(‖y‖²)` and the chain rule from `hasStrictFDerivAt_norm_sq`.
- **`hasFDerivAt_unitVec` / `fderiv_unitVec_apply`**: the product rule on
  `(fun y => ‖y‖⁻¹) • id` gives the derivative of `y ↦ ‖y‖⁻¹ • y`; the directional form is
  `D(x) v = ‖x‖⁻¹ • v + (−(‖x‖²)⁻¹ · (‖x‖⁻¹ ⟪x,v⟫)) • x` (whose coefficient equals the clean
  `−‖x‖⁻³ ⟪x,v⟫`; the collected form is the statement of `FROZEN_CRITERIA.md` F2).
- **`fderiv_homog_smul` / `fderiv_homog_apply`**: the `0`-homogeneous extension
  `Ũ = U ∘ unitVec` has coordinate derivative `‖x‖⁻¹ (∂_j U(θ) − θ_j D_θ U(θ))` — the tangential
  gradient over the radius. This is the *only* place the tangential structure enters.
- **`fderiv_prodRadial_apply`**: `∂_j (r Ũ) = θ_j Ũ + tangGrad U θ j` — the degree-one extension
  of `U`, the vector potential whose divergence is the sphere identity's integrand.
- **`fderiv_bumpNorm_apply`**: `∂_j (ρ ∘ ‖·‖) x = (deriv ρ ‖x‖) θ_j`.
- **`integral_eq_polar_closed`**: the record's polar decomposition (`SPINE4.S14b.
  integral_euclidean_shell_iterated`) applied to a continuous function supported in a *closed*
  shell, with the passage from the closed to the open shell through `ae_iff_closedShellQ_gradedShell`
  (the two spheres `‖x‖ = a`, `‖x‖ = b` are null — `Measure.addHaar_sphere`).
- **`sphereBump_weight_pos`**: for the explicit `ContDiffBump` cutoff `ρ` (equal to `1` on
  `[5b/8, 7b/8]`, supported in `[b/2, b]`, values in `[0,1]`), the weight `∫_{b/4}^{b} r² ρ > 0`,
  by monotone interval comparison with `∫_{5b/8}^{7b/8} r² = (7b/8)³/3 − (5b/8)³/3 > 0`.

**The mathematical content of the proof is complete and is written out in §3**; what did not
close inside the lane's budget is the *Lean assembly* of that argument (§4).

## 3 · The complete argument (mathematics), and where Lean stopped

Let `h` be smooth, compactly supported in `ball 0 b`, `0 < a < b`, `ρ` the cutoff of §2, and
`W₀ = ∫_0^∞ r² ρ(r) dr > 0`.

1. **Whole-space integration by parts.** For `χ = ρ ∘ ‖·‖` and `G = ‖·‖ Ũ` (both `C¹` with
   compact support),
   `∫_X χ ∂_j G = −∫_X (∂_j χ) G`
   (`Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts.
   integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable`).
2. **Pointwise derivatives on the shell.** `∂_j G(x) = θ_j U(θ) + tangGrad U θ j` and
   `∂_j χ(x) · G(x) = r³ ρ'(r) θ_j U(θ)` at `x = rθ` (this is where the proved F2/F3 enter).
3. **Polar decomposition of both sides** (`integral_eq_polar_closed`, with the support of `χ`
   inside the closed shell `[b/4, b]`): the two sides become
   `W₀ (∫_{S²} tangGrad U θ j + ∫_{S²} U θ_j)` and `−(∫ r³ρ') ∫_{S²} U θ_j`.
4. **The radial derivative identity** `∫_0^∞ r³ ρ'(r) dr = −3 W₀`, by the fundamental theorem for
   `r ↦ r³ρ(r)` and `ρ(b/2) = ρ(b) = 0`.
5. **Hence the `S²` identity (F4):** `W₀ ∫_{S²} tangGrad U θ j = 2 W₀ ∫_{S²} U θ_j`, and dividing
   by `W₀ ≠ 0` gives `∫_{S²} (∇_T U)_j = 2 ∫_{S²} U θ_j`. No Stokes theorem on `S²` is assumed:
   the sphere divergence theorem is *derived* from the ambient integration by parts plus the
   record's polar decomposition.
6. **The ray FTC (F5)** is the one-dimensional identity
   `r² ∂_j h = d/dr(r² h θ_j) − 2 r h θ_j + r²(∂_j h − θ_j ∂_r h)` integrated over `r ∈ (0,a)`.
7. **The flux lemma (F7)** follows by writing `∫_{ball a} ∂_j h = −∫_{shell(a,b')} ∂_j h`
   (`∫_X ∂_j h = 0` for compact support, plus the record's `integral_eq_shell_add_closedBall`),
   applying the polar decomposition and the per-ray FTC, and cancelling the `2 r h θ_j` term
   against the sphere identity of step 5 applied at every radius.

**The exact Lean obligation that did not close** (`DEPARTURES.md` D1): the *continuity and
integrability assembly* of the three products of step 1 — `χ ∂_j G`, `(∂_j χ) G`, `χ G`. Each is
`C¹`/continuous away from the origin and identically zero on a neighbourhood of it (the cutoff),
but the Lean proofs of `Continuous`, of `DifferentiableAt` at the origin, and of the three
`Integrable` hypotheses (needed verbatim by the Mathlib integration-by-parts lemma) did not reach
a compiling state inside this lane's budget. Everything they consume — the derivative formulas
(F1–F3, `fderiv_prodRadial_apply`, `fderiv_bumpNorm_apply`), the support/vanishing geometry of
the cutoff, the polar decomposition, and the weight — is proved. The frozen `Prop`s F4–F8 pin the
exact statements, so the next wave resumes from a compiling base.

## 4 · Exact known answers (independent of Lean): the frozen statements are TRUE

`qw9_known_answers.py` (sympy 1.13.1, exact symbolic arithmetic — no floating point) evaluates
both sides of the frozen statements in spherical coordinates
`x = (r sinφ cosψ, r sinφ sinψ, r cosφ)`, `d³x = r² sinφ dr dφ dψ`, `dθ = sinφ dφ dψ`:

- **K1 (the flux identity, F6/F7), 7 cases, all PASS** — e.g. `h = x_1³`, `j = 1`:
  LHS `= 4πa⁵/5`, RHS `= 4πa⁵/5`; `h = x_2³`, `j = 2`, `a = 3`: both `4πa⁵/5`;
  `h = x_1²` and `h = x_1x_2`: both `0` (odd integrands).
- **K2 (the `S²` identity, F4), 12 (U, j) cases, all PASS** — the non-trivial one:
  `U = x_1³`, `j = 1`: LHS `= 8π/5`, RHS `= 8π/5` (i.e. `∫(3θ_1² − 3θ_1⁴) = 8π/5 = 2∫θ_1⁴`).
- **All five twin mutations are FALSE on the frozen cases**: T1 (`a` for `a²`) residual
  `4πa⁴(a−1)/5`; T2 (sign) residual `8πa⁵/5`; T3 (`1` for `2` in F4) residual `4π/5`;
  T4 (`θ_j` deleted) residual `4πa⁵/5`; T5 (`a³` for `a²`) residual `4πa⁵(1−a)/5`.
- `# checks failed: 0`, run ends `QW9_S14B_FLUX KNOWN ANSWERS OK` (`qw9_known_answers.out`).

So the *statements* are verified exactly and the mutations are verified false; only the Lean
formalization of F4–F8 is missing.

## 5 · Build of record

Build from source, one Lean process at a time, into an **empty** folder outside the repository;
the record's own lake build folder is off `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`.
Command of record: `python3 build_qw9.py <empty folder outside the repo>`.

- toolchain Lean `4.34.0-rc2` (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
- record modules compiled from source: **30** (the `QW5.S14bT` spine, the `QW8.S14bTr` trace
  modules, `SPINE3`/`SPINE4` `S14b`, `SOB1.Direct`/`Diag`, the fifteen `DRV1.*` modules).
- lane modules compiled from source: **2** (`QW9Flux_Norm`, `QW9Flux_Sphere`).
- axiom audit: every theorem under `QW9.S14bFlux` (24 theorems), **non-standard 0**; every printed line is
  exactly `[propext, Classical.choice, Quot.sound]`; `sorry`/`admit`/`axiom`/`native_decide`/
  `unsafe` code lines: **0**.
- twins: **5/5 fail as required**, each with an error inside the twin file; controls:
  **5/5 compile**.
- anchors: **30/30** record sources SHA-256 unchanged, before = after.
- peak child resident memory **3129.9 MiB**; wall seconds per module in `qw9_flux_build.out`
  (largest: `DRV1.Scalar` 61 s, `QW8Tr_Trace` 33 s, `S14bT_Polar` 30 s, `QW9Flux_Sphere` 29 s),
  parsed into `QW9_S14B_FLUX_results.json`.
- The run ends `QW9_S14B_FLUX BUILD OK`.

These are build and proof statistics only: no measurement, no fit, no gate number, no footing.

## 6 · Remaining open steps, named

1. **R2b (the flux lemma).** Close the continuity/integrability assembly of §3 step 1 (the three
   products `χ ∂_j G`, `(∂_j χ) G`, `χ G`): `Continuous`, `DifferentiableAt` at `0`, `Integrable`.
   With that, F4 follows from the proved pieces (`integral_eq_polar_closed`, F2/F3,
   `sphereBump_weight_pos`), F5 is a one-dimensional FTC, and F6/F7 are the shell/FTC assembly of
   §3 steps 6–7.
2. **F8 / R2 proper.** The `W`-level corrected identity: after F7, it is `core_ibp_inner_term`
   (QW5, already PROVED) plus the density/continuity packaging of `J`, `Gr`, `trA` on `W`.
3. **R1** — injectivity and dense range of `J` (unchanged from QW5/QW8: the two named
   Mathlib-level facts).
4. **R3** — `W = {u : tr u = 0}`; **R4** — the mixed-norm packaging. **Morawetz / light-cone** and
   **`hC1Slice`** unchanged, `NOT EVALUATED`.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
