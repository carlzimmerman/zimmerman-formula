# QW9_S14B_FLUX · FROZEN_CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_S14B_FLUX/`. Successor of `QW8_LEAN_S14B`
(pin `196ea91a42`, criteria `ea66d74316`) in the `S14b` spine discharge of
`QW5_S14B_TRACE` (pin `109eb835dd`) residual **R2**, **second half**.

`QW8_LEAN_S14B` closed R2's first half (the `W`-level inner-face Neumann trace `trA`) and
left the second half OPEN on exactly one piece:

> the flux (Gauss) formula on the inner ball, for a smooth compactly supported product
> (`QW8_LEAN_S14B/REPORT.md` §5): "Mathlib's divergence theorem is box-only; there is no
> divergence theorem for a ball, and no Stokes/divergence theorem on `S²`".

This file is committed ALONE, before any script, Lean file, number or build output exists in
the folder. It is not edited afterwards; any departure is recorded in `DEPARTURES.md`.

Information only: this lane adopts nothing, changes no gate word, edits no record file and no
sibling lane. kappa = 1/2, the share 5.41 and L* stay FITTED; footings never pooled (this lane
prints no footing number at all — it is pure mathematics on the graded shell). No network; no
fabricated number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.

## 1 · The frozen question

Objects (record, read-only): `QW5.S14bT.X = EuclideanSpace ℝ (Fin 3)`,
`SmoothShell b` (complex-valued `C^∞` functions with `tsupport ⊆ ball 0 b`), `gradedShell a b`,
`shellMeasure a b`, `gradVec`, `W a b`, `GradImage a b`, `toW`, `denseRange_toW`, `Gr`,
`Jinc`, `trA` (QW8), `core_ibp_inner_term`, `integral_eq_shell_add_closedBall`,
`integral_euclidean_shell_iterated`, `hasDerivAt_on_ray`; Mathlib pin
`85e3a25e006c35636f0e53b0e9296caca2685bc0`, toolchain Lean `4.34.0-rc2`.

**Q (the flux lemma, `0 < a < b`, `j : Fin 3`).** For every complex-valued `C^∞` `h` with
`tsupport h ⊆ ball 0 b`,

```
∫ x in closedBall (0 : X) a, fderiv ℝ h x (EuclideanSpace.single j 1)
  = a ^ 2 * ∫ θ : sphere (0 : X) 1, h (a • (θ : X)) * (θ : X) j
```

— i.e. `∫_{ball} ∂_j h = a² ∫_{S²} h(a·) θ_j`, the divergence theorem for a ball in flux form.
The record's own instance is the product form: for `u φ : SmoothShell b`,
`∫_{closedBall a} ∂_j (u·φ) = a² ∫_{S²} u(aθ) φ(aθ) θ_j dθ` (`QW8_LEAN_S14B/REPORT.md` §5,
verbatim).

**Q2 (R2's second half proper, the `W`-level corrected identity).** For every `x : W a b`,
every core `φ : SmoothShell b` and every `j : Fin 3`,

```
∫ y in gradedShell a b, (Jinc ha hab x) y * fderiv ℝ φ.1 y (single j 1)
  = − ∫ y in gradedShell a b, (Gr a b x) y j * φ.1 y
    − a ^ 2 * ∫ θ : sphere (0 : X) 1, (trA ha hab x) θ * φ.1 (a • (θ : X)) * (θ : X) j
```

(the exact form named in `QW8_LEAN_S14B/REPORT.md` §5; the inner-face term is QW4_S14B_DOMAIN
C6's natural Neumann term, absent from the frozen `HasWeakGradient`).

Scoped out deliberately, with the reason stated in `REPORT.md` (not silently dropped):

- **R1** (injectivity and dense range of `J`) — unchanged from QW5/QW8, `NOT EVALUATED`.
- **R3** (`W = {u : tr u = 0}`), **R4** (mixed-norm packaging) — unchanged, `NOT EVALUATED`.
- the Morawetz / light-cone leg and `hC1Slice` — unchanged, `NOT EVALUATED`.

## 2 · The frozen Lean statements

Namespace `QW9.S14bFlux`, importing `QW5.S14bT` (byte-identical, read-only) and
`QW8.S14bTr` (byte-identical, read-only). `X = EuclideanSpace ℝ (Fin 3)`.

**F1 — the derivative of the norm off the origin.**
```
theorem hasFDerivAt_norm {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => ‖y‖) ((‖x‖)⁻¹ • innerSL ℝ x) x
```

**F2 — the derivative of the unit-vector field `x ↦ ‖x‖⁻¹ • x` off the origin.**
```
theorem hasFDerivAt_unitVec {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => (‖y‖)⁻¹ • y)
      ((‖x‖)⁻¹ • ContinuousLinearMap.id ℝ X - (‖x‖)⁻³ • (innerSL ℝ x).smulRight x) x
```

**F3 — the derivative of the `0`-homogeneous extension is the tangential gradient over `r`.**
With `θ = ‖x‖⁻¹ • x`, `r = ‖x‖`, for `U : X → ℝ` differentiable at `θ`:
```
theorem fderiv_homog_apply {U : X → ℝ} {x : X} (hx : x ≠ 0) (j : Fin 3) :
    fderiv ℝ (fun y : X => U ((‖y‖)⁻¹ • y)) x (EuclideanSpace.single j 1)
      = (‖x‖)⁻¹ * (fderiv ℝ U (‖x‖⁻¹ • x) (EuclideanSpace.single j 1)
          - (‖x‖⁻¹ • x : X) j * fderiv ℝ U (‖x‖⁻¹ • x) (‖x‖⁻¹ • x))
```

**F4 — the sphere tangential-divergence identity (the `S²` Gauss lemma).**
```
theorem sphere_tangential_divergence {U : X → ℝ} (hU : ContDiff ℝ ∞ U)
    (hs : tsupport U ⊆ ball (0 : X) b) (hb : 0 < b) (j : Fin 3) :
    ∫ θ : sphere (0 : X) 1,
        (fderiv ℝ U (θ : X) (EuclideanSpace.single j 1)
          - (θ : X) j * fderiv ℝ U (θ : X) (θ : X)) ∂(volume : Measure X).toSphere
      = 2 * ∫ θ : sphere (0 : X) 1, U (θ : X) * (θ : X) j ∂(volume : Measure X).toSphere
```
Proved by the `0`-homogeneous extension, the record's shell polar decomposition, and the
whole-space integration by parts — **no** Stokes theorem on `S²` is assumed.

**F5 — the one-dimensional identity along a ray.** For `C^∞` `h` supported in `ball 0 b`,
`0 < a < b`, `θ : sphere 0 1`:
```
theorem ray_ftc {h : X → ℂ} (hh : ContDiff ℝ ∞ h) (hs : tsupport h ⊆ ball (0 : X) b)
    (ha : 0 < a) (hab : a < b) (θ : sphere (0 : X) 1) (j : Fin 3) :
    ∫ r in (0:ℝ)..a, r ^ 2 * fderiv ℝ h (r • (θ : X)) (EuclideanSpace.single j 1)
      = a ^ 2 * (h (a • (θ : X)) * (θ : X) j)
        - ∫ r in (0:ℝ)..a, 2 * r * h (r • (θ : X)) * (θ : X) j
        + ∫ r in (0:ℝ)..a, r ^ 2 * (fderiv ℝ h (r • (θ : X)) (EuclideanSpace.single j 1)
            - (θ : X) j * fderiv ℝ h (r • (θ : X)) (θ : X))
```

**F6 — the flux lemma, real-valued integrand.**
```
theorem ball_flux_real {h : X → ℝ} (hh : ContDiff ℝ ∞ h) (hs : tsupport h ⊆ ball (0 : X) b)
    (ha : 0 < a) (hab : a < b) (j : Fin 3) :
    ∫ x in closedBall (0 : X) a, fderiv ℝ h x (EuclideanSpace.single j 1)
      = a ^ 2 * ∫ θ : sphere (0 : X) 1, h (a • (θ : X)) * (θ : X) j
          ∂(volume : Measure X).toSphere
```

**F7 — the flux lemma, complex-valued (the record's core) and the product form.**
```
theorem ball_flux {h : X → ℂ} (hh : ContDiff ℝ ∞ h) (hs : tsupport h ⊆ ball (0 : X) b)
    (ha : 0 < a) (hab : a < b) (j : Fin 3) :
    ∫ x in closedBall (0 : X) a, fderiv ℝ h x (EuclideanSpace.single j 1)
      = a ^ 2 * ∫ θ : sphere (0 : X) 1, h (a • (θ : X)) * (θ : X) j
          ∂(volume : Measure X).toSphere

theorem ball_flux_product (ha : 0 < a) (hab : a < b) (u φ : SmoothShell b) (j : Fin 3) :
    ∫ x in closedBall (0 : X) a, fderiv ℝ (fun y => u.1 y * φ.1 y) x
        (EuclideanSpace.single j 1)
      = a ^ 2 * ∫ θ : sphere (0 : X) 1, u.1 (a • (θ : X)) * φ.1 (a • (θ : X)) * (θ : X) j
```
and, as the frozen corollary that the record's `core_ibp_inner_term` consumes,
```
theorem core_ibp_inner_term_flux (ha : 0 < a) (hab : a < b) (u φ : SmoothShell b) (j : Fin 3) :
    (∫ x in gradedShell a b, u.1 x * fderiv ℝ φ.1 x (EuclideanSpace.single j 1))
      = -(∫ x in gradedShell a b, fderiv ℝ u.1 x (EuclideanSpace.single j 1) * φ.1 x)
        - a ^ 2 * ∫ θ : sphere (0 : X) 1,
            u.1 (a • (θ : X)) * φ.1 (a • (θ : X)) * (θ : X) j
```

**F8 — Q2, the `W`-level corrected identity** (the statement printed in §1).

**F9 — non-vacuity and known answers.** (a) `SmoothShell b` is inhabited for `0 < b`, and the
hypothesis set of F1–F7 is inhabited (`0 < a < b` is satisfiable); (b) an explicit witness
whose `W`-level trace is nonzero exists (QW8's `innerWitness`, reused); (c) exact
known-answer checks of the frozen statement for polynomial `h` on balls, computed in exact
rational/symbolic arithmetic by a committed Python script (`qw9_known_answers.py`,
`qw9_known_answers.out`): the flux identity, and the four mutated forms of the twins, are
evaluated exactly; the identity must hold and each mutated form must fail on at least one
frozen case.

## 3 · Words and decision order

Words are the house words, exactly: **PROVED (scope)** / **PROVED MODULO `<named step>`** /
**PARTIAL** / **OPEN (step)** / **REFUTED** / **STATEMENT FALSE** / **NOT EVALUATED**.

Decision order, applied without discretion:

1. Any non-standard axiom, any `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/
   `implemented_by` code line, any twin that compiles, any control that fails, any record
   anchor changed, or a build that exits non-zero in a lane module ⇒ the lane's theorem word
   is **OPEN** and the failing item is the first kill, printed by name.
2. F1–F7 all proved, 0 sorry, standard axioms only, twins 5/5 fail and controls 5/5 compile,
   `qw9_known_answers.py` PASS ⇒ **R2 SECOND HALF CLOSED (scope: F1–F7, the ball/S² Gauss
   flux lemma)**.
3. Additionally F8 proved on the same terms ⇒ the lane's word is **R2 SECOND HALF CLOSED
   (scope: F1–F8, the `W`-level corrected identity — `QW5_S14B_TRACE` residual R2 in full)**.
4. F7 proved but F8 not reduced to at most one named hypothesis ⇒ **PARTIAL (scope: flux lemma
   PROVED; `W`-level identity PROVED MODULO `<named step>`)**.
5. F7 not proved ⇒ **OPEN (step)** with the failed step named. A frozen statement that is
   false as frozen ⇒ **STATEMENT FALSE**, with the exact correction proved and printed.
6. R1, R3, R4, the Morawetz/light-cone leg and `hC1Slice` are **NOT EVALUATED** (scoped out in
   §1); no gate word moves in any case.

## 4 · Controls and content-failing twins (frozen)

Each twin is a copy of one frozen statement with one mutation; each twin must FAIL to compile
with an error **inside the twin file** (not an import error). Each control is the same file
with the mutation undone and must COMPILE. Frozen mutations:

| # | twin file | mutation (must fail, and must be false on the frozen known-answer case) |
|---|---|---|
| T1 | `QW9_T1_flux_wrong_power.lean` | F7 with `a` in place of `a ^ 2` |
| T2 | `QW9_T2_flux_sign.lean` | F7 with the right-hand side negated |
| T3 | `QW9_T3_sphere_constant.lean` | F4 with the constant `1` in place of `2` |
| T4 | `QW9_T4_flux_no_weight.lean` | F7 with `(θ : X) j` deleted from the sphere integrand |
| T5 | `QW9_T5_flux_cubed.lean` | F7 with `a ^ 3` in place of `a ^ 2` |

Controls `QW9_C1..C5.lean` are the same five files with the mutation undone; they must compile.

## 5 · Build of record

From source, one Lean process at a time, into an **empty** folder outside the repository, with
the record's own lake build folder removed from `LEAN_PATH`; `LEAN_NUM_THREADS=2`;
`nice -n 10`. Command of record: `python3 build_qw9.py <empty folder outside the repo>`.
Captures: `qw9_flux_build.out`, `qw9_flux_axioms.out`, `qw9_flux_twins.out`,
`qw9_flux_anchors.out`, `qw9_known_answers.out`; results `QW9_S14B_FLUX_results.json`, every
number parsed from the captures by a committed script. `#print axioms` over every theorem
under `QW9.S14bFlux`; the run ends with `QW9_S14B_FLUX BUILD OK` only if every item holds.
Peak child resident memory in the report.

## 6 · Invariants

- No record file, no sibling lane, no lakefile, no root `ELV1.lean`, no `DRV1` file is edited;
  the lane writes only inside its own folder (scratch in `_scratch/`, not committed).
- kappa = 1/2, the share 5.41 and L* FITTED; footings never pooled; this lane prints no
  footing number at all (pure mathematics on the graded shell).
- Adopts nothing; changes no gate word; no network; no fabricated number; no absolute repo
  path in any committed output.
- Every deliverable file ends with the termination line:
  `qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
  nothing; changes no gate word.`

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
