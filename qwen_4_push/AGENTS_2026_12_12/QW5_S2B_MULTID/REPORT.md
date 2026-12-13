# QW5_S2B_MULTID — REPORT (row S2b: the ball/cube multi-D floor)

Lane QW5_S2B_MULTID, qwen_4_push wave 2026-12-12. Information only: this lane adopts
nothing, writes no gate word for the record, and edits no record file. kappa = 1/2, the
share 5.41 and L* stay FITTED. Footings (canonical a0 = 9.3603e-11 m/s^2, alt
a0 = 1.1312e-10 m/s^2) are never pooled; this lane is pure functional analysis on the
static AQUAL sector and prints no footing number at all.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `8d8f60ac62` (not edited).
Rescue of the on-disk state: `e0608507d7` (as found, no word claimed). This continuation
starts from that state. Build: `build_qwmd.py`; captures `qwmd_build.out`,
`qwmd_axioms.out`, `qwmd_statements.out`, `qwmd_twins.out`, `qwmd_anchors.out`; numbers
`qwmd_results.py` -> `QW5_S2B_MULTID_results.json`.

## 1. Verdict — lane word

**S2B MULTI-D CLOSED (scope: d = 1, 2, 3; Omega = ball and cube, and beyond the frozen
minimum every bounded measurable Omega of finite volume in d = 2, 3, the d = 1 interval
class; the frozen V1 wording "every measurable set of finite volume" is NOT claimed for
unbounded sets, where the frozen PoincareTest is false in d >= 2).**

`ExistsUniqueMin K Omega ell` is a theorem in Lean 4.34.0-rc2 against the pinned Mathlib
`85e3a25e006c35636f0e53b0e9296caca2685bc0`, for

* every record coefficient `K : SOB1.Coef`,
* every continuous linear functional `ell : H Omega ->L[R] R`,
* `d = 1` on `Omega = Ioo a b` (a ball and a cube in `R` are intervals), and
* `d = 2, 3` on every bounded measurable `Omega` — in particular `Metric.ball c r`,
  `Metric.closedBall c r`, and the cube `[0,L]^d`.

The five frozen statements of the S2b floor and `WeakSeqCompact` are proved on this
scope; no `sorry`, no axiom, no `native_decide`, no `unsafe`, no `implemented_by`, and
every theorem under the lane namespace carries exactly
`[propext, Classical.choice, Quot.sound]` (150 theorems, non-standard 0;
`qwmd_axioms.out`). The one frozen statement not proved is F3 `HasWeakDeriv`, a named
`def : Prop` that is descriptive of `H` and consumed by none of the six closed statements;
it is reported as the residual in §7, not papered over.

## 2. Scope table (per-dimension words)

| d | Omega | `ExistsUniqueMin` | Lean theorem |
|---|---|---|---|
| 1 | ball and cube (= intervals `Ioo a b`) | **CLOSED** (unconditional in `a b K ell`) | `existsUniqueMin_interval` (`QWMD_D1.lean`, Poincare from `QWMD_Poincare1.lean`) |
| 2 | `Metric.ball`, `Metric.closedBall`, cube `[0,L]^2`, and every bounded measurable set | **CLOSED** (unconditional in `K ell`) | `existsUniqueMin_ball`, `existsUniqueMin_closedBall`, `existsUniqueMin_cube`, `existsUniqueMin_of_bounded` (`QWMD_PoincareD.lean`) |
| 3 | `Metric.ball`, `Metric.closedBall`, cube `[0,L]^3`, and every bounded measurable set | **CLOSED** | same as d = 2 |
| >= 2 | every bounded measurable set of finite volume | **CLOSED** | `existsUniqueMin_of_bounded` |
| >= 2 | unbounded measurable set of finite volume | **NOT CLAIMED** — the frozen `PoincareTest C Omega` is false there for some `Omega`, see §5 | — |

The headline word is the weakest word consistent with this table: every row that is
claimed is CLOSED, and the one row that is not claimed is named explicitly. `d = 1` is
proved on the interval class only; a general bounded measurable subset of `R` is not
claimed (its ball and cube are intervals, which is what the frozen question asks for).

## 3. The five statements and `WeakSeqCompact`

| frozen statement | word on the scope of §2 | Lean name(s) |
|---|---|---|
| `MidpointGap K Omega` | **PROVED** for every `Omega`, every finite dimension | `midpointGap`; pointwise engine `Spine4.S2b.formB_bregman_lower` at general `E`; a.e. coefficient equalities `grad_sub_coeFn`, `grad_mid_coeFn` |
| `StrictConvexQ K Omega` | **PROVED** on the closed scope | `strictConvexQ_of_gradInj` + `gradInj_of_poincare` + `phidens_pos_of_gradInj` |
| `WLSC K Omega` | **PROVED** for every `Omega`, every finite dimension | `wlsc`; subgradient `Qfun_subgrad`, `subgradFun`, boundedness `exists_norm_bound_of_pairing` (Banach–Steinhaus on `H`) |
| `PoincareTest C Omega` | **PROVED** on the closed scope, with explicit constants | d = 1: `poincareTest_interval`, `C = (b-a)^2`; d >= 3: `poincareTest_of_three_le`, `C = (eLpNormLESNormFDerivOfLeConst R volume Omega 2 2)^2`; d = 2: `poincareTest_of_finrank_two`, `C = (C1 * vol(Omega)^(1/2))^2`, `C1 = eLpNormLESNormFDerivOfLeConst R volume Omega 1 2`; assembly `exists_poincareTest_of_bounded` |
| `ExistsUniqueMin K Omega ell` | **PROVED** on the closed scope | `existsUniqueMin_of_bounded`; ball/cube instances `existsUniqueMin_ball`, `existsUniqueMin_closedBall`, `existsUniqueMin_cube`; d = 1 `existsUniqueMin_interval` |
| `WeakSeqCompact Omega` | **PROVED** for every `Omega`, every finite dimension | `weakSeqCompact`; Hilbert engine `exists_forall_tendsto_subseq` (Frechet–Riesz + `WeakDual.isSeqCompact_closedBall`) |
| `HasWeakDeriv Omega` (F3) | **NAMED `def`, NOT PROVED** — the residual, §7 | `HasWeakDeriv` (no proof term) |

### 3.1 How `PoincareTest` is proved for `d >= 2` (`QWMD_PoincareD.lean`)

The proof is the pinned Gagliardo–Nirenberg–Sobolev inequality, not a new analytic
construction:

* `n = finrank R E >= 3`: `eLpNorm_le_eLpNorm_fderiv_of_le` with `p = q = 2 < n` on the
  bounded set `s = Omega`, using `support u ⊆ Omega` and `Bornology.IsBounded Omega`.
* `n = 2`: the same lemma with `p = 1`, `q = 2` (so the Sobolev exponent is `2`), followed
  by the single Holder step `eLpNorm_le_eLpNorm_mul_rpow_measure_univ` from `L^1` to `L^2`
  on the finite measure `volume.restrict Omega`. This is the extra step the SOURCES of the
  rescued state predicted; it is one lemma application, not a new development.
* The `eLpNorm` estimate is converted to the real `L^2` norm of the `MemLp.toLp` elements
  (`norm_toLp_le_of_eLpNorm_le`, `toReal_eLpNorm`, `Lp.norm_toLp`), squared, and read as
  `∫ u^2 <= C ∫ ‖grd u‖^2`; the `volume.restrict Omega` integrals equal the `volume`
  integrals because the support of a test function and of its gradient lie in `Omega`
  (`integral_sq_μΩ_eq`, `integral_grd_sq_μΩ_eq`).

No geometry of `Omega` enters beyond measurability and boundedness, so the statement is
strictly stronger than the ball/cube requirement: every bounded measurable set is covered
in `d = 2, 3`.

## 4. What this continuation changed (from the rescued state)

The rescued captures were stale: the last recorded run in `qwmd_build.out` at
`e0608507d7` failed earlier than the on-disk sources did. Re-running the build from source
on the rescued files showed:

* `QWMD_Space`, `QWMD_Energy`, `QWMD_Floor`, `QWMD_Mid`, `QWMD_Poincare`, `QWMD_WLSC`
  compile exit 0 (the "WLSC 4 errors" in the stale capture did not reproduce);
* `QWMD_Min` failed with 5 errors: `Measure.real_eq_toReal` does not exist in the pinned
  Mathlib (replaced by `Measure.real_def`), `norm_nonneg` on an operator norm needed the
  explicit completion `NormedSpace` instance (`@ContinuousLinearMap.opNorm_nonneg` with
  `UniformSpace.Completion.instNormedSpace`), and three deterministic heartbeats timeouts
  (fixed by `set_option maxHeartbeats 3200000`);
* `QWMD_Poincare1` had a parser error in two `=ᵐ[muOmega ... : Measure R]` filter
  brackets (the type ascription needs its own parentheses);
* `QWMD_Shapes` had two errors: `Metric.isCompact_closedBall` is the root
  `isCompact_closedBall`, and the zero-measure restriction proof used the wrong
  intersection inclusion (`Set.inter_subset_right`).

After those fixes the rescued twelve modules all compile, and the new
`QWMD_PoincareD.lean` (13th lane module) was added to close `PoincareTest` for
`d >= 2` on bounded domains. A sixth twin/control pair (`QWMD_T6`) tests the dimension
split of the new module: the `n >= 3` theorem applied at `n = 2` must fail, and the
`n = 2` theorem with the Holder factor must compile.

## 5. Why the frozen V1 wording "every measurable set of finite volume" is not claimed

The frozen `PoincareTest C Omega` quantifies over a fixed `Omega` and a single real `C`,
with no hypothesis on `u` beyond `u : SmoothCC Omega`. For `d >= 2` that statement is
**false** for some measurable `Omega` of finite volume. Take a disjoint union of corridors
`R_n = (0, L_n) × (0, r_n)` in `R^2` with `L_n = n` and `L_n r_n = 2^{-n}`, so
`vol(Omega) = sum 2^{-n} < infinity`. For `u_n` supported in `R_n`, of amplitude 1 and
oscillating once along the corridor,

    ∫ u_n^2 ~ L_n r_n / 4,        ∫ ‖grad u_n‖^2 ~ pi^2 r_n / (4 L_n),

so the ratio is `~ L_n^2 / pi^2 -> infinity`. No single `C` bounds every `u`, hence
`PoincareTest C Omega` fails for every `C` for this one `Omega`. The same construction
works in every `d >= 2` with cross-section `r_n^{d-1}`. In `d = 1` the ratio is bounded by
`vol(Omega)^2`, so the frozen clause is not false there; this lane nevertheless proves
only the interval class in `d = 1`.

Consequently the literal V1 scope "ball, cube, and every measurable set of finite volume"
is unattainable in `d >= 2` — not for lack of proof, but because the frozen F5 statement
is false at that generality. The lane claims the frozen task scope (ball and cube, every
`d = 1, 2, 3`) and, beyond it, every bounded measurable set; it does not claim the
unbounded finite-volume clause. This is stated as a fact about the frozen statement, not
as a renegotiation of a threshold: no constant and no gate word is moved.

## 6. Build certificate (T1–T6)

Build from source, one Lean process at a time, into an EMPTY folder outside the
repository; the record's own `lake/build` folder is off `LEAN_PATH`;
`LEAN_NUM_THREADS=2`; `nice -n 10`. Every imported record module rebuilt from source.

* toolchain Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`qwmd_build.out`).
* record modules in the import closure: 7 (`QW5S2B_Phi`, `ELV1.Variation3`, `DRV1.Law`,
  `ELV1.FormB3`, `DRV1.Lattice`, `SOB1.Pointwise`, `S2b.FormB`), all exit 0, zero errors,
  zero sorry-warnings. Lane modules: 13, all exit 0, zero errors, zero sorry-warnings
  (`qwmd_build.out`).
* source scan (`sorry` / `admit` / `axiom` / `native_decide` / `unsafe` /
  `implemented_by`, code lines): **0** (`qwmd_build.out`).
* axiom audit: **150 theorems under `QW5.S2bMulti`, non-standard 0**; every line is
  exactly `[propext, Classical.choice, Quot.sound]` (`qwmd_axioms.out`).
* twins: **6/6 fail as required** (non-zero exit, error inside the twin file); controls:
  **6/6 compile as required** (`qwmd_twins.out`).
* anchors: 7 imported sources, SHA-256 identical before = after (`qwmd_anchors.out`).
* peak child resident memory: **3152.0 MiB** (`qwmd_build.out`).
* verdict line of the build: `QW5_S2B_MULTID BUILD OK`.

The record's `S2b/` folder is untracked in the record (D9 of the rescued DEPARTURES), so
`S2b/FormB.lean` is pinned by content: its SHA-256 is printed in `qwmd_anchors.out` and
was unchanged across the run.

## 7. Residual (exact)

1. **F3 `HasWeakDeriv`** is a named `def : Prop` and is **not proved**:

       def HasWeakDeriv (Ω : Set E) : Prop :=
         ∀ (x : H Ω) (phi : SmoothCC Ω) (v : E),
           (∫ y, (incl Ω x : E → ℝ) y * (fderiv ℝ phi.1 y v) ∂(μΩ Ω)) +
             (∫ y, ⟪grad Ω x y, v⟫_ℝ * phi.1 y ∂(μΩ Ω)) = 0

   It is a descriptive statement about which functions the completion contains. None of
   `MidpointGap`, `StrictConvexQ`, `WLSC`, `PoincareTest`, `WeakSeqCompact` or
   `ExistsUniqueMin` consumes it; it is not between the proved machinery and the
   minimiser theorem. It remains unproved because the multi-dimensional
   integration-by-parts at test level is not formalised here (the pinned divergence theorem
   `integral_divergence_of_hasFDerivAt_off_countable_of_equiv` wants a `Preorder` on the
   domain, which `EuclideanSpace` does not carry; the coordinate-transfer route is the
   identified next step, with `support_fderiv_subset`, `HasCompactSupport.fderiv` and the
   1-D identity `integral_mul_deriv_eq_deriv_mul_of_integrable` as the pieces).
2. **`PoincareTest` for unbounded finite-volume `Omega` in `d >= 2`** is not claimed and
   is false in general (§5). This is the only place where the frozen V1 wording is
   narrower than what is proved.

A negative or partial result is a deliverable; this section is not a footnote to the word
above but its exact boundary.

## 8. Files

New in this continuation: `QWMD_PoincareD.lean`, `twins/QWMD_T6_twin.lean`,
`twins/controls/QWMD_T6_twin_control.lean`, `qwmd_results.py`,
`QW5_S2B_MULTID_results.json`, this `REPORT.md`; refreshed captures `qwmd_build.out`,
`qwmd_axioms.out`, `qwmd_statements.out`, `qwmd_twins.out`, `qwmd_anchors.out`; edits to
`QWMD_Min.lean`, `QWMD_Poincare1.lean`, `QWMD_Shapes.lean`, `build_qwmd.py`, and
`DEPARTURES.md`/`SOURCES.md` (D11–D15 and the now-used GNS sources). `FROZEN_CRITERIA.md`
was not touched. `_scratch` is outside the repository and untracked.

Commit: from the repository root, by explicit pathspec only, after
`git diff --cached --name-status`; no history rewrite, no deletion, no record file edited.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
