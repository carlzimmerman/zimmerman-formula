# QW4_S2B_WEAK REPORT — row S2b (SPINE4): estimate-level weak existence for form B AQUAL

Carl's decision (2026-12-11). Information only: this lane adopts nothing, changes no gate word,
and edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED. Footings (canonical
a0 = 9.3603e-11 m/s², alt a0 = 1.1312e-10 m/s²) are never pooled; this lane contains no footing
numbers at all — it is pure mathematics on the static AQUAL sector.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `4b64143650` and not edited.
Build: `build_qw4s2b.py`; captured in `qw4_s2b_build.out`, `qw4_s2b_axioms.out`,
`qw4_s2b_twins.out`, `qw4_s2b_anchors.out`.

## 1. Verdict (lane words, scope only where established)

The floor deliverable is delivered: the named list **O1–O9** of what Mathlib lacks is in §5.
The frozen estimate-level theorems were formalized; T6 and T7 are literally false as frozen and
are reported as such (proofs in Lean), then proved with their minimal corrected hypotheses.

| criterion | word | Lean name |
|---|---|---|
| T1 1-D Poincare–Wirtinger, constant `(b-a)^2` | **PROVED** (scope: `u : ℝ → ℝ`, `ContDiff ℝ 1 u`, `a < b`; spectral constant not claimed) | `QW4.S2bWeak.pw1d_explicit` |
| T2 growth `(t/2)` vs `(t/8)` factor | **PROVED** (scope: `a > 0`, `t ≥ 0`) | `QW4.S2bWeak.growth_half_eighth` |
| T3 Bregman growth control | **PROVED** (scope: arbitrary measure space, `p q` a.e. strongly measurable, exact Bregman density integrable) | `QW4.S2bWeak.bregman_growth_control` |
| T4 splitting at `|q| = a0` | **PROVED** (scope: integral level; no `L^p` quotient norms) | `QW4.S2bWeak.split_bounds` |
| T5 integrated midpoint gap | **PROVED** (scope: pointwise gap of `S2b/FormB.lean` integrated; exact growth density, no outer exponent) | `QW4.S2bWeak.midpoint_integrated` |
| T6 mass-Cauchy mechanism | **STATEMENT FALSE** as frozen (missing `0 ≤ Mnm`, witness `frozen_T6_counterexample`); **PROVED** with the necessary nonnegativity hypothesis added (D1) | `QW4.S2bWeak.mass_cauchy` |
| T7 a.e. uniqueness | **STATEMENT FALSE** as frozen (admissibility direction reversed, witness `frozen_T7_counterexample`); **PROVED** with the midpoint-minimality direction `(E1+E2)/2 ≤ Emid` (D2) | `QW4.S2bWeak.minimizer_unique_ae` |
| T8 radial profile bijection | **PROVED** (scope: `d` and explicit `dInv` on `[0,∞)`; the full radial reference needs flux identity O8) | `radFlux_zero`, `radFlux_strictMonoOn`, `radFlux_mapsTo`, `radFluxInv_left_inv`, `radFlux_right_inv`, `radFluxInv_strictMonoOn`, `radFlux_surjOn` |
| stretch S1 Hölder chain | **OPEN** (blocker: `eLpNorm`/Holder packing for `L² ∩ L^{3/2}` not developed this wave) | — |
| stretch S2 box Poincare–Wirtinger for `C^1` | **OPEN** (blocker: iterated 1-D tower + Fubini assembly on coordinate boxes not developed this wave) | — |
| S2b existence + uniqueness on `R^3` with no named Prop | **OPEN** (named steps O1–O4; the record's `SOB1.GL.PoincareWirtinger` remains a hypothesis) | — |

Row S2b of the gravity spine stays OPEN. This lane writes no gate word for the record and claims
closure only for the scopes in the table.

## 2. What changed relative to the frozen statement (see DEPARTURES.md)

The frozen criteria are not edited. Two frozen T-statements do not force their conclusions:

- **T6.** The frozen hypothesis list omits nonnegativity of the mass sequence. Counterexample
  (`frozen_T6_counterexample`, standard axioms): `En = Mid = 0`, `Mnm = -1`, `C = 1`, `i = 0`
  satisfies `C Mnm ≤ (En+Em)/2 - Mid` and `i ≤ Mid` and `En → i`, but `Mnm ↛ 0`. The proved
  theorem adds `∀ n m, 0 ≤ Mnm n m` (D1).
- **T7.** The frozen admissibility direction `Emid ≤ (E1+E2)/2` points the wrong way. The
  midpoint-minimality input that the uniqueness argument uses is `(E1+E2)/2 ≤ Emid`.
  Counterexample (`frozen_T7_counterexample`): on the Dirac measure at `Unit`, `q1 = 1`,
  `q2 = 0`, `C = 1`, `E1 = E2 = 0`, `Emid = -1` satisfies every frozen hypothesis
  (`1·(1/2) ≤ 1`, `-1 ≤ 0`), but `q1 ≠ q2` a.e. (D2).

This is the same mid-point bookkeeping as in the paper proof: the minimizing sequence has
`I(midpoint) ≥ inf`, i.e. the midpoint energy is *above* the endpoint average when endpoints are
minimizers. T6 already carries that direction (`i ≤ Mid`); T7's frozen text flipped it.

## 3. What the Lean build certifies

Build from source, one Lean process at a time, into an empty folder outside the repository; the
record's own lake build folder is off `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`.

- toolchain: Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`);
  Mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
- record modules compiled from source: `ELV1.Variation3`, `DRV1.Law`, `ELV1.FormB3`,
  `DRV1.Lattice`, `SOB1.Pointwise`, `S2b.FormB` — all exit 0, zero sorry warnings.
- lane modules compiled from source: `QW4S2B_Alg`, `QW4S2B_Energy`, `QW4S2B_PW`,
  `QW4S2B_Witness`, `QW4S2B_FrozenCounterexamples` — all exit 0, zero sorry warnings.
- axiom audit: **35 theorems under `QW4.S2bWeak`, non-standard 0**; every line is exactly
  `[propext, Classical.choice, Quot.sound]` (`qw4_s2b_axioms.out`).
- source scan: 0 lines with `sorry / admit / axiom / native_decide / unsafe / implemented_by`.
- twins: **5/5 fail as required** (W1–W5, each with a Type mismatch inside the twin file);
  controls: **5/5 compile** (`qw4_s2b_twins.out`).
- anchors: 6 record sources in the import closure, SHA-256 identical before and after
  (`qw4_s2b_anchors.out`). `S2b/FormB.lean` is an untracked worktree file at read time
  (SHA-256 `7eb306…18b5b`); the anchor is taken over those exact bytes, so the certificate is
  tied to the source actually compiled.
- peak child resident memory: **3127.5 MiB**.
- run ends `QW4_S2B_WEAK BUILD OK` (`qw4_s2b_build.out`).

Witnesses for every frozen hypothesis set: `QW4S2B_Witness.lean` exhibits concrete data
(Dirac measure on `Unit`, `K = (1,1)`, constants), and `qw4s2b_math.py` exercises the same
statements with exact rationals on intervals. No frozen statement is vacuous.

### Scratch audit (prior session's files)

The prior session's `_scratch/QW4S2B_Alg.lean` does **not** compile: `by_concontra` is a typo for
`by_contra`; `Real.sqrt_eq_iff_sq_eq` is not a Mathlib name; the section variables `{c a : ℝ}`
are implicit so `radFlux c a 0` is mis-elaborated; and the quarter-bound identity
`t^3(3t+4a)/(64((a+t/4)(a+t)))` is wrong (the exact difference is
`3 t^4/(256((a+t/4)(a+t)))`). Those files were scratch, not deliverables; the corrected module is
the committed `QW4S2B_Alg.lean` (quarter bound derived from `growth_half_eighth` twice). The
prior `_scratch_math.out` was also stale relative to `qw4s2b_math.py` (it printed mutant RHS 24
where the script computes 576); the committed `qw4_s2b_math.out` is from the rerun, and the
script's `assert` lines cover every exact claim.

## 4. The proofs, in one line each

- **T1** (`QW4S2B_PW.lean`): `v = u - mean`, `w x = ∫_a^x v`, mean-zero `v`; integration by
  parts gives `∫ v² = -∫ w v'`; Cauchy–Schwarz (proved from the `L²` inner product, because
  Mathlib has no integral C-S lemma) gives `∫v² ≤ √(∫w²)√(∫v'²)`; the pointwise sup bound
  `|w| ≤ ∫|v|` and C-S on `(|v|, 1)` give `∫w² ≤ (b-a)²∫v²`. Division by `∫v²` yields
  `∫v² ≤ (b-a)²∫v'²`. No spectral constant is claimed.
- **T2/T8** (`QW4S2B_Alg.lean`): explicit difference identities; `growth_quarter_sixtyfourth`
  is derived by applying `growth_half_eighth` twice. The radial inverse solves
  `2c t² = a² s (a+t)` by the positive root, with both inverse identities and strict monotonicity
  on `[0,∞)`.
- **T3/T5** (`QW4S2B_Energy.lean`): the frozen pointwise inequalities
  `formB_bregman_lower` and `formB_midpoint_gap` are multiplied by the growth comparison and then
  integrated; a shared lemma (`integrable_of_pos_mul_le`) turns a positive multiple bound into
  integrability plus the integrated inequality. This is where the exact `|∇u|³/(a0+|∇u|)`
  density is kept; at no point is an outer exponent `2/3` dropped (the SPINE3 defect is not
  inherited).
- **T4** (`QW4S2B_Energy.lean`): `‖q‖ ≤ a0` gives `1 ≤ 2a0/(a0+‖q‖)`; `a0 < ‖q‖` gives
  `‖q‖³/(2‖q‖) ≤ ‖q‖³/(a0+‖q‖)`; integrating over the two indicator pieces
  (NullMeasurableSet sets, since `q` is only a.e. strongly measurable) yields the two integral
  bounds and the decomposition `q = q·1_{>a0} + q·1_{≤a0}`.
- **T6** (`QW4S2B_Energy.lean`): squeeze `0 ≤ Mnm ≤ ((En+Em)/2 - i)/C` along
  `atTop ×ˢ atTop`; the upper bound tends to `0` because `En → i`. Nonnegativity is used for the
  lower bound.
- **T7** (`QW4S2B_Energy.lean`): with minimality, `C∫density ≤ (E1+E2)/2 - Emid ≤ 0`, so
  `∫density = 0`; nonnegativity gives `density =ᵐ 0`; the denominator is positive, so
  `‖q1 - q2‖ = 0` a.e. and `q1 = q2` a.e. This route does not use `DeepMONDDecay`.

## 5. Floor deliverable — the named list O1–O9 of what Mathlib lacks

Searched in the cached Mathlib at revision `85e3a25e…` (no network). Each entry names the exact
missing API and the record fact it blocks.

- **O1 — `H¹` transfer of Poincare–Wirtinger.** The record Prop `SOB1.GL.PoincareWirtinger`
  is about `IsH1 (Om k) u G` pairs on cubes. Mathlib has no Sobolev space `H¹(Ω)` on a general
  domain, no density of smooth functions in it, no trace map, and no theorem that mollifiers
  commute with weak derivatives. It *does* have Bessel-potential Sobolev spaces on
  finite-dimensional `ℝ^d` via the Fourier transform (`Mathlib/Analysis/Distribution/Sobolev.lean`,
  `TemperedDistribution.MemSobolev`) and the compactly supported Gagliardo–Nirenberg–Sobolev
  inequality (`Mathlib/Analysis/FunctionalSpaces/SobolevInequality.lean`); neither supplies the
  domain/weak-derivative API the record's `IsH1` predicate needs. This is why T1 (a `C¹`, 1-D
  theorem) does **not** discharge the record's Prop and existence with no named Prop stays OPEN.
- **O2 — cube/ball Poincare–Wirtinger even for `C¹`.** No Poincare or Wirtinger inequality is
  in Mathlib (the strings occur only in `Dynamics/Ergodic/Conservative.lean` and
  `Geometry/Manifold/PoincareConjecture.lean`). The coordinate-average tower plus Fubini
  assembly is absent; this lane proves only the 1-D engine (T1); stretch S2 is OPEN.
- **O3 — the completed gradient space `X = L² + L³`.** Mathlib has quotient norms for normed
  groups (`Mathlib/Analysis/Normed/Group/Quotient.lean`, infimum of norms on cosets), but no
  construction of the infimum-sum norm on `L² + L³`, no proof that the sum map from
  `L² ⊕₁ L³` into `L²_loc` has closed kernel, and no Banach-space instance for the quotient.
  The record's `X` and `X_∇` (closed subspace generated by smooth compactly supported gradients)
  are absent.
- **O4 — weak-equation recovery.** No difference-quotient API for
  `B(p, q_* + εz)`; no dominated-convergence packaging of the first variation; no formal
  tangential/radial eigenvalue identities of `D` (the record quotes them from
  `WEAK_EXISTENCE.md`). This is the missing bridge from the minimizer to
  `div D(∇u) = f` in distributions.
- **O5 — `DeepMONDDecay`.** The A6 uniqueness class is research-level, stated nowhere as an
  assumption, with no locator (`SOB1/Glue2.lean` comment). T7 is the midpoint-route uniqueness
  and does not need it; existence with that decay class remains OPEN.
- **O6 — local `C¹` regularity.** `SOB1.LiebermanC1` is a named Prop, UNREAD (Lieberman,
  Comm. PDE 16 (1991) 311–361, Thm 1.7); not re-derived here. No quasilinear regularity theory
  for the `D` operator is in Mathlib.
- **O7 — pointwise far-field asymptotics.** No theorem in the record or Mathlib gives the
  pointwise expansion of the weak solution; the sector with a clock mass term is a separate
  named step (SPINE4 README).
- **O8 — radial flux identity `div D(p) = f0` for the matched reference.** No
  cylinder/sphere surface-integral machinery for `F0(r) = ∫_{B_r} f0`, and no
  no-point-mass-at-origin integration by parts (`F0(r) = O(r³)`); the full radial reference
  `p(x) = dInv(F0(r)/(4πr²)) x/r` therefore remains a paper construction even though its scalar
  bijection `d` is proved (T8).
- **O9 — form B's Orlicz–Sobolev space on `R³`.** No Orlicz spaces in Mathlib beyond a mention
  in `Probability/Moments/SubGaussian.lean`; the cubic-near-zero / quadratic-at-infinity space,
  its reflexivity and its Banach quotient modulo the spherical mean are absent. Browder–Minty
  (Zeidler II/B Thm 26.A) stays named-but-UNREAD.

Carried NO-GO facts, not re-proposed: box exhaustion of the bare energy is a proved NO-GO
(SOB1 A5, `f21c6acf85`: `unbounded_below`, `tail_infinite_energy`); the renormalised operator is
not coercive (SPINE2, `e096fab082`: `renormalised_not_coercive`, for every `m > 0` a shell ramp
with weighted form `< m` times the `L³` energy); `|∇u|³` Orlicz is the wrong space for form B
(SOB1 A7: `formB_quadratic`, `formB_no_cubic`).

## 6. Remaining open steps (named for the next wave)

1. O1/O2: build `H¹(Ω)` with weak derivatives, density, traces, mollifier transfer; prove the
   cube Poincare–Wirtinger for `IsH1` pairs. This alone would let `SOB1.GL.exists_weak_local`
   drop its named `PoincareWirtinger` hypothesis.
2. O3: construct `X = L² + L³` as a Banach quotient, `X_∇` closed, and the compactness
   (Rellich) extraction used by SOB1 A9.
3. O4: difference quotients and the first variation; recover the weak equation.
4. S1: the `|ℓ(q)| ≤ ‖H‖₂(2M)^{1/2} + ‖H‖_{3/2}(2a0 M)^{1/3}` chain (needs `eLpNorm` Holder
   packing); S2: the coordinate-box `C¹` Poincare–Wirtinger by iterated 1-D + Fubini.
5. O5/O6/O7/O8/O9 as above; the paper existence proof is not in dispute, its formalization is.
6. The SPINE4 row S2b gate word is not this lane's to write.

## 7. Numbers, each with its source and hypothesis set

Source `qw4s2b_math.py` → `qw4_s2b_math.out` (EXACT = rational, FLOAT = double precision,
informational only; no network, stdlib only).

| number | value | source line / hypothesis set |
|---|---|---|
| T1 witness LHS / RHS | `1/12` / `1` (EXACT) | u = id, `a = 0, b = 1`, `ContDiff ℝ 1` |
| W1 mutant refutation | LHS `1152` > RHS `576` (EXACT) | u = id, `a = 0, b = 24`, mutant constant `(b-a)` |
| T2 witness | `1/12 ≥ 1/16` (EXACT) | `a = 1, t = 1` |
| T2 grid | all hold (EXACT) | `t ∈ 0..4` step 0.1, `a ∈ 0.25..5` step 0.25 |
| T3 witness | `fB(1) = 0.3862943611` (FLOAT); growth `0.5`; `0.0625 ≤ 0.3862943611` | `K = <1,1>`, `p = 0`, `q = 1`, volume on `Icc 0 1` |
| T5 witness | midpoint RHS `0.2091780055`, LHS `0.0078125` (FLOAT) | `K = <1,1>`, `p = 0, q = 1, r = 2`, volume on `Icc 0 1` |
| T4 witness | LHS `1/2`, `2a0∫M = 1/2` (EXACT, equality) | `a0 = 1`, `q = 1` on a set of measure `1/2` |
| W4 mutant | mutant RHS `1/4` < LHS `1/2` (EXACT) | same data, constant `a0` instead of `2a0` |
| T8 witness | `d(1) = 1`, `dInv(1) = 1` (EXACT); float round-trips at `t = 0.5,1,2,3.7`, `s = 0.1,1,5`, max error `0` | `c = a = 1` |

Source `qw4_s2b_build.out` / `qw4_s2b_axioms.out` / `qw4_s2b_twins.out`: 35 theorems, non-standard
axioms 0; record modules 6 and lane modules 5 from source; twins 5/5 fail, controls 5/5 compile;
6 anchors unchanged; peak child RSS 3127.5 MiB; Lean 4.34.0-rc2; Mathlib `85e3a25e…`.

These numbers are mathematical witnesses and build statistics only: no measurement, no fit, no
gate number. Nothing here enters the record without the rerunnable script and build recipe in
this folder.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
