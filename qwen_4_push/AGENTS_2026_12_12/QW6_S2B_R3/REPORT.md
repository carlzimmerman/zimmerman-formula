# QW6_S2B_R3 — REPORT (lane QW6_S2B_R3, Claude E2: S2b on R^3 by exhaustion)

Lane QW6_S2B_R3, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing, writes
no gate word for the record, and edits no record file. kappa = 1/2, the share 5.41 and L* stay
FITTED. Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled;
this lane is pure functional analysis on the static AQUAL sector and prints no footing number at
all.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `b71ded41a3` (not edited after). Result
commit: the commit that adds the four modules, the twins/controls, the reports and the captures (see `git log --oneline -2 -- qwen_4_push/AGENTS_2026_12_12/QW6_S2B_R3`). Build:
`build_qw6.py` (from source, empty folder outside the repository, record lake build folder off
`LEAN_PATH`); captures `qw6r3_build.out`, `qw6r3_axioms.out`, `qw6r3_twins.out`,
`qw6r3_anchors.out`; numbers `QW6_S2B_R3_results.json`.

## 1 · Verdict — lane word

**`exists_unique_R3` = PROVED MODULO {`TightOn`, `ExhaustionLimitInClass`}.** The two residuals are
`def : Prop` (never axioms) and are printed verbatim in §6. Everything E1 and E2 asks for is
**PROVED outright**; E3's compactness/Minty/limit machine is **PROVED** and its only missing
analytic input is `TightOn`; E4's uniqueness half is **PROVED unconditionally** (A6's
`formB_unique_R3` imported, its monotonicity hypotheses proved in this lane's namespace), and the
existence half is the
record's `ExistsR3` class-membership step, named `ExhaustionLimitInClass`, decomposed in §6 into
its four exact pieces. The pointwise deep-MOND decay stays open, as the task allowed; it is one of
those four pieces and is named `DeepMONDDecay` there.

Scope of the word, printed exactly:

* E1 and E2: every finite-dimensional real inner product space `E`, every bounded measurable
  `Omega` of finite volume (ball and cube included), the QW5_S2bMulti completion `H Omega`, form
  B's exact profile `SOB1.Coef.Pf`/`Df` of `SPINE4/.../FormB.lean`; never the deep-MOND cube space
  (SOB1 A7).
* E3: one fixed ball at a time, in the Hilbert space `L^2(ball; E)`; the abstract Minty machine is
  dimension-free.
* E4: `E3 = EuclideanSpace R (Fin 3)` only, because the record's A6 uniqueness theorem is stated
  there; the decay class is A6's `InClass`.

## 2 · The five items, and what is actually proved

| item | word | Lean theorem(s) | hypotheses (printed) |
|---|---|---|---|
| E1 Gateaux/EL link | **PROVED** | `gateaux_hasDerivAt`, `el_of_min`, `el_of_min_test`, `el_energy`, `el_source`, `el_source_self`, `el_physical` | `K : SOB1.Coef`, `ell : H Omega →L[R] R`, `hmin : ∀ y, Jfun K ell u ≤ Jfun K ell y`, `v : H Omega` / `φ : SmoothCC Omega`; the physical form adds `hG : K.c = K.a0^2/(8 π G)` |
| E2 uniform bound | **PROVED** | `existsUniqueMin_renorm`, `existsUniqueMin_renorm_ball`, `el_renorm`, `shift_energy`, `wt_coercive`, `uniform_bound`, `local_bound` | `K`, `R : Lp E 2 μΩ`, `G : H Ω`, `hu : u minimises renormFun K R G`, `hRw : Integrable (‖R‖²/wt)`, `hw : ∀ᵐ x, 0 < wt`; `local_bound` adds `hs`, `hc : 0 < c`, `hge : ∀ᵐ x, x ∈ s → c ≤ wt` |
| E3 limit | **PROVED MODULO `TightOn`** | `DfLpMap`, `DfLpMap_mono`, `DfLpMap_lip`, `DfLpMap_continuousAt_line`, `weak_seq_compact_Lp`, `minty_flux`, `limit_equation`, `limit_of_tight` | the pairing convergences `hb`, `hχ`, the tightness `TightOn K bn b χ`, the weak equations `heq` |
| E4 uniqueness | **PROVED MODULO `ExhaustionLimitInClass`** | `AB_continuous`, `AB_mono`, `AB_strict`, `unique_R3_formB`, `eq_of_inClass`, `exists_unique_R3` | `hG : 0 < G`, `ha : 0 < a0`, `hex : ExhaustionLimitInClass G a0 hG ha ρ uref`; `unique_R3_formB` adds the two `WeakSol`s, `hlim`, `hε`, `hdec` |
| E5 machine check | **PROVED** | build script + axiom walk | see §7 |

### E1 — the theorem DRV1 A23 found missing

`el_of_min` is the missing link: for a minimiser `u` of `Jfun K ell = Qfun K - ell` on the
completion, **every** `v : H Omega` satisfies `subgradFun K u v = ell v`. The proof is the Gateaux
derivative the task asked for, not a subgradient inequality:

1. `K.Pf_line` gives the pointwise derivative `t ↦ ⟪Df (grad u + t • grad v), grad v⟫`;
2. `hasDerivAt_integral_of_dominated_loc_of_deriv_le` upgrades it to
   `HasDerivAt (fun t => Qfun K (u + t • v)) (subgradFun K u v) 0`, the dominating function
   `(2c/a0²)(‖grad u‖ + ‖grad v‖)‖grad v‖` being integrable for `L^2` gradients
   (`gateaux_hasDerivAt`);
3. `t ↦ ell (u + t • v)` is affine with derivative `ell v` (proved by composing `ell` with
   `HasDerivAt (fun t => u + t • v) v 0`, no instance pathologies);
4. `0` is a minimum of `Jfun K ell (u + t • v)`, so its derivative vanishes
   (`IsLocalMin.hasDerivAt_eq_zero`), and `subgradFun K u v - ell v = 0`.

Corollaries: the test-function form `∫ ⟪Df (grad u), grd φ⟫ = ell (ofTest φ)`; the energy identity
at `u` itself; with `ell = -srcFun rho` the distributional form
`∫ ⟪Df (grad u), grd φ⟫ = -∫ rho φ`; and with `K.c = a0²/(8 π G)` the physical form

    ∫ ⟪mu(|grad u|/a0) • grad u, grad φ⟫ = -4 π G ∫ rho φ,   i.e.  div(mu(|grad u|/a0) grad u) = 4 π G rho

weakly, which is exactly the equation the task states. The coefficient identity
`2 K.c / a0² = 1/(4 π G)` under `K.c = a0²/(8 π G)` is `two_c_div_a0_sq`, proved.

### E2 — the renormalised uniform bound

The renormalised minimiser is the minimiser of
`renormFun K R G v = Qfun K v - <R, grad v> - <Df (grad G), grad v>`; it exists and is unique on
every bounded measurable domain (`existsUniqueMin_renorm`, `existsUniqueMin_renorm_ball`) because
it is QW5_S2bMulti's `existsUniqueMin` with `ell = fluxFun R + subgradFun K G`. E1 tested at
`v = u - G` gives the shifted energy identity (`shift_energy`)

    ∫ ⟪Df (grad u) - Df (grad G), grad u - grad G⟫ = ∫ ⟪R, grad u - grad G⟫.

Form B's coercivity (`SOB1.RN.formB_lower`, cubic small / quadratic large) gives the pointwise
weight inequality (`wt_coercive`)

    wt kappa a0 (grad G) * ‖b‖² ≤ kappa * ⟪gB (grad G + b) - gB (grad G), b⟫,

and A9's pointwise inequality (`SOB1.GL.bound3_pointwise`) gives the uniform bound
(`uniform_bound`)

    ∫ wt kappa a0 (grad G) * ‖grad u - grad G‖² ≤ ∫ ‖R‖² / wt kappa a0 (grad G).

The right side is an integral of the residual flux over the ball: it carries no radius-dependent
*factor* (no `vol`, no Poincare constant), and once `R` is a fixed compactly supported field on
R^3 the integral is bounded by the fixed number `∫ ‖R‖²/wt` over the support. On any measurable
region where the background weight is bounded below by `c > 0`, `local_bound` gives

    ∫_s ‖grad u - grad G‖² ≤ (1/c) ∫ ‖R‖² / wt kappa a0 (grad G),

with `c` and the right side independent of the ball radius.

This is E2 as frozen; the l = 0 Hardy inequality is cited (`SOB1.RN.hardy_1d`,
`SOB1.EX.uniform_bound_radial`) as the tool of the scalar-source version, see DEPARTURES D5.

### E3 — weak compactness, Minty, the limit flux

On a fixed ball the gradient fields live in the Hilbert space `L^2(ball; E)`. The lane proves:

* `DfLpMap`: form B's flux as a map of `L^2`; `DfLpMap_mono` (monotone, from `SOB1.formB_coco`),
  `DfLpMap_lip` (`kappa`-Lipschitz), `DfLpMap_continuousAt_line` (hemicontinuity, the hypothesis of
  Minty's trick);
* `weak_seq_compact_Lp`: every bounded sequence has a subsequence converging in every duality
  pairing — the QW5_S2bMulti engine `exists_pairing_tendsto_subseq`, reused verbatim (separable
  `L^2`);
* `minty_flux`: `b_n ⇀ b`, `T b_n ⇀ chi`, and the tightness `TightOn` imply `T b = chi` — the
  record's `SOB1.EX.minty_trick` instantiated at `T = DfLpMap`;
* `limit_equation`: a weak equation that holds along the sequence against every test holds at the
  limit;
* `limit_of_tight`: the two conclusions together.

`TightOn K bn b chi` is the one analytic input the lane does not prove: the energy pairings must not
jump, `limsup ⟪T b_n, b_n⟫ ≤ ⟪chi, b⟫`. This is what the cutoff/localisation step of A8/A9 would
supply; in this completion it is not available (A8's D-list: no `H^1(Omega)` without boundary
condition, no restriction map, no multiplication by a smooth cutoff on these spaces). It is a
`def : Prop` (§6), not an axiom.

### E4 — uniqueness in the decay class

`unique_R3_formB` exposes A6's `formB_unique_R3` in this lane's namespace, with the monotonicity
facts it needs (`AB_continuous`, `AB_mono`, `AB_strict`) proved here from `formB_Df_coco` and
`gB_inj`, so given
any two C^1 weak solutions with `hlim` and the decay `hdec`, they are equal. `eq_of_inClass` gives
the same statement for two members of `InClass`, unconditionally. `exists_unique_R3` is then
`SOB1.R3U.existsUnique_modulo` at form B's flux, with the one residual `ExhaustionLimitInClass`.

## 3 · Scope table

| item | dimension | domain | source | solution class | word |
|---|---|---|---|---|---|
| E1 | any finite `d` | every bounded measurable `Omega` | every `ell : H Omega →L[R] R` (scalar `rho ∈ L^2`, flux `R ∈ L^2` as instances) | `H Omega` (graph-norm completion; `C_c^inf` dense) | PROVED |
| E2 | any finite `d` | `Metric.ball 0 R` (and every bounded measurable `Omega`) | residual flux `R ∈ L^2`, background `G ∈ H Omega` | renormalised minimiser of `renormFun K R G` | PROVED |
| E3 | any finite `d` | one fixed ball | pairing convergences + `TightOn` | `L^2` gradient fields on the ball | PROVED MODULO `TightOn` |
| E4 | `d = 3` only | `R^3` | `rho`, reference `uref` | C^1 weak solution, A6's `InClass` | PROVED MODULO `ExhaustionLimitInClass` |

## 4 · Non-vacuity (a witness for every hypothesis class)

* `H Omega` is non-empty and `ofTest` realises `C_c^inf(Omega)` in it: `ofTest_zero = 0` and the
  two components of `ofTest φ` are `incl_ofTest` (the `L^2` class of `φ`) and `grad_ofTest` (the
  `L^2` class of `grd φ`) — the identification used by `subgradFun_ofTest`. Injectivity is not
  claimed here (it is QW5_S2bMulti's `GradInj` under its Poincare hypothesis).
* `Qfun_subgrad`/`el_of_min` are not vacuous: the QW5_S2bMulti `existsUniqueMin_ball` supplies a
  minimiser on every ball, so `el_of_min` applies to a real object on every bounded domain.
* `existsUniqueMin_renorm` is a theorem for every `R` and `G`, so the E2 class is inhabited.
* `TightOn` is satisfied by every constant sequence with `T b = chi` (`tightOn_const`), so the
  definition is not empty; the strong form (the exhaustion sequence) is exactly what stays open.
* `ExhaustionLimitInClass` is the record's `ExistsR3`, which A6 states as an OPEN residual, not a
  vacuous class: its members are C^1 weak solutions in `InClass` and `eq_of_inClass` shows any two
  agree. No witness is claimed for it (that would be the proof of existence); the report says so
  plainly.
* `weak_seq_compact_Lp` applies to any bounded sequence (`weakSeqCompact` in QW5_S2bMulti is its
  `H`-space counterpart); `DfLpMap` is a genuine `L^2` map (`memLp_Df_comp`, `DfLpMap_coeFn`).
* **Non-vacuity gap, recorded:** `uniform_bound`'s positivity hypothesis `hw : 0 < wt (grad G)` and
  `local_bound`'s `hge : c ≤ wt (grad G)` need a background `G` whose gradient does not vanish; the
  lane does not construct such a `G` in Lean (it would need a bump function times a linear
  function and the computation of its gradient). The hypothesis class is inhabited mathematically
  — any smooth compactly supported `G` with `G = a·x` on a ball, `a ≠ 0`, has `grad G = a` there —
  but no Lean witness is claimed. This does not affect the theorems (they are conditional on `hw`,
  `hge` exactly as frozen); it is recorded so the next wave constructs the witness with the
  exhaustion data.

## 5 · The first kill (as frozen)

No kill fired. T1 (zero sorry) holds: the lane source scan counts 0 `sorry`/`admit`/`axiom`/
`native_decide`/`unsafe`/`implemented_by` code lines in the four modules. T2 (axioms) holds:
`AUDIT QW6.S2bR3: theorems 56, non-standard 0` (53 named theorems of this lane plus the 3 generated equation lemmas `ofTest.eq_1`, `srcFun.eq_1`, `fluxFun.eq_1`; every axiom set is a subset of `{propext, Classical.choice, Quot.sound}`). T4 (twins/controls): 6/6 twins fail with an error inside the twin file, 6/6 controls compile (`qw6r3_twins.out`). T3 (build from source outside the repo,
anchors before = after): 63 imported sources, unchanged before = after (`qw6r3_anchors.out`). T6 (peak RSS) 3211.7 MiB. Any of these failing
would have downgraded the affected claim to `OPEN (step)`; none did.

## 6 · The named residuals, verbatim

    def TightOn (K : SOB1.Coef) (bn : ℕ → Lp E 2 (μΩ Ω)) (b χ : Lp E 2 (μΩ Ω)) : Prop :=
      ∀ ε > 0, ∀ᶠ n in atTop, ⟪DfLpMap K (bn n), bn n⟫_ℝ ≤ ⟪χ, b⟫_ℝ + ε

    def ExhaustionLimitInClass (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0)
        (ρ uref : SOB1.R3.E3 → ℝ) : Prop :=
      SOB1.R3U.ExistsR3 (SOB1.R3U.AB hG ha) ρ uref

`ExhaustionLimitInClass` unfolds to A6's `ExistsR3`: there is a C^1 weak solution in `InClass`.
The exact pieces it still needs, each named so the next wave can pick them up:

1. **`TightOn`** — the local energy tightness of the exhaustion sequence (Minty's limsup). What it
   needs: a cutoff/multiplication theory on the QW5 completion (`H^1(Omega)` without boundary
   condition, restriction to sub-balls, multiplication by a smooth cutoff) or the weighted-space
   version of A9's box argument. Neither exists in Mathlib or in the record for this completion.
2. **The diagonal extraction** — one subsequence converging weakly on every fixed ball. The local
   weak compactness (`weak_seq_compact_Lp`) and the uniform local bound (`local_bound`) are
   proved; the combinatorial diagonal over the ball exhaustion is not formalised here.
3. **C¹ regularity of the limit** — the limit is an `L^2_loc` gradient field. Upgrading it to a C^1
   potential is A3's Lieberman Prop (A8 item 5: "C^1 holds modulo Lieberman, not proved on R^3").
4. **The pointwise deep-MOND decay** — membership in `InClass`: `|u - uref| ≤ K/|x|` and
   `|A(Du) - A(Duref)| ≤ K/|x|^3`. This is A9's `DeepMONDDecay`, still open. The task allows it to
   stay open; it does, and it is named.

## 7 · Machine check

Build: `build_qw6.py`, from source into an empty folder outside the repository, one `lean` process
at a time, `LEAN_NUM_THREADS=2`, nice 10, the record's own lake build folder removed from
`LEAN_PATH`. `#print axioms`-style audit: a Lean command walks the environment and collects the
axioms of every theorem under `QW6.S2bR3`.

    # toolchain: Lean (version 4.34.0-rc2, arm64-apple-darwin24.6.0)
    # Mathlib revision (lake-manifest.json): 85e3a25e006c35636f0e53b0e9296caca2685bc0
    # LEAN_PATH = <out>:<Mathlib and its dependencies>; the record's own lake build folder is NOT on the path
    # record modules in the import closure: 63; lane modules: 4
    QW6R3_EL    exit 0 19s errors 0 sorry-warnings 0
    QW6R3_Bound exit 0 18s errors 0 sorry-warnings 0
    QW6R3_Limit exit 0  7s errors 0 sorry-warnings 0
    QW6R3_Unique exit 0 6s errors 0 sorry-warnings 0
    QW6R3_AxAll exit 0; AUDIT QW6.S2bR3: theorems 56, non-standard 0
    # lane source scan: sorry / admit / axiom / native_decide / unsafe / implemented_by code lines: 0
    # twins failing as required: 6/6; controls compiling as required: 6/6
    # anchors: 63 imported sources, unchanged
    # peak child resident memory: 3211.7 MiB
    QW6_S2B_R3 BUILD OK

Peak child resident memory: 3211.7 MiB. All imported record sources SHA-256 unchanged before =
after (`qw6r3_anchors.out`). Twins: 6/6 twins fail with an error inside the twin file, 6/6 controls compile (`qw6r3_twins.out`).

## 8 · What this lane changed in the record's state (plain words)

Before this lane the bounded-domain minimiser existed (QW5_S2B_MULTID) but **no theorem connected
it to the field equation** — A23's audit found the link missing. This lane supplies the link (E1,
unconditional), supplies the renormalised uniform bound on growing balls in flux form (E2,
unconditional, A9's `bound3` now applied to the QW5 minimiser through the shifted functional),
supplies the `L^2` flux operator, weak compactness, Minty identification and limit-equation lemmas
(E3, with `TightOn` named), and reassembles uniqueness in A6's class (E4, uniqueness half
unconditional). It does **not** close S2b on R^3: the exhaustion limit is not constructed here.
The honest sentence is: *S2b on R^3 is not closed; the Euler–Lagrange link and the renormalised
uniform bound that the exhaustion needs are now theorems with standard axioms, the Minty machine is
in place, and the exact remaining steps are the four named in §6.*

## 9 · Remaining open steps, named

1. `TightOn` for the exhaustion sequence (localisation/cutoff on the completion, or the weighted
   A9 route).
2. The diagonal extraction of one subsequence converging on every ball.
3. C¹ regularity of the limit (A3 Lieberman's Prop) on R^3.
4. Membership of the limit in `InClass` (the pointwise deep-MOND decay, A9 `DeepMONDDecay`).
5. The scalar-source version of E2 (rho instead of a flux R), where the l = 0 Hardy inequality is
   the missing step (the record's `uniform_bound_radial` is the 1-D model).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
