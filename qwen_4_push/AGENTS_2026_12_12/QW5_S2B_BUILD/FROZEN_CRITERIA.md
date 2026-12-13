# QW5_S2B_BUILD — FROZEN CRITERIA (row S2b: build the weak space in Lean)

Lane QW5_S2B_BUILD, qwen_4_push wave 2026-12-12. Repo branch `main`, public.
This file is committed ALONE before any Lean module, script or captured output exists in the
lane folder, and it is not edited afterwards. Every departure from this text is recorded in
`DEPARTURES.md` with the Lean certificate that forces it.

Information only: the lane adopts nothing, writes no gate word for the record, and edits no
record file. kappa = 1/2, the share 5.41 and L* are FITTED. Footings are never pooled
(canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2); this lane is pure mathematics on
the static AQUAL sector and prints no footing number at all.

## 1. The frozen question

Row S2b of the gravity spine descends from `closure_2026_12_11/SPINE4_lean_foundations/S2b/`:
`WEAK_EXISTENCE.md` proves weak existence for form B AQUAL on R^3 on paper, and the Lean floor
list O1–O9 of `qwen_4_push/AGENTS_2026_12_11/QW4_S2B_WEAK/` names the pinned-Mathlib machinery
that was missing. The wave-5 instruction is: stop citing the missing machinery and BUILD it.

Frozen question. In the pinned toolchain (Lean 4.34.0-rc2, Mathlib `85e3a25e006c`), construct
the admissible space as the completion of `C_c^inf(Omega)` under the graph norm
`||u||^2 = integral_Omega (|grad u|^2 + u^2)`, prove the dense embedding and the universal
property the record needs, prove that the record's own energy density
`|grad u|^3 / (a0 + |grad u|)` (exact, no dropped factor, no outer exponent) is well defined,
coercive, weakly lower semicontinuous and strictly convex on that space, and run the direct
method for minimiser existence and uniqueness. Start 1-D exact on an interval; the ball/cube
extension is reported only where the same construction is literally instantiated.

## 2. Frozen objects (definitions fixed here, not renegotiable)

- **Domain.** `Omega = Set.Ioo a b` with `a < b`, real line. The 1-D case is the exact case:
  `Pt := R`, gradient = `deriv`.
- **Test class.** `SmoothCC a b := {u : R -> R // ContDiff R top u and HasCompactSupport u and
  tsupport u subset Ioo a b}` — `C_c^inf((a,b))` as a subtype; no vector-space structure is
  assumed on it.
- **Graph map.** `graphFun u := (u, deriv u)` in `WithLp 2 (L^2(R) x L^2(R))` (the L^p product
  norm `(||x||^p + ||y||^p)^(1/p)` at p = 2, so the norm of `graphFun u` is exactly
  `sqrt(int |deriv u|^2 + int u^2)`).
- **Admissible space.** `GraphSpace a b := Submodule.span R (range graphFun)`, and
  `H a b := UniformSpace.Completion (GraphSpace a b)`. `H` is the frozen admissible space.
- **Structural maps.** `incl : H ->L[R] L^2` and `grad : H ->L[R] L^2` are the continuous
  linear extensions of the two projections; `T : H ->L[R] WithLp 2 (L^2 x L^2)` is the
  continuous linear extension of the inclusion `GraphSpace -> ambient`.
- **Energy.** Fix `K : SOB1.Coef` (record module `S2b.FormB`): `K.c > 0`, `K.a0 > 0`,
  `P(w) = K.Pf w = K.c * fB(||w|| / K.a0)`, `D = K.Df`. The **lane energy** is
  `Q(u) := integral_{Ioo a b} P(grad u)` and the **lane functional** is
  `J(u) := Q(u) - ell(u)` for an arbitrary continuous linear `ell : H ->L[R] R` (the source
  slot; no specific source is fitted).
- **Exact density.** `phi(s) := s^3 / (a0 + s)` for `s >= 0`, `a0 = K.a0`. Every coercivity /
  midpoint statement below is frozen to use `phi` and only `phi`: no outer exponent, no
  quadratic replacement, no dropped factor.

## 3. Frozen claims and the words they earn

Each claim is frozen with the word that will be printed if and only if the Lean build holds it
with standard axioms only `[propext, Classical.choice, Quot.sound]`, zero `sorry`/`sorryAx`,
non-standard axioms 0.

- **F1 — completion exists.** `H a b` is a complete normed space over R, the coercion
  `GraphSpace -> H` is a linear isometry with dense range, and `SmoothCC a b` embeds in `H`
  through `graphFun` with `||graphFun u|| = sqrt(int |deriv u|^2 + int u^2)`.
  Word on success: **PROVED** (scope: 1-D interval).
- **F2 — dense embedding and universal property.** (i) The image of `SmoothCC a b` in `H` is
  dense. (ii) Every continuous linear map `GraphSpace -> F` with `F` complete normed has a
  unique continuous linear extension `H -> F`. (iii) Every uniformly continuous map
  `GraphSpace -> Y` with `Y` complete Hausdorff has a unique uniformly continuous extension
  `H -> Y`. Word on success: **PROVED** (scope: the space constructed in F1).
- **F3 — graph norm and weak derivative on the completion.** (i) For every `x : H`,
  `||x||^2 = ||incl x||^2 + ||grad x||^2`, and `T x = (incl x, grad x)`. (ii) Every `x : H` has
  a weak derivative: for every `phi` in the test class, `int (incl x) * deriv phi +
  int (grad x) * phi = 0` (integrals over R; both vanish off `Omega`). Word on success:
  **PROVED**.
- **F4 — the record's energy on `H`.**
  - F4a well defined: `Integrable (fun y => P (grad u y))` on `Ioo a b`, `Q u >= 0`,
    `Q u <= (K.c / K.a0^2) * ||grad u||^2`, and `Q 0 = 0`.
  - F4b coercive: `Q u >= (K.c / K.a0^2) * (||grad u||^2 / 2 - 2 * (b - a))`, hence
    `Q u -> infinity` along any sequence with `||grad u|| -> infinity`.
  - F4c midpoint gap with the exact density: for all `u v : H`,
    `(Q u + Q v)/2 - Q ((u+v)/2) >= (K.c / K.a0^2) * integral_{Ioo a b} phi(||grad (u - v)|| / 4)`.
  - F4d strictly convex: `u != v` implies `Q ((u+v)/2) < (Q u + Q v)/2`, and the scalar
    density `s |-> phi s` is strictly convex on `[0,infinity)`.
  - F4e weakly lower semicontinuous: for every `u : H` and every sequence `u_n : H` with
    `forall ell : H ->L[R] R, ell (u_n) -> ell u`, one has
    `Q u <= liminf_n Q (u_n)`.
  - Words: each of F4a–F4e printed **PROVED** or **OPEN (<exact named step>)** separately;
    no item may borrow another's word.
- **F5 — Poincare–Wirtinger, and what it discharges.** (i) 1-D exact: for `u` in the test
  class, `integral u^2 <= (b - a)^2 * integral (deriv u)^2`. (ii) On `H`:
  `||incl x|| <= (b - a) * ||grad x||`, and every `x : H` has mean zero,
  `integral_{Ioo a b} incl x = 0`, so `integral (incl x)^2 <= (b - a)^2 * ||grad x||^2`.
  (iii) Consequence recorded: the record's `SOB1.GL.PoincareWirtinger` hypothesis is
  DISCHARGED in the 1-D interval scope for pairs arising from `H`; on cubes/balls of `R^n`
  (`n >= 1`) it is NOT discharged and stays a hypothesis
  (the multi-dimensional Fubini/coordinate-box step is named, not claimed).
  Words: (i)+(ii) **PROVED**; (iii) **PROVED (1-D scope) / OPEN (n-D)**.
- **F6 — direct method, existence + uniqueness.** For every `K : SOB1.Coef` and every
  `ell : H ->L[R] R`, the functional `J = Q - ell` attains its infimum on `H` and the minimiser
  is unique: `existsUnique (fun u => forall v, J u <= J v)`. Word on success:
  **EXISTENCE+UNIQUENESS PROVED** (scope: `H a b`, 1-D interval, arbitrary continuous linear
  source, the record's exact density).
- **F7 — the ball/cube extension.** Reported only as: the same `H`-construction instantiated
  for `Omega` a ball/cube in `R^n` in Lean, or NOT BUILT with the exact missing step named.
  No claim transfers from the 1-D case.

## 4. Frozen lane word

The single lane word is chosen by the frozen rule:

- `EXISTENCE+UNIQUENESS PROVED (scope)` iff F1, F2, F3, F4a–F4e, F5(i)(ii) and F6 all hold;
- otherwise `PROVED MODULO <one exact named inequality>` iff everything except exactly one
  named analytic step holds, and that step is stated in Lean as a `Prop` with no witness;
- otherwise `REDUCED (completion built, floor list sharpened to the single analytic step)`.

No fourth word exists. A negative result is a deliverable.

## 5. Frozen failure rules

1. A frozen claim that fails in Lean is printed OPEN with the exact failing step; the statement
   is never weakened, renamed or refactored. Corrected forms go to `DEPARTURES.md`, each with
   a Lean counterexample or a Lean error capture.
2. No `sorry`, `admit`, `axiom`, `native_decide`, `implemented_by`, `unsafe` in any lane
   module. `#print axioms` over every theorem under the lane namespace, standard axioms only.
3. No vacuous hypotheses: every frozen hypothesis set is witnessed by a concrete Lean term in
   `QW5S2B_Witness.lean` (a non-zero test function in `SmoothCC`, a non-zero energy value, an
   instantiated `K`, an instantiated `ell`).
4. No fabricated numbers. Every number in `REPORT.md` comes from a rerunnable script or a
   captured Lean output in the lane folder.
5. No absolute paths in committed files; scratch stays in `_scratch/` and is not committed.
6. Twins FAIL on content (non-zero exit with an error inside the twin file, not an import
   error); controls COMPILE (exit 0). A twin that passes voids the corresponding claim and is
   reported in `DEPARTURES.md`.
7. Build from source into an empty folder OUTSIDE the repository, one Lean process at a time,
   with the record's own lake build folder OFF `LEAN_PATH`; report peak child RSS.
8. Footings never pooled; no footing number is printed.

## 6. Frozen twins and controls

Five twins, each the nearest mutation of a frozen claim, each with its control:

- **T1** — F4b with the offset deleted: `P(w) >= (c/a0^2) * ||w||^2 / 2` for all `w` (false at
  `w = 0` where `P(0) = 0`). Control: the frozen F4b statement.
- **T2** — F3(i) with the second square deleted: `||x|| = ||grad x||` on `H` (false: the graph
  norm also carries `||incl x||`). Control: the frozen decomposition.
- **T3** — F4c with the direction reversed:
  `(Q u + Q v)/2 - Q((u+v)/2) <= c' * integral phi(...)` (false at `u = v` unless the right
  side is 0, and the frozen gap is a lower bound, not an upper bound). Control: F4c.
- **T4** — F5(i) with the constant squared: `integral u^2 <= (b-a)^4 * integral (deriv u)^2`
  is true, so the twin uses the reverse mutation `(b-a) <= 1`-free form
  `integral (deriv u)^2 <= (b-a)^2 * integral u^2`, which is false (the inequality has the
  wrong side). Control: F5(i).
- **T5** — F4d with injectivity of `grad` deleted: `Q` strictly convex on `H` for every
  continuous linear `grad` (false: a kernel vector gives `Q(u) = Q(v) = Q(mid)`). Control: the
  frozen strict convexity statement with the Poincare input.

## 7. Frozen build recipe

`python3 build_qw5s2b.py <empty folder outside the repo>` copies the `SLP1_radial_slip`
pattern with `REPO` depth three levels up: it walks the import closure of the lane's
`QW5S2B_*.lean` modules, compiles every record module from source with the record's lake build
folder off `LEAN_PATH`, then the lane modules, then the axiom audit over the lane namespace,
then twins (must fail) and controls (must compile), then SHA-256 anchors of every record source
in the closure before and after. Exit 0 and the line `QW5_S2B_BUILD BUILD OK` only if all hold.
Peak child resident memory is captured with `resource`/`ru_maxrss`.

## 8. Frozen reporting

`REPORT.md` prints: the lane word, per-claim words with Lean names, every hypothesis set, the
exact numbers with their source file, the first kill if one fired, the remaining open steps
named, peak RSS, toolchain and Mathlib revision. `SOURCES.md` lists every record file read with
its commit pin (or its untracked status and SHA-256). `DEPARTURES.md` carries D1..Dn.
`QW5_S2B_BUILD_results.json` carries the machine-readable summary.

Every committed file of this lane ends with, verbatim:

    qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
    pooled; adopts nothing; changes no gate word.
