# QW5_B7_LAMBDA — FROZEN CRITERIA

Lane folder `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/`. This file is committed ALONE, before any
script, Lean source, number or build output exists in the folder (a pre-freeze smoke test was run outside the
folder, in the session scratch area, and produced nothing that is used here; recorded in `DEPARTURES.md`).

Brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`; wave board `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md`.
Task: the open step **O1** of `qwen_4_push/AGENTS_2026_12_11/QW4_B7_NOVIKRUSAL/REPORT.md` (§9): "`Lambda > 0`
bifurcation spheres: the per-horizon Kruskal construction, the SdS ladder of regions, the conformal factor at
`r_c`, and the obstruction at each bifurcation sphere. Algebra only at one sample here; OPEN."

**Ownership.** QW4_B7_NOVIKRUSAL (`427eb60aaa` criteria, result commit `*`) owns the `Lambda = 0` extension; its
result is CITED, never re-proved, and its module is imported read-only. B7 item 2 (`r = 0`, axis) is not
touched. Nothing here is a gate word for the record.

## The frozen question

The record's static spherical vacuum form with a cosmological constant, which is already the record's own
`f` (`BHS1H.A5.fS M Lam r`, `BHS1/H/Covariant.lean`):

    ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2,   f(r) = 1 - 2M/r - Lam r^2/3,   M > 0,   Lam > 0,   r > 0,
    xi = d_t,   g(xi,xi) = -f   (the static Killing field of the chart).

- **Q1 (the two roots).** Prove that for `0 < Lam < 1/(9M^2)` the horizon equation `f(r) = 0` has exactly two
  positive roots `r_h < r_c`, with `2M < r_h < 3M < r_c < 3/sqrt(Lam)`; that each root is simple
  (`f'(r_i) != 0`); and that they are unique in their intervals.
- **Q2 (the surface gravities).** Prove the closed form `kappa_i = |f'(r_i)|/2 = |3M - r_i| / r_i^2` at each
  root, its equivalents `|1 - Lam r_i^2|/(2 r_i)` and the root-only forms
  `kappa_h = (r_c-r_h)(r_c+2r_h)/(2 r_h Q)`, `kappa_c = (r_c-r_h)(r_h+2r_c)/(2 r_c Q)`,
  `Q = r_h^2 + r_h r_c + r_c^2`; and the quantitative statement `kappa_h < 1/(4M)` (the `Lambda = 0` value) with
  equality only in the limit `r_h -> 2M`.
- **Q3 (the structure of `f`).** Prove the sign structure: `f < 0` on `(0, r_h)`, `f > 0` on `(r_h, r_c)`,
  `f < 0` on `(r_c, inf)`; the value `f(3M) = 1/3 - 3 Lam M^2 > 0`; and that `Lam >= 1/(9M^2)` leaves no
  positive root (the degenerate/Nariai value `Lam = 1/(9M^2)` gives `r = 3M`, `f' = 0`, `kappa = 0`).
- **Q4 (the Killing field at each root — the question "is xi zero exactly on each root?").** Answer exactly:
  `xi` is NULL on each horizon `{r = r_i}` (`g(xi,xi) = -f = 0`, `xi != 0` as a vector there) and `xi = 0`
  exactly on each horizon's BIFURCATION SPHERE `{U_i = V_i = 0}` in that horizon's Kruskal chart, and nowhere
  else in that chart. So the answer to the task's question is: `xi` is zero exactly on the two bifurcation
  spheres, NOT on the horizons themselves.
- **Q5 (the chart identity at each root).** Prove the general Kruskal-type metric identity at ANY simple root
  with that root's own `kappa`: for every real `f`, `kappa != 0`, `Omega, U, V` with `Omega kappa^2 U V = f`,
  `-f dt^2 + dr^2/f = -Omega (kappa U (dt - dr/f))(kappa V (dt + dr/f))` — one identity, no `Lambda = 0`
  restriction, so it holds at the black-hole root and at the cosmological root alike; and state exactly what
  changes between the two charts (the sign of `f'(r_i)`, hence `r_* -> -r_*` and `Omega_i = f e^{-2 kappa_i
  eps_i r_*}/kappa_i^2` with `eps_i = sign f'(r_i)`).
- **Q6 (the clock at the outer root — the task's part 2).** Decide, with stated scope, whether the Novikov
  construction extends to the cosmological root, and what becomes of the regular-clock/stationary statements
  there. The four frozen sub-questions:
  - (a) the `R`-family (observers at rest on `Sigma_0 = {t = 0}`) exists exactly where `f(R) > 0`, i.e. exactly
    on the static patch `(r_h, r_c)`; at `R -> r_i` the "observer" is null (`E^2 = f(R) -> 0`);
  - (b) the direction of the initial acceleration `r''(0) = -f'(R)/2` splits the family at `f'(R) = 0`
    (`Lam R^3 = 3M`), the inner half falling through `r_h` and the outer half expanding through `r_c`, with the
    crossing speed `(dr/dtau)^2 = f(R) > 0` at either root — so the congruence DOES reach the cosmological
    root, from inside, at finite proper time (the crossing time is finite because the integrand is integrable
    at both ends);
  - (c) the Gaussian-normal clock `tau` of `Sigma_0` is smooth with `d tau != 0` at BOTH bifurcation spheres
    (`Sigma_0` is spacelike there), with `Q(tau) = 1` and `A = 0` — and the resulting chart is NOT stationary
    (`d g_RR/d tau != 0` at a frozen sample with `tau != 0`; identically `0` at `tau = 0` by the `tau -> -tau`
    symmetry, which is stated, not hidden);
  - (d) the exact obstruction `xi(T)|_{B_i} = 0` is `kappa`-independent: no clock whatsoever has the record's
    unit static rate at EITHER bifurcation sphere, so "regular across the bifurcation AND stationary" is
    REFUTED at both roots, and the stealth/stationary-point statement of QW4's Reading A extends to both.

Frozen scope of every proved statement: `M > 0`, `Lam > 0`, `r > 0`, `0 < Lam < 1/(9M^2)` where two roots are
claimed (stated where used), the record's `f = 1 - 2M/r - Lam r^2/3`. `r = 0` is not covered. `Lam = 0` enters
only as a control (the closed forms must reduce to `kappa = 1/(4M)`). Maximality, the isometry classification,
the Lean implicit-function/Gaussian-normal steps and the Lean limit of the conformal factor are NOT attempted
and are named OPEN.

## Targets, statements and the word each carries

Lean namespace `QW5B7L`; lane module `QW5B7_Lambda.lean`. "Compiled" means: built from source into an empty
folder OUTSIDE the repository with the record build folder off `LEAN_PATH`, standard axioms only, no `sorry`.

| # | Target (Lean name) | Statement | Word if compiled |
|---|---|---|---|
| T1 | `fL`, `fL_eq_record` | the lane's `f` is the record's `BHS1H.A5.fS M Lam r` | PROVED |
| T2 | `fw`, `fw_eq`, `fw_sub_fw` | `r f(r) = r - 2M - Lam r^3/3` and the difference identity `fw y - fw x = (y-x)(1 - Lam(y^2+xy+x^2)/3)` | PROVED |
| T3 | `exists_root_black`, `exists_root_cosmo`, `exists_two_roots` | for `0 < Lam`, `9 Lam M^2 < 1`: roots `r_h in (2M,3M)` and `r_c in (3M, 3/sqrt Lam)` of `f = 0`, ordered | PROVED |
| T4 | `fw_strictMonoOn`, `fw_strictAntiOn`, `root_unique_up`, `root_unique_down` | `fw` strictly increasing on `(0, 1/sqrt Lam)`, strictly decreasing on `(1/sqrt Lam, inf)`: at most one root in each, so EXACTLY two positive roots | PROVED |
| T5 | `hasDerivAt_fL`, `deriv_at_root` | `f'(r) = 2M/r^2 - 2 Lam r/3`, and at a root `f'(r) = 2 (3M - r)/r^2` (the root is simple unless `r = 3M`) | PROVED |
| T6 | `kappa_closed`, `kappa_closed_patch`, `kappa_root_forms` | `|f'(r_i)|/2 = |3M - r_i|/r_i^2 = |1 - Lam r_i^2|/(2 r_i) = (r_j - r_i)(r_j + 2 r_i)/(2 r_i Q)`: the surface gravities at both roots, in closed form | PROVED |
| T7 | `kappa_pos_black`, `kappa_pos_cosmo`, `kappa_lt_schwarzschild`, `kappa_schwarzschild_control` | `kappa_h > 0`, `kappa_c > 0`, `kappa_h < 1/(4M)` strictly, and `kappa = 1/(4M)` at `Lam = 0`, `r = 2M` (the QW4 value, the `Lam -> 0` control) | PROVED |
| T8 | `fL_pos_patch`, `fL_neg_below`, `fL_neg_above`, `fL_at_3M` | the sign structure of `f`: negative below `r_h`, positive on the static patch `(r_h, r_c)`, negative above `r_c`; `f(3M) = 1/3 - 3 Lam M^2 > 0` | PROVED |
| T9 | `xiU`, `xiV`, `xi_zero_iff` | the static Killing field of the horizon-`i` Kruskal chart is `xi = kappa_i (V d_V - U d_U)`, and for `kappa != 0` it vanishes EXACTLY at `U = V = 0`: zero exactly on each bifurcation sphere, nowhere else | PROVED |
| T10 | `xi_norm_static`, `xi_null_at_root`, `xi_timelike_on_patch`, `xi_spacelike_outside` | `g(xi,xi) = -f`: null on each horizon (not zero), timelike exactly on the static patch, spacelike outside | PROVED |
| T11 | `xiT`, `xiT_at_B`, `no_unit_rate_clock` | for EVERY `T` and EVERY `kappa`: `xi(T)|_{U=V=0} = 0`, hence no clock has the record's unit static rate at either bifurcation sphere (the obstruction is `kappa`-independent) | PROVED |
| T12 | `kruskal_metric_gen`, `kruskal_metric_sds` | the metric identity of Q5 for every `f`, `kappa != 0`, `Omega, U, V` with `Omega kappa^2 U V = f` — hence at each root of `f` with that root's `kappa`; instantiated for `f = fL M Lam` | PROVED |
| T13 | `fp_neg_iff`, `accel_sign` | `f'(R) < 0 <=> 3M < Lam R^3`; hence `r''(0) = -f'(R)/2 > 0` (expanding, crosses `r_c`) exactly when `Lam R^3 > 3M`, and `< 0` (falling, crosses `r_h`) exactly when `Lam R^3 < 3M` | PROVED |
| T14 | `at_rest_timelike_iff`, `crossing_speed_pos` | the `R`-family exists exactly on the static patch (`E^2 = f(R)`, timelike iff `R in (r_h,r_c)`); at each root the crossing speed is `f(R) > 0` (non-zero, so the congruence crosses both horizons) | PROVED |
| T15 | script `qd_lambda_verify.py` + `sds_clock.py` | the conformal factor at each root: `Omega_i = f e^{-2 kappa_i eps_i r_*}/kappa_i^2 -> 2 e^{-2 kappa_i eps_i C_i}/kappa_i` finite and positive, verified by exact series (sympy) and 50-digit limits at the sample; the `Lambda -> 0` reduction to `16 M^2/e` | PROVED (script-exact; scope: simple root); **the Lean statement of this limit is OPEN** |
| T16 | script + paper | the Novikov analysis of Q6: the `R`-family on `(r_h, r_c)`, the `f'(R) = 0` split, finite crossing times at both roots, the `r_m` static geodesic, `Q(tau) = 1`, `A = 0`, non-stationarity at a frozen sample, `xi(T)|_{B_i} = 0` | PROVED (paper + script, scope named) |
| T17 | assembly | the words of the report, per the decision table below | as worded |

## Thresholds (stated separately from the readings)

Exact-arithmetic thresholds (`sympy` `Rational`/symbolic, residual exactly `0`):

- T2/T4 difference identities: residual exactly `0`, symbolically in `M, Lam, x, y`.
- T3/T8 signs at the bracket points: `fw(2M) = -8 Lam M^3/3 < 0`, `fw(3M) = M(1-9 Lam M^2) > 0`,
  `fw(3/sqrt Lam) = -6/sqrt Lam - 2M < 0`, `f(3M) = 1/3 - 3 Lam M^2` — exact.
- T6 all four closed forms: exact equality as rational functions at a root (sympy, including the two
  root-only symmetric forms).
- T15: the series expansion of `|f| e^{-2 kappa eps r_*}/kappa^2` at each root to order 3 must have leading
  coefficient `2 e^{-2 kappa eps C}/kappa` and all `(r - r_i)^k` coefficients finite (no negative powers);
  the numerical limit at `|r - r_i| = 1e-8, 1e-15, 1e-25` (50-digit `mpmath`) must agree with the closed form
  to 1e-15 relative.
- Sample `M = 1`, `Lam = 1/100` (the record's OPEN-list sample): the two positive roots of
  `r^3 - 300 r + 600 = 0` to 30 significant digits, `kappa` from `|f'|/2` and from every closed form to 1e-30
  relative, and agreement with the record's printed `2.027793946151302 / 16.217354832407434 /
  0.23643440669587026 / 0.05025560562887781` to 1e-15 relative. Any disagreement is reported, never smoothed.
- T16 crossing times: finite (quadrature, two independent methods agreeing to 1e-10); `d g_RR/d tau != 0` at
  the frozen sample with threshold `|value| > 1e-6`.

Lean thresholds: zero `sorry` / `admit` / `axiom` / `native_decide` / `unsafe` code lines in the lane module;
every theorem under `QW5B7L` has axioms `⊆ {propext, Classical.choice, Quot.sound}`; twins 4/4 fail with at
least one error line naming the twin file; controls 4/4 compile; the record anchors (SHA-256 of every record
source in the import closure) unchanged.

## Twins (each must FAIL to compile, on content) and controls (each must COMPILE)

- **Twin A — one positive root only.** A file claiming `Lam > 0` has at most one positive root, proved by
  handing `exists_two_roots` to the opposite goal. Must fail. Control A: the two-root statement compiles.
- **Twin B — the Schwarzschild surface gravity with `Lam > 0`.** A file claiming the `Lam > 0` horizon has
  `kappa = 1/(4M)`, proved by handing `kappa_lt_schwarzschild` to the opposite goal. Must fail. Control B:
  `kappa < 1/(4M)` compiles, and `kappa = 1/(4M)` at `Lam = 0` compiles.
- **Twin C — the cosmological region is static.** A file claiming `f > 0` beyond `r_c` (so `xi` is timelike
  there), proved by handing `fL_neg_above` to the opposite goal. Must fail. Control C: `f < 0` beyond `r_c`
  compiles.
- **Twin D — a clock with unit static rate at the cosmological bifurcation sphere.** A file asserting
  `exists T, forall U V, xiT kappa T U V = 1`, proved by handing `no_unit_rate_clock` to the opposite goal.
  Must fail. Control D: the negation compiles for every `kappa`, including a `kappa` different from the
  black-hole one.

Failure rules: a twin that compiles means these criteria are wrong, recorded in `DEPARTURES.md` and the words
change accordingly; a Lean target that fails to compile carries FAIL or OPEN (named step), never silence; if
`exists_two_roots` fails, Q1/Q2/Q3 are OPEN (named step) and the headline is PARTIAL.

## Words frozen for `REPORT.md` (decision table)

- **W1.** All of T1–T14 compile, T15/T16 hold as frozen -> **"LAMBDA>0 STRUCTURE PROVED (scope)"** for Q1–Q5,
  with the scope spelled out; **"NOVIKOV CLOCK AT THE COSMOLOGICAL ROOT PROVED MODULO the Gaussian-normal
  step (scope)"** and **"the R-labelled congruence PARTIAL (exactly on the static patch, split at f'(R) = 0,
  both endpoints null, crossing both horizons at finite proper time)"** for Q6(a)-(c);
  **"CLOCK REGULAR ACROSS EITHER BIFURCATION SPHERE AND STATIONARY REFUTED"** for Q6(d), exact and
  `kappa`-independent; **"STATIONARY POINT OF THE ACTION AT EACH ROOT PROVED MODULO continuity (scope: P=0,
  lambda=0, Lam>0, Ein=0 from the record's `BHS1H.A5.sds_einstein`)"**; **"OPEN (Lean form of the conformal
  factor limit at each root)"**, **"OPEN (Lean IFT / Gaussian-normal steps)"**, **"OPEN (Lean form of the SdS
  ladder / maximal extension)"**.
- **W2.** If any of T1–T14 fails: **"LAMBDA>0 STRUCTURE PARTIAL (the failed targets named)"**, and no stronger
  word is used anywhere.
- **W3.** If T15's exact series fails at a root: **"OPEN (conformal factor at that root)"** and the extension
  at that root is not claimed.
- **W4.** If `no_unit_rate_clock` fails, Q6(d) is OPEN (named step) and Reading S is not claimed at either root.
- No gate word, no adoption. Footings: no `a0` enters this lane; if one entered it would be reported for the
  canonical and alt footing separately and never pooled.

## Numbers: sources

Every number in `REPORT.md` comes from `qd_lambda_verify.py` -> `QW5_B7_LAMBDA_results.json` / `.out` (exact sympy
plus 50-digit `mpmath`), from `sds_clock.py` -> `sds_clock.out`, or from the Lean build's `.out` files; none is
hand-typed. The record's four sample numbers are treated as a cross-check target, not as a source.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
