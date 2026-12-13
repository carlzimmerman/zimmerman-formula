# QW4_B7_NOVIKRUSAL — FROZEN CRITERIA

Lane folder `qwen_4_push/AGENTS_2026_12_11/QW4_B7_NOVIKRUSAL/`. This file is committed ALONE, before any
script, Lean source, number or build output exists in the folder.

Brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`. Task: Claude B7 item 1
(`qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md`): the Novikov/Kruskal extension through the
bifurcation sphere; the PG clock cannot reach it (BHS1 A10).

**Scope guard (ownership).** Sibling lane `QW4_S18_INTEGRATED` owns the integrated first variation and the
atlas / axis / bifurcation-with-admissible-clock items (its result `dd358485a1` has landed:
`bifurcation_excluded_from_pg_scope`). This lane owns ONLY the Novikov/Kruskal-type extension through the
bifurcation sphere and the clock question on it. A10's no-finite-limit theorem is CITED (and its scope result
cited from S18), never re-proved. B7 items 2 (`r = 0` atlas, axis) and 3 (`Lambda > 0` bifurcation spheres) are
NOT attempted; item 2 appears only as a twin that must fail.

House rules inherited from the brief: no network; no fabricated numbers; kappa = 1/2, the share 5.41 and L* are
FITTED; footings never pooled; a negative result is a deliverable.

## The frozen question

The record's static spherical vacuum form at `Lambda = 0` (BHS1 A5 specialised; the same `f`, `w`, `v` as
`BHS1H.A5.fS`, `wS`, `vS` at `Lam = 0`, and A10's coordinates `Uk`, `Vk`):

    ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2,   f = 1 - 2M/r,   M > 0,   r > 0,
    clock T = t + s g(r),  g' = v/f,  v = s sqrt(2M/r)   (the PG clock of A5/A9; A10 `gPG_hasDeriv`).

BHS1 A10 proves in Lean that neither PG clock has a finite limit at the bifurcation sphere
(`BHS1H.A10.no_limit_Tp`, `no_limit_Tm`), so the record's PG chart covers the black-hole branch only.

- **Q1.** Derive the standard Kruskal-Szekeres coordinates for that form from scratch (not cited), prove the
  metric identity in the new chart, and prove that the extended chart is regular at `r = 2M` **including the
  bifurcation sphere** `U = V = 0`: the conformal factor is smooth and positive there and the coordinate map has
  non-zero Jacobian.
- **Q2.** Derive the Novikov coordinates (comoving with observers at rest on the time-symmetric slice) from
  scratch, prove the Novikov metric identity, and produce a **clock field that is regular at the bifurcation
  sphere** in the extended chart, with its regularity proved.
- **Q3 (decisive).** Can a clock be regular across the bifurcation sphere AND satisfy the record's stationarity
  premise? Answered separately for the two readings of that premise, frozen here in advance:
  - **Reading S (static form).** The configuration is static spherical in the record's sense: there is a chart
    whose time coordinate IS the clock, whose metric does not depend on it, and the clock is spherically
    symmetric — the formal record object is `MBg (D6 U) (giS s M Lam) Tc` with `Tc = x 0` (BHS1 A5/A9, FEQ1),
    i.e. `xi(T) = 1` for the time-translation Killing field `xi` and `T` SO(3)-invariant.
  - **Reading A (stationary point of the action).** The configuration is a stationary point of action (A):
    every field-equation density of the `P = 0`, `lambda = 0` sector (FEQ1 `Eg`, `Etau`, `EP`, `Elam`) vanishes.
- **Q4.** If the construction needs the maximally extended vacuum solution's two-sided form, state exactly which
  hypotheses change.

## Scope and conventions (frozen)

- `Lambda = 0` only for every proved statement (A10's own scope). `M > 0`, `r > 0`.
- The extended chart covers `r > 0` and the bifurcation sphere `U = V = 0`; it does **not** cover `r = 0`, and
  no chart does (the curvature invariant `R_abcd R^abcd = 48 M^2/r^6` diverges). A chart through `r = 0` is not
  claimed and a twin asserting one must fail.
- `Lambda > 0` bifurcation spheres: NOT ATTEMPTED. Only the hypothesis changes are printed, and their algebra is
  checked symbolically at one sample `(M, Lambda)`; the word is OPEN.
- Lean where algebraic; the manifold / implicit-function / Gaussian-normal steps are paper-grade with printed
  hypotheses. A statement is "PROVED" in Lean only for the algebraic core actually compiled; the geometric
  reading of that core is labelled where used.
- The record's `Q = 1` is `g^{ab} d_a T d_b T = -1` (`BHS1H.A5.Q_one`); it is chart-dependent in the sense that
  a different clock has a different `Q` — this is stated, not assumed away.

## Targets, statements and the word each carries

Lean namespace `QW4B7`; lane module `QW4B7_NovikovKruskal.lean`. "Compiled" means: built from source into an
empty folder outside the repository, record build folder off the search path, standard axioms only, no `sorry`.

| # | Target (Lean name) | Statement | Word if compiled |
|---|---|---|---|
| T1 | `phi_hasDerivAt`, `phi_strictMonoOn`, `phi_inj` | the Kruskal defining function `phi M r = (r/(2M) - 1) exp(r/(2M))` has derivative `r exp(r/(2M))/(4M^2) > 0` on `r > 0`, is strictly increasing, and is injective: `w = UV` determines `r` uniquely | PROVED |
| T2 | `Omega_pos`, `Omega_two_M` | `Omega M r = (32 M^3/r) exp(-r/(2M))` is positive on `r > 0` and equals `16 M^2/e` at `r = 2M` (so the extended metric's coefficient is finite and non-zero at the horizon) | PROVED |
| T3 | `Omega_mul_phi` | `Omega M r * phi M r = 16 M^2 (r - 2M)/r` (the conformal-factor identity that makes the metric identity algebraic) | PROVED |
| T4 | `kruskal_metric` | for every `U, V` with `U V = -phi M r`: `-f dt^2 + dr^2/f = -Omega (U/(4M)(r dr/(r-2M) - dt))(V/(4M)(r dr/(r-2M) + dt))` — the metric identity of the Kruskal chart, all `dt, dr` | PROVED |
| T5 | `hasDerivAt_Uk_t`, `hasDerivAt_Uk_r`, `hasDerivAt_Vk_t`, `hasDerivAt_Vk_r` | the differentials of A10's `Uk`, `Vk` are `dU = U/(4M)(r dr/(r-2M) - dt)`, `dV = V/(4M)(r dr/(r-2M) + dt)`, so T4 is the coordinate transformation, not an ansatz | PROVED |
| T6 | `kruskal_det`, `kruskal_det_ne_zero` | the Jacobian of `(t,r) -> (U,V)` is `r exp(r/2M)/(16 M^3) > 0` for `r > 0`: the map is a local diffeomorphism everywhere `r > 0`, with the value `e/(8M^2)` at the horizon | PROVED |
| T7 | `xiU`, `xiV`, `xi_zero` | the static Killing field of the extended manifold is `xi = (V d_V - U d_U)/(4M)` and it vanishes on the bifurcation sphere `U = V = 0` (so `B` is the fixed-point set of the static isometry) | PROVED |
| T8 | `xi_norm` | `g(xi,xi) = -f` in the Kruskal chart: `xi` is timelike where `f > 0`, null on the horizon, and zero at `B` | PROVED |
| T9 | `xiT`, `xiT_bifurcation`, `no_unit_rate_clock` | for EVERY `T : R^2 -> R`, `xi(T)` at `U = V = 0` is `0`; hence `¬ (forall U V, xi(T) U V = 1)`: no clock whatsoever has unit static rate at the bifurcation sphere — the exact obstruction | PROVED |
| T10 | `static_clock_gradient_zero` | a clock that is `xi`-invariant (hence a function of `r = r(UV)`) has both partial derivatives `0` at `U = V = 0`: its gradient vanishes at `B`, so it is not a clock there | PROVED |
| T11 | `TK`, `TK_partials`, `TK_timelike`, `TK_Q_sq`, `TK_Q_ne_one` | the Kruskal clock `T_K = (U+V)/2` is smooth, has `dT_K = (dU+dV)/2 != 0` at `B`, is timelike there (`-g^{ab} d_aT_K d_bT_K = 1/Omega > 0`), and `Q(T_K) = sqrt(1/Omega) != 1` at `B`: it is regular at `B` and NOT the record's `Q = 1` clock | PROVED |
| T12 | `eg_clock_term_ne_zero` | the metric-equation term of FEQ1 `Eg` that vanishes iff `Q = 1`, namely `-mu^2 (Q-1)/(2 K Q)`, is non-zero for `mu != 0`, `K != 0`, `Q not in {0,1}`: with the Kruskal clock the record's metric equation fails at `B` | PROVED |
| T13 | paper + `novikov_verify.py` | the Novikov construction: `Sigma_0 = {t = 0}` (the time-symmetric slice, totally geodesic), `R = r|Sigma_0`, `tau` = proper time along the normal geodesics; the geodesic equation `(d r/d tau)^2 = 2M(1/r - 1/R)`; the cycloid `r = (R/2)(1+cos eta)`, `tau = sqrt(R^3/(8M))(eta + sin eta)`; the metric `ds^2 = -d tau^2 + (d r/dR|tau)^2/(1-2M/R) dR^2 + r^2 dOmega^2`, with the two identities that fix it (`g_tautau = -1` from the geodesic normalisation, `g_RR = (d r/dR)^2/f(R)` from orthogonality + normalisation) verified exactly by sympy, and `Ric = 0` verified exactly | PROVED (paper derivation; identities verified exactly by script) |
| T14 | paper + script | the Novikov clock `tau` is regular at `B`: smooth there with `d tau != 0`, `Q(tau) = 1`, and the congruence is geodesic (`A = 0`); its linearisation at `B` is `-sqrt(2/Omega(2M)) (U+V)/2`, and the Novikov chart is NOT stationary: `d_tau g_RR != 0` at the frozen sample `(M, R, eta) = (1, 4, pi/2)` | PROVED (paper + exact sample) for regularity and `Q = 1`, `A = 0`; the non-stationarity by the exact sample |
| T15 | paper | the `P = 0` field equations of (A) extend through `B` with the Novikov clock: `Q = 1`, `A = 0`, `P = 0`, `lambda = 0`, `Ein = 0` give `Eg = Etau = EP = Elam = 0` identically on the extended patch, and the densities are smooth in the fields, so their vanishing extends from the chart domain to `B` by continuity | PROVED (scope: `P = 0`, `lambda = 0`, `Lambda = 0`, `Lambda`-shifted Einstein tensor, paper-grade continuity) |
| T16 | assembly | Q3 answered under both readings: Reading S REFUTED (T9 + T10); Reading A PROVED with the Novikov clock (T15) and REFUTED with the record's own clock (T11 + T12, A10) | as worded per reading |

## Thresholds (stated separately from readings)

Exact-arithmetic thresholds (sympy `Rational`/symbolic, residual exactly `0`):

- T4/T5 residual `= 0` exactly for the three sample radii `r = 3M, 4M, 6M` and `M = 1` (and symbolically in `M`).
- T13 metric identity residual `= 0` exactly (symbolic in `R, eta`) and `Ric = 0` exactly.
- T3 identity residual `= 0` exactly, symbolically in `M, r`.
- T6 determinant residual `= 0` exactly, symbolically in `M, r`.
- T14 `d_tau g_RR` at `(M,R,eta) = (1,4,pi/2)`: exact rational multiple of `e^{k}` with `k` rational; threshold
  `|value| > 1e-6` and the exact value stored; `e` replaced by `exp(1)` only at print time.
- T2 `Omega(2M)/M^2 = 16/e`: bracket `16/e in (5.8860, 5.8861)` from `e in (2.7182818283, 2.7182818286)`.

Lean thresholds: zero `sorry`/`admit`/`axiom`/`native_decide`/`unsafe` code lines in the lane module; every
theorem under `QW4B7` has axioms `⊆ {propext, Classical.choice, Quot.sound}`; twins 3/3 fail with at least one
error line naming the twin file; controls 3/3 compile; record anchors (SHA-256 of every record source in the
import closure) unchanged.

## Twins (each must FAIL to compile, on content) and controls (each must COMPILE)

- **Twin A — the clock claimed continuous across the bifurcation without the coordinate proof.** A file stating
  that the record's `T_+` has a finite limit at the bifurcation sphere (`exists L, Tendsto ... (nhds L)`), proved
  by handing `BHS1H.A10.no_limit_Tp` to the opposite goal. Must fail. Control A: the negation, proved by that
  theorem, compiles.
- **Twin B — an atlas covering `r = 0` by fiat.** A file claiming the extended chart's coefficient is regular at
  `r = 0` (`0 < Omega 1 0`, proved by `positivity`). Must fail (`Omega M 0 = 0`). Control B: the same at
  `r = 2M` compiles.
- **Twin C — a stationary clock at the bifurcation sphere.** A file asserting `exists T, forall U V,
  xi(T) U V = 1` (a clock with unit static rate everywhere, hence at `B`), proved by exhibiting one. Must fail
  by T9. Control C: the negation of that statement compiles.

Failure rules: a twin that compiles means these criteria are wrong and the fact is recorded in `DEPARTURES.md`
and the lane's words change accordingly; a Lean target that fails to compile carries FAIL or OPEN (named step),
never silence; if the decisive theorem (T9) fails, Q3 is OPEN (named step) and Reading S is not claimed.

## Words frozen for `REPORT.md`

- `EXTENSION PROVED (scope)`: Q1 for `Lambda = 0`, `M > 0`, `r > 0`, including `B`.
- `CLOCK REGULAR ACROSS BIFURCATION PROVED (scope)`: Q2, the Novikov clock `tau` (and `T_K`).
- `CLOCK REGULAR ACROSS BIFURCATION AND STATIONARY REFUTED`: Reading S of Q3, with the exact obstruction
  (T9, T10).
- `STATIONARY POINT OF THE ACTION WITH A REGULAR CLOCK PROVED (scope)`: Reading A of Q3 (T15) — and it is a
  different configuration: the clock is not the record's, the chart is not static.
- `OPEN (Lambda > 0 bifurcation spheres)` and `OPEN (Lean form of the manifold / implicit-function /
  Gaussian-normal steps)`.

Nothing here is a gate word for the record. The lane reports; the parent grades.

## Numbers: sources

Every number in `REPORT.md` comes from `novikov_verify.py` (symbolic/exact) or from the Lean build's `.out`
files; none is hand-typed. Footings are not used at all in this lane (no `a0` enters); should one enter, it is
reported separately for the canonical and alt footing and never pooled.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
