# QW4_B7_NOVIKRUSAL — REPORT

Claude B7 item 1 (`qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md`): the Novikov/Kruskal
extension through the bifurcation sphere. Criteria `FROZEN_CRITERIA.md`, committed alone first
(`427eb60aaa`). Read-only everywhere else; scope guard respected: `QW4_S18_INTEGRATED` owns the integrated
first variation and the atlas/axis items, and its result `dd358485a1` (`bifurcation_excluded_from_pg_scope`)
is cited, not re-proved. BHS1 A10's no-finite-limit theorem is cited, not re-proved. B7 items 2 (`r = 0`,
axis) and 3 (`Lambda > 0` bifurcation spheres) are not attempted here.

## Word

**EXTENSION PROVED (scope) — the Kruskal-Szekeres chart of the record's static spherical vacuum form at
`Lambda = 0`, `M > 0` is constructed from scratch and is regular at `r = 2M` including the bifurcation
sphere `U = V = 0`; the metric identity, the differentials, the Jacobian and the conformal factor are
compiled in Lean. CLOCK REGULAR ACROSS BIFURCATION PROVED (scope) — the Novikov clock `tau` (proper time
from the time-symmetric slice) is smooth at the bifurcation sphere with `d tau != 0`, `Q = 1` and `A = 0`,
and the Kruskal clock `T_K = (U+V)/2` is smooth and timelike there. CLOCK REGULAR ACROSS BIFURCATION AND
STATIONARY REFUTED — for EVERY clock `xi(T)` vanishes at the bifurcation sphere, so no smooth clock carries
the record's unit static rate `xi(T) = 1` there; an invariant (static, spherically symmetric) clock has zero
gradient there and is not a clock at all. STATIONARY POINT OF THE ACTION WITH A REGULAR CLOCK PROVED
(scope) — with the Novikov clock the `P = 0`, `lambda = 0` field equations of (A) hold identically on the
extended patch, so the stealth property extends through the bifurcation sphere while the static form does
not. OPEN (`Lambda > 0` bifurcation spheres); OPEN (the Lean form of the manifold, implicit-function and
Gaussian-normal steps).**

Scope of every proved statement: `Lambda = 0`, `M > 0`, `r > 0`, the record's static spherical form
`ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2` with `f = 1 - 2M/r` (`BHS1H.A5.fS M 0`, proved equal in Lean at
`QW4B7.fS_eq_record`), the black-hole horizon `r = 2M`, and the bifurcation sphere. `r = 0` is not covered
and is not claimed; a twin that claims it is regular there must fail (`twins/TWIN_B_atlas_through_origin`).

## 1. The record's form and the PG clock (cited, not re-proved)

The record's static spherical chart is the PG chart of `BHS1H.A5` / `BHS1H.A9`: metric
`-(1-v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2` with `v = s sqrt(2M/r)` at `Lambda = 0`, clock
`T = x^0`, `Q = 1` (`BHS1H.A5.Q_one`), acceleration `A = 0` (`BHS1H.A5.Acc_zero`). In the static coordinates
`(t, r)` the same configuration is `-f dt^2 + dr^2/f` with the clock `T = t + s g(r)`, `g' = v/f`
(`BHS1H.A10.gPG_hasDeriv`). BHS1 A10 proves that neither PG clock has a finite limit at the bifurcation
sphere (`BHS1H.A10.no_limit_Tp`, `no_limit_Tm`, `bifurcation_path`): `T_+ = 4M log V + h(r)` with `h`
continuous, so `T_+ -> -infinity` as `V -> 0+`. Cited. `QW4_S18_INTEGRATED`'s
`bifurcation_excluded_from_pg_scope` carries this as the PG-chart scope exclusion; cited.

## 2. The Kruskal-Szekeres extension, derived from scratch

Everything in this section is derived here from `f = 1 - 2M/r` and checked in exact arithmetic
(`novikov_verify.py` -> `novikov_verify.out`, every residual exactly `0`); the algebraic core is compiled in
Lean (`QW4B7_NovikovKruskal.lean`, namespace `QW4B7`).

1. **Tortoise.** `r_* = r + 2M log(r/2M - 1)`; `dr_*/dr = r/(r-2M) = 1/f` exactly
   (`tortoise_deriv_is_inv_f`).
2. **Null coordinates.** `u = t - r_*`, `v = t + r_*`; then `du dv = dt^2 - dr^2/f^2`, so
   `-f du dv = -f dt^2 + dr^2/f` exactly (all three coefficients `0` residual: `null_residuals`).
3. **Kruskal.** With the surface gravity `kappa = f'(2M)/2 = 1/(4M)`, put `U = -exp(-kappa u)`,
   `V = exp(kappa v)`. Then `U V = -phi(r)` with `phi(r) = (r/2M - 1) exp(r/2M)` and `V/(-U) = exp(t/2M)`,
   both residuals exactly `0` (`UV_residual`, `ratio_residual`). These are A10's `Uk`, `Vk`
   (`Uk = -sqrt(r/2M-1) exp((r-t)/4M)` etc.); `Uk * Vk = -phi` is `QW4B7.Uk_mul_Vk` (from A10's
   `kruskal_UV`).
4. **The metric identity.** `-f dt^2 + dr^2/f = -Omega dU dV` with
   `Omega(r) = (32 M^3/r) exp(-r/2M) = f exp(-2 kappa r_*)/kappa^2`. Verified symbolically in `M, r, t`
   (three coefficients `0`: `metric_identity_residuals`), as a rational identity given `U V = -phi`
   (`metric_identity_rational_residual = 0`), and at the sample radii `r = 3M, 4M, 6M`
   (`metric_identity_samples`: all `0`). Lean: **`QW4B7.kruskal_metric`**, all `dt, dr`, any `U, V` with
   `U V = -phi M r`.
5. **The differentials.** `dU = U/(4M) (r dr/(r-2M) - dt)`, `dV = V/(4M) (r dr/(r-2M) + dt)`. Lean:
   `hasDerivAt_Uk_t`, `hasDerivAt_Vk_t`, `hasDerivAt_Uk_r`, `hasDerivAt_Vk_r` for A10's `Uk`, `Vk`, so the
   identity is the coordinate transformation and not an ansatz. The `T_K` clock below uses only these.
6. **Regularity at `r = 2M` and at the bifurcation sphere.** `phi(2M) = 0` (`phi_two_M`),
   `phi'(r) = r exp(r/2M)/(4M^2) > 0` on `r > 0` (`phi_hasDerivAt`), so `phi` is strictly increasing
   (`phi_strictMonoOn`) and injective (`phi_inj`): `w = U V` determines `r` uniquely. `Omega(r) > 0` on
   `r > 0` (`Omega_pos`) and `Omega(2M) = 16 M^2/e` (`Omega_two_M`; `M = 1`: `5.886071058743077`,
   `Omega_at_2M_M1`). The Jacobian of `(t,r) -> (U,V)` is `r exp(r/2M)/(16 M^3)`, non-zero for `r > 0`
   (`kruskal_det`, `kruskal_det_ne_zero`; at `r = 2M`, `M = 1`: `0.339785228557381`, `jacobian_at_2M_M1`).
   Hence `Omega` and the coordinate map are regular at the horizon; the inverse-function hypothesis
   `phi'(2M) = e/(2M)` (`M = 1`: `1.35914091422952`, `phi_prime_at_2M_M1`) is exactly `phi_hasDerivAt` at
   `r = 2M`. The concrete series (computed exactly, `r_series`):
   `r = 2M(1 + W(-w/e))`, i.e. `r = 2M - (2M/e) w - (2M/e^2) w^2 - (3M/e^3) w^3 - (16M/(3e^4)) w^4 - ...`
   (`w = U V`), with `dr/dw|_B = -2M/e` (`M = 1`: `-0.7357588823428847`, `dr_dw_at_B`). Since the 1-form
   `dw = V dU + U dV` vanishes at the origin, `dr|_B = 0`: `r` has a critical point at the bifurcation
   sphere (the throat).
7. **The bifurcation sphere and the region structure.** `B = {U = V = 0}` is the 2-sphere `w = 0` where
   `r = 2M` (`Uk_at_B`, `Vk_at_B`); the horizon is `{U V = 0} = {U = 0} union {V = 0}`. Since
   `w = U V = -phi(r)` has the sign of `2M - r`, the four regions are `I = {U<0, V>0}` and
   `III = {U>0, V<0}` (the two exteriors, `w < 0`), `II = {U>0, V>0}` and `IV = {U<0, V<0}` (the two
   interiors, `w > 0`). `r > 0` is `U V < 1`, so the chart covers all of `r > 0` and `B`, and **not** `r = 0`
   (the hyperbola `U V = 1`, where `Omega = 0` and the curvature `48 M^2/r^6` diverges).
8. **The static Killing field.** `xi = (V d_V - U d_U)/(4M)` (`xiU`, `xiV`). It is Killing for **every**
   conformal factor `Omega(w)` (`Lxi_g_residual = 0`, exact; `xi(w) = 0` so `xi(Omega) = 0`), and
   `g(xi,xi) = -Omega xi^U xi^V = -f` (`xi_norm`): timelike in the exteriors, null on the horizon, and
   `xi = 0` exactly on `B` (`xi_zero`). So `B` is the fixed-point set of the only time-translation isometry
   of the extended vacuum manifold.

## 3. Novikov coordinates, derived from scratch

1. **The slice.** `Sigma_0 = {t = 0}` is the moment of time symmetry: `d_t` is Killing and normal to it, so
   its extrinsic curvature vanishes and it is totally geodesic (paper-grade, standard). At `t = 0` the
   record's clock and the static time agree: `T = s g(r)` on `Sigma_0`. `Sigma_0` passes through `B`
   (`B` is the throat `r = 2M` of the slice).
2. **The geodesic family.** Observers at rest on `Sigma_0` at radius `R = r|_{Sigma_0} in (2M, infinity)`;
   their normal geodesics have `E^2 = f(R)` and
   `(d r/d tau)^2 = f(R) - f(r) = 2M(1/r - 1/R)`. Exact residual `0` (`cycloid_geodesic_residual`);
   Lean `QW4B7.cycloid_geodesic`.
3. **Cycloid.** `r = (R/2)(1 + cos eta)`, `tau = sqrt(R^3/(8M)) (eta + sin eta)`; `r(0) = R`,
   `tau(0) = 0`; the geodesic equation holds exactly with
   `2M(1/r - 1/R) = 2M(1-cos eta)/(R(1+cos eta))` (residual `0`).
4. **The metric.** `ds^2 = -d tau^2 + (d r/dR|_tau)^2/(1-2M/R) dR^2 + r^2 dOmega^2`, with three exact
   residuals `0` (`novikov_gtautau_residual`, `novikov_gtauR_residual`, `novikov_gRR_residual`). The
   derivation: `g_tautau = -1` is the geodesic normalisation (`u^t = E/f`, `|u|^2 = -1`); `g_tauR = 0` is
   orthogonality (the geodesics are normal to `Sigma_0`); and `g_RR` then follows from those two:
   with `g_RR = -f (d_R t)^2 + (d_R r)^2/f` and `d_R t = (d_tau r)(d_R r)/(f^2 d_tau t)`, one gets
   `g_RR = (d_R r)^2 [ -(d_tau r)^2/(f^3 (d_tau t)^2) + 1/f ] = (d_R r)^2/E^2 = (d_R r)^2/f(R)`.
   At `tau = 0`: `d_R r = 1` and `g_RR = 1/f(R)`, the induced metric of `Sigma_0` — the initial condition is
   consistent. `d r/dR|_tau` is explicitly `(3 eta sin eta + sin^2 eta + 4 cos eta + 4)/(4(1+cos eta))`.
   Ricci-flat: the 4-D Ricci of the static spherical form is exactly `0` in all 16 components
   (`Ric_schwarzschild_4d`), and by covariance the Novikov metric is Ricci-flat too. (The 2-D Schwarzschild
   part is *not* Ricci-flat — the angular part contributes; that is a control, not a residual, and it is
   labelled as such in the script.)
5. **The clock.** `Q(tau) = 1`, because `g_tautau = -1` and `g_tauR = 0` give `g^{tau tau} = -1`. `A(tau)
   = 0` because `Gamma^tau_{tau tau} = 0` (both `g_tautau` constant and `g_tau i = 0`): the observers are
   in free fall (`Gamma_tautautau = 0`, exact). `tau` is the Gaussian-normal coordinate of the smooth
   spacelike hypersurface `Sigma_0`, which passes through `B` as an interior point: `tau` is smooth at `B`
   with `d tau != 0` there (paper-grade: the normal exponential map of a spacelike hypersurface is a local
   diffeomorphism), and its linearisation is `tau = -sqrt(2/Omega(2M)) (U+V)/2 + O(3)` (`M = 1`
   coefficient `-0.582910995399281`, `tau_linear_coeff_M1`).
6. **The chart is not stationary.** `g_RR = (d_R r)^2/(1-2M/R)` with `r = r(tau, R)` genuinely depending on
   `tau`, so the metric components depend on the clock coordinate. At the frozen sample
   `(M, R, eta) = (1, 4, pi/2)`: `d g_RR/d tau = sqrt(2)(8 + 3 pi)(3 pi + 10)/64 =
   7.479254988185925`, and the threshold `|value| > 1e-6` holds (`dgRR_dtau_sample_exact`,
   `dgRR_dtau_sample`). So the Novikov chart is a genuinely dynamical chart: the same metric, but no
   time-translation isometry of the chart.

## 4. The decisive sub-question: regular at the bifurcation AND stationary?

Answered under both readings frozen in the criteria.

### Reading S (static form: the record's `MBg (D6 U) (giS s M Lam) Tc`, `xi(T) = 1`, `T` spherically symmetric): **REFUTED**

- **(S1) The exact obstruction.** For EVERY clock `T`, `xi(T)` at `U = V = 0` is `0`:
  `xi(T) = (V d_V T - U d_U T)/(4M)` and both coefficients vanish at the origin. Lean:
  `QW4B7.xiT_bifurcation` (`xiT M T 0 0 = 0`) and `QW4B7.no_unit_rate_clock`
  (`not forall U V, xiT M T U V = 1`) — no differentiability or other hypothesis on `T` is needed; the
  obstruction is structural. So the record's normalisation `xi(T) = 1` (T is the static time coordinate,
  which is the formal content of `MBg (D6 U) (giS s M Lam) Tc` with `Tc = x 0`) cannot hold at `B` for any
  clock. A10's divergence `T_+ -> -infinity` is the chart-level shadow of this.
- **(S2) The invariant horn.** A clock that is `xi`-invariant AND spherically symmetric (the record's static
  spherical clock class) is a function of `w = U V`, hence of `r`; both its partial derivatives at the
  bifurcation sphere vanish (Lean `invariant_clock_gradient_zero`, `static_clock_gradient_zero`), so
  its gradient is `0` there: `dT = T'(r) dr` and `dr|_B = 0` (section 2.6). It is not a clock at `B` at
  all — `MBg.timelike` fails. So the static spherical clock class contains no clock regular at `B`.
- **Consequence.** `B` is the fixed-point set of the only time-translation isometry of the extended vacuum
  manifold (`xi = 0` on `B`, section 2.8). No smooth clock can be "the static time" there. Equivalently: the
  record's static form has `B` outside its domain, exactly as A10 says, and no reparametrisation of the
  clock within the static spherical class repairs it.

### Reading A (stationary point of the action: FEQ1 `Eg = Etau = EP = Elam = 0` at `P = 0`, `lambda = 0`): **PROVED (scope) with the Novikov clock; REFUTED with the record's clock**

- **(A1) The stealth property extends.** With the Novikov clock `tau`: `Q = 1`, `A = 0`, `P = 0`,
  `lambda = 0`, and the metric is vacuum (`Ein = 0`). Then A5's metric equation (FEQ1's `EG` is its
  `sqrt(-g)` multiple on the jet) is
  `Eg = Ein/(4K) - mu^2 (Q-1)/(2KQ) d tau d tau - g/2 (mu^2 (Q-1)^2/(2K) - W(0) - gam F(0)) = 0` (using
  `W(0) = F(0) = 0`), and FEQ1's `Etau = d_m (sqrt(-g) J^m)` with `J^m = (Q-1)/Q g^{mn} d_n tau = 0`,
  `EP = sqrt(-g) [(1 + gam F'(0)) G^{cb} A_b + lambda n^c] = 0` (because `A = 0`), `Elam = n.P = 0`. All four are
  smooth functionals of the fields and their derivatives; they vanish on the dense chart domain
  `r != 2M`, and the Kruskal chart is regular at `B`, so they vanish at `B` by continuity. So the
  configuration `(extended Schwarzschild metric, Novikov clock, P = 0, lambda = 0)` is a stationary point of
  action (A) on the extended patch, **including the bifurcation sphere**. What extends is the stealth
  property; what does not is the static form.
- **(A2) The record's own clock does not extend, and any non-`Q = 1` clock breaks the metric equation.**
  The PG clock has no finite limit at `B` (A10, cited), so the record's configuration has no value there.
  And the metric-equation term that vanishes iff `Q = 1` is `-mu^2 (Q-1)/(2KQ)`, non-zero for `mu != 0`,
  `K != 0`, `Q not in {0,1}` (Lean `eg_clock_term_ne_zero`). The Kruskal clock `T_K = (U+V)/2` is regular at
  `B` with `dT_K = (dU+dV)/2 != 0` (`TK_partials`) and timelike there — `-g^{ab} d_a T_K d_b T_K =
  1/Omega > 0` (`TK_timelike`) — but `Q(T_K)^2 = 1/Omega(2M) = e/(16 M^2)` and
  `Q(T_K)|_B = sqrt(e)/4 = 0.412180317675032` at `M = 1` (`TK_Q2_at_B_M1`, `TK_Q_at_B_M1`,
  `TK_Q_at_B_ne_one`): **not** the record's `Q = 1`. So a regular clock at `B` is available, but it is not
  the record's clock; the Novikov clock has `Q = 1` and is regular, but it is not the record's clock either
  (it is not static).

**Answer.** No clock is regular across the bifurcation sphere AND static in the record's sense (Reading S:
REFUTED, exact obstruction `xi|_B = 0`, equivalently `dr|_B = 0`). A clock that is regular across the
bifurcation sphere exists, has `Q = 1` and `A = 0` (the Novikov clock), and carries the `P = 0` field
equations of (A) through `B` (Reading A: PROVED, scope), but the resulting chart is not stationary: the
metric components depend on the clock coordinate (`d g_RR/d tau != 0`). The three possibilities are exactly:
regular and non-static (Novikov, `Q = 1`), regular and non-`Q = 1` (Kruskal `T_K`), or `Q = 1` and static
but not regular (the record's PG clock, A10). There is no fourth.

## 5. What changes in the two-sided form (Q4)

Hypotheses of the record that change when the construction is moved to the maximally extended, two-sided
vacuum solution:

- **H1, chart.** The record's PG chart is one-sided: `s = +1` covers region I `union` II (the black-hole
  branch, A9's `D6 (US M Lam)`), `s = -1` covers I `union` IV. The two-sided form needs the Kruskal chart
  with the four regions and `B`. On the Kruskal chart the horizon is an interior null surface, not a boundary,
  and the chart domain is `{r > 0} union B`.
- **H2, clock.** The record's clock is the PG time (Q = 1, `xi`-adapted, `g^{TT} = -1`). In the two-sided
  form it must be replaced by the Novikov clock `tau` (`Q = 1`, not `xi`-adapted) or by `T_K`
  (`Q = 1/sqrt(Omega) != 1`). This is a **different matter configuration**: `T` is a field of (A), so the
  extended configuration is the same metric with a new clock, not the record's configuration continued.
- **H3, stationarity.** `xi` is timelike only where `f > 0` (regions I and III), null on the horizons, zero
  at `B` (`xi_norm`, `xi_zero`). "Static" is a region-wise statement in the two-sided form; the global
  configuration is not stationary, and the record's stationarity premise is dropped (not weakened) at `B`.
- **H4, field equations.** The `P = 0`, `lambda = 0` densities keep their form and vanish identically on the
  extended patch with the Novikov clock (A1 above). No new term appears; the only change is which clock is
  inserted.
- **H5, `Lambda > 0` (OPEN, not attempted).** `f = 1 - 2M/r - Lambda r^2/3` has two positive roots
  `r_+ < r_c` (sample `M = 1`, `Lambda = 1/100`: `r_h = 2.027793946151302` and `16.217354832407434`,
  with `kappa_h = |f'(r_h)|/2 = 0.23643440669587026` and `0.05025560562887781`, `Lambda_sample_*`). The
  same construction runs at each horizon separately with its own `kappa_h`; the conformal factor
  `f exp(-2 kappa_h r_*)/kappa_h^2` is finite and non-zero at each horizon by the same cancellation
  `f ~ -2 kappa_h (r - r_h)`, `exp(-2 kappa_h r_*) ~ exp(-2 kappa_h r) exp(-2 kappa_h C) |r - r_h|`; the
  maximal extension is a ladder of regions, not the four-region diamond; the record's static patch is only
  `r_+ < r < r_c`. The obstruction is unchanged in form (`xi` vanishes on each bifurcation sphere). Lean:
  none — OPEN.

## 6. Numbers, with source and hypothesis set

Every number below is a reading of `novikov_verify.py` -> `novikov_verify.json` / `novikov_verify.out`
(exact sympy arithmetic, `Rational`/symbolic, `e` = `exp(1)`), or of the Lean run's `.out` files. None is
hand-typed. Hypothesis set for all of them: `Lambda = 0`, `M > 0`, `r > 0`, the record's static spherical
form.

| quantity | exact | reading | source |
|---|---|---|---|
| `Omega(2M)/M^2` | `16/e` | `5.886071058743077` (M = 1) | `Omega_at_2M_over_M2`, `Omega_at_2M_M1` |
| `phi'(2M)` | `e/(2M)` | `1.35914091422952` (M = 1) | `phi_prime_at_2M_M1` |
| Jacobian at `r = 2M` | `e/(8 M^2)` | `0.339785228557381` (M = 1) | `jacobian_at_2M_M1` |
| `dr/dw` at `B` | `-2M/e` | `-0.7357588823428847` (M = 1) | `dr_dw_at_B`, `dr_dw_at_B_M1` |
| `Q(T_K)^2` at `B` | `e/(16 M^2)` | `0.16989261427869032` (M = 1) | `TK_Q2_at_B_M1` |
| `Q(T_K)` at `B` | `sqrt(e)/(4M)` | `0.412180317675032` (not 1) | `TK_Q_at_B_M1` |
| `tau` linearisation coefficient | `-sqrt(2 e)/(4M)` | `-0.582910995399281` (M = 1) | `tau_linear_coeff_M1` |
| `d g_RR/d tau` at `(1,4,pi/2)` | `sqrt(2)(8+3pi)(3pi+10)/64` | `7.479254988185925` | `dgRR_dtau_sample*` |
| `g_RR` at the same point | `(3pi+10)^2/32` | `11.791312463287245` | `gRR_sample` |
| `r(w)` series | `2M + sum a_k w^k`, `a_1..a_7 = -2M/e, -2M/e^2, -3M/e^3, -16M/(3e^4), -125M/(12e^5), -108M/(5e^6), -16807M/(360e^7)` | `a_1 = -0.7357588823428847` (M=1) | `r_series`, `dr_dw_at_B_M1` |
| `Lambda = 1/100, M = 1`: `r_h` | — | `2.027793946151302`, `16.217354832407434` | `Lambda_sample_rh_*` |
| `Lambda = 1/100, M = 1`: `kappa_h` | — | `0.23643440669587026`, `0.05025560562887781` | `Lambda_sample_kappa_*` |

Exact residuals, all `0` by construction and by the run: tortoise derivative, the three null-coordinate
coefficients, `U V = -phi`, `log(V/(-U)) = t/2M`, the three metric-identity coefficients, the rational
metric identity, `Omega phi = 16 M^2 (r-2M)/r`, the Jacobian, `g(xi,xi) = -f`, `L_xi g = 0` for every
`Omega(w)`, the cycloid geodesic equation, the three Novikov metric coefficients, the 4-D Ricci tensor,
`xi(T)|_B = 0`, the invariant clock's two partials, `Gamma^tau_{tau tau} = 0`, and the `Eg` clock term at
`Q = 1`. `novikov_verify.py` exits `0` with `VERIFY OK (17 residuals, 0 not zero)`; the 2-D Schwarzschild
Ricci is a labelled control (`2M(2M-r)/r^4`), not a residual, because the angular part contributes in 2-D.

## 7. The Lean run of record

`build_qw4b7.py`, run into an empty folder outside the repository with the record's own build folder off the
search path. Lean 4.34.0-rc2, Mathlib `85e3a25e006c`.

- Import closure: **2 record modules** (`BHS1.H.Covariant`, `BHS1.H.Bifurcation`) and the lane module
  `QW4B7_NovikovKruskal`, each compiled from source, one Lean process at a time, every one exit 0
  (`qw4b7_build.out`).
- `qw4b7_axioms.out`: **35 theorems** under the namespace `QW4B7`, listed by a Lean command that walks the
  environment, every one `[propext, Classical.choice, Quot.sound]` or fewer; `AUDIT QW4B7: theorems 35,
  non-standard 0`; no `sorryAx`. Every Lean name frozen in the criteria is present: `static_clock_gradient_zero`
  (T10), `TK_Q_sq` and `TK_Q_ne_one` (T11) are compiled, the last two as thin theorems over the same proofs.
- Source scan: 0 code lines with `sorry` / `admit` / `axiom` / `native_decide` / `unsafe` /
  `implemented_by`.
- Twins 3/3 FAIL on content, controls 3/3 COMPILE (`qw4b7_twins.out`): Twin A (the PG clock claimed to have
  a finite limit at `B`) fails with a type mismatch against `BHS1H.A10.no_limit_Tp`; Twin B (`r = 0`
  regular by fiat, `0 < Omega 1 0`) fails in `positivity`; Twin C (a clock with `xi(T) = 1` everywhere)
  fails with a type mismatch against `QW4B7.no_unit_rate_clock`. **No twin passed; no criterion was
  wrong; no first kill fired.**
- Anchors: the 2 record sources have the same SHA-256 before and after (`qw4b7_anchors.out`).
- **Peak child resident memory 6074.2 MiB** (the line in `qw4b7_build.out`; `ru_maxrss` of
  `RUSAGE_CHILDREN`). The run ends with `QW4_B7_NOVIKRUSAL BUILD OK`.

## 8. Limits

- `Lambda = 0` in every proved statement; `M > 0`; `r > 0`. `r = 0` is not covered and is not claimed (a
  twin that claims it must fail). `Lambda > 0` bifurcation spheres: OPEN.
- The manifold construction (that `r` is a `C^infinity` function of `w = U V`, that `B` is a smooth
  2-sphere, that the Gaussian-normal coordinate `tau` is smooth) is paper-grade with printed hypotheses; the
  Lean file proves the algebraic hypotheses they rest on (`phi'(2M) = e/(2M) != 0`, `Omega(2M) > 0`, the
  Jacobian non-zero, the defining function injective).
- The `P = 0` sector only; `P != 0` and `lambda != 0` are untouched. The field-equation extension at `B` is
  by continuity of smooth densities in the regular chart, paper-grade, not Lean.
- Nothing about stability, nothing about nature, no gate word, no adoption. This lane uses no footing: no
  `a0` enters, so nothing is pooled or averaged.
- Maximality of the extension is not proved here (no geodesic-completeness argument): the chart is
  constructed and is regular at `B`; that it is the maximal one is the classical statement, named as an open
  Lean step (O5).

## 9. Remaining open steps (named)

- **O1.** `Lambda > 0` bifurcation spheres: the per-horizon Kruskal construction, the SdS ladder of regions,
  the conformal factor at `r_c`, and the obstruction at each bifurcation sphere. Algebra only at one sample
  here; OPEN.
- **O2.** Lean form of the manifold steps: `r` as a `C^infinity` function of `w` (implicit/inverse function
  theorem in the pinned Mathlib), the Gaussian-normal smoothness of `tau` at `B` (flow of the normal
  exponential map), and `B` as a smooth 2-sphere.
- **O3.** Lean form of the field-equation extension at `B`: the Kruskal metric as an FEQ1 `Field` on an open
  set containing `B`, its Einstein tensor, and `Eg = Etau = EP = Elam = 0` there with the Novikov clock
  (today: paper-grade continuity, section 4 A1).
- **O4.** The isometry statement "every Killing field of the extended vacuum manifold is `a xi + omega`
  (`omega` a rotation)" — not used (the three-horn argument avoids it), but a Lean proof would close the
  remaining conceptual gap in Reading S.
- **O5.** Maximality of the extension (geodesic completeness of the constructed chart).
- **O6.** B7 items 2 (`r = 0` atlas, axis) and 3 (`Lambda > 0`): not attempted here; item 2 appears only as
  Twin B, which must fail, and item 3 is O1.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
