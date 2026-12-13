# QW5_B7_LAMBDA — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/`. Criteria `FROZEN_CRITERIA.md`, committed alone
first (`20182c1c0b`). The lane died on HTTP 402 mid-flight; its Lean module was rescued as found in
`fc15888157` and this report is the CONTINUE-FROM-DISK completion of that state. Information only;
adopts nothing; changes no gate word.

Ownership: `QW4_B7_NOVIKRUSAL` (`427eb60aaa` criteria) owns the `Lambda = 0` extension; its result is
CITED, never re-proved, and its module is imported read-only. B7 item 2 (`r = 0`, axis) is not
touched. Nothing here is a gate word for the record.

## Word

**LAMBDA>0 STRUCTURE PROVED (scope)** — Q1–Q5 of the frozen criteria: for the record's static
spherical vacuum form `f = 1 - 2M/r - Lam r^2/3` with `M > 0`, `Lam > 0` and `0 < Lam < 1/(9M^2)`,
the horizon equation has exactly two positive roots `2M < r_h < 3M < r_c < 3/sqrt(Lam)`; both roots
are simple; the surface gravities are `kappa_i = |f'(r_i)|/2 = |3M - r_i|/r_i^2
= |1 - Lam r_i^2|/(2 r_i) = (r_j - r_i)(r_j + 2 r_i)/(2 r_i Q)` with `Q = r_h^2 + r_h r_c + r_c^2`;
the sign structure of `f` is negative/positive/negative on the three intervals; the static Killing
field is NULL on each horizon (`xi != 0` there) and zero EXACTLY on each horizon's bifurcation sphere;
and one Kruskal-type metric identity holds at any simple root with that root's own `kappa`.

**NOVIKOV CLOCK AT THE COSMOLOGICAL ROOT PROVED MODULO the Gaussian-normal step (scope)** — the
Novikov construction extends to the outer root: the `R`-family exists on the static patch, its
geodesics reach the cosmological root from inside at finite proper time, the Gaussian-normal clock
`tau` of `Sigma_0` has `Q = 1` and `A = 0`, its differential does not vanish at either bifurcation
sphere, and the resulting chart is not stationary. The Lean form of the Gaussian-normal / IFT step is
OPEN (named below).

**The R-labelled congruence PARTIAL** (exactly on the static patch `(r_h, r_c)`, split at
`f'(R) = 0`, both endpoints null, crossing both horizons at finite proper time).

**CLOCK REGULAR ACROSS EITHER BIFURCATION SPHERE AND STATIONARY REFUTED** — for every clock `T` and
every `kappa`, `xi(T)|_{B_i} = 0`; the obstruction is `kappa`-independent, so no clock whatsoever has
the record's unit static rate at either bifurcation sphere.

**STATIONARY POINT OF THE ACTION AT EACH ROOT PROVED MODULO continuity** (scope: `P = 0`,
`lambda = 0`, `Lam > 0`, `Ein = 0` from the record's `BHS1H.A5.sds_einstein`; the Novikov-chart and
continuity step is paper-grade and cited, not re-proved).

**OPEN (Lean form of the conformal-factor limit at each root)**, **OPEN (Lean IFT / Gaussian-normal
steps)**, **OPEN (Lean form of the SdS ladder / maximal extension)**.

Scope of every proved statement: `M > 0`, `Lam > 0`, `r > 0`, `0 < Lam < 1/(9M^2)` where two roots
are claimed, the record's `f = 1 - 2M/r - Lam r^2/3` (`BHS1H.A5.fS M Lam`, proved equal at
`QW5B7L.fL_eq_record`). `r = 0` is not covered and is not claimed. `Lam = 0` enters only as a control.
The conformal factor is computed in the normalization named in §7; maximality, the isometry
classification, the Lean implicit-function/Gaussian-normal steps and the Lean limit of the conformal
factor are NOT attempted and are named OPEN.

## 1. The record's form and the lane module

The record's static spherical vacuum form with a cosmological constant is the record's own `f`:

    ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2,   f(r) = 1 - 2M/r - Lam r^2/3,   xi = d_t,   g(xi,xi) = -f.

The lane's `fL` is that function and is proved equal to `BHS1H.A5.fS M Lam r`
(`QW5B7L.fL_eq_record`). The multiplied-out cubic `fw = r f` is continuous on all of `R` and carries
the whole root analysis: `fw = r - 2M - Lam r^3/3` (`fw_expanded_form`) and the difference identity

    fw y - fw x = (y - x)(1 - Lam (y^2 + xy + x^2)/3)          (`fw_sub_fw`, exact residual 0).

At a root `r != 0`, `3r - 6M - Lam r^3 = 0` (`cubic_at_root`), which is the only root relation used
below.

## 2. Q1 — exactly two positive roots (T3, T4)

For `M > 0`, `Lam > 0`, `9 Lam M^2 < 1`:

- `fw(2M) = -8 Lam M^3/3 < 0` (`fw_at_2M`); `fw(3M) = M(1 - 9 Lam M^2) > 0` (`fw_at_3M`);
  `fw(3/sqrt Lam) = -6/sqrt Lam - 2M < 0` (`fw_at_3_over_sqrtLam`). All exact.
- `3M < 1/sqrt Lam` (`three_M_lt_inv_sqrt`), so the three bracket points are ordered.
- IVT on `[2M, 3M]` and `[3M, 3/sqrt Lam]` gives roots `r_h in (2M, 3M)` and `r_c in (3M, 3/sqrt Lam)`
  (`exists_root_black`, `exists_root_cosmo`).
- `fw` is strictly increasing on `(0, 1/sqrt Lam)` and strictly decreasing on `(1/sqrt Lam, inf)`
  (`fw_strictMonoOn`, `fw_strictAntiOn`), both from the difference identity with
  `Lam (y^2+xy+x^2) < 3` resp. `> 3`; hence at most one root in each interval
  (`root_unique_up`, `root_unique_down`).

**`exists_two_roots`**: there are `r_h, r_c` with `2M < r_h < 3M < r_c < 3/sqrt Lam`, both roots of
`f`, and EVERY positive root equals one of them. So there are exactly two, and no others.

The record's sample `M = 1`, `Lam = 1/100` is instantiated twice. `sample_two_roots` brackets the
roots in `(2, 3)` and `(3, 30)`; `sample_bracket_black` / `sample_bracket_cosmo` prove the rational
sign changes

    f(2.02) = -0.0037003432343234323432 < 0 < f(2.03) = 0.0010419917898193760263,
    f(16.2) =  0.0017432098765432098765 > 0 > f(16.3) = -0.0083327198364008179959,

and `sample_two_roots_tight` proves, by IVT plus the two uniqueness lemmas, that the sample's two
positive roots lie in `(2.02, 2.03)` and `(16.2, 16.3)` and are the only two. This is the Lean-side
pin on the 30-digit numbers of §9.

## 3. Q2 — the surface gravities in closed form (T5–T7)

`f'(r) = 2M/r^2 - 2 Lam r/3` (`hasDerivAt_fL`), and at a root `f'(r) = 2(3M - r)/r^2`
(`deriv_at_root`), so the root is simple unless `r = 3M` (`deriv_ne_zero_at_root`). The three closed
forms are proved at every positive root:

    |f'|/2 = |3M - r|/r^2 = |1 - Lam r^2|/(2r)                    (`kappa_closed`, `kappa_closed_patch`),

and, in terms of the two roots only with `Q = r_h^2 + r_h r_c + r_c^2`,

    kappa_h = (r_c - r_h)(r_c + 2 r_h)/(2 r_h Q),   kappa_c = (r_c - r_h)(r_h + 2 r_c)/(2 r_c Q)

as the division-free identities `(3M - r_h) 2Q = r_h (r_c-r_h)(r_c+2r_h)` and
`(r_c - 3M) 2Q = r_c (r_c-r_h)(r_h+2r_c)` (`kappa_root_forms`), resting on the two root-only
relations `Lam Q = 3` (`Lam_mul_Q`) and `2M Q = r_h r_c (r_h + r_c)` (`two_M_from_roots`).

Both surface gravities are positive (`kappa_pos_black`, `kappa_pos_cosmo`), and

    kappa_h < 1/(4M)   strictly          (`kappa_lt_schwarzschild`),

with equality `(3M - r)/r^2 = 1/(4M) <=> r = 2M` (`kappa_eq_schwarzschild_iff`): the `Lam = 0` value
is the limit `r_h -> 2M`, never attained at `Lam > 0`. The `Lam -> 0` control compiles:
`|3M - 2M|/(2M)^2 = 1/(4M)` (`kappa_schwarzschild_control`).

The signs of `f'` at the roots are also frozen names, because they are `eps_i` of Q5:
`f'(r_h) > 0` (`deriv_pos_black`, `eps_h = +1`) and `f'(r_c) < 0` (`deriv_neg_cosmo`,
`eps_c = -1`).

## 4. Q3 — the sign structure (T8)

`f(3M) = 1/3 - 3 Lam M^2 > 0` under the critical bound (`fL_three_M`, `fL_pos_three_M`,
`fL_at_3M`). With `f` continuous and `r f = fw`:

    f < 0 on (0, r_h),   f > 0 on (r_h, r_c),   f < 0 on (r_c, inf)

(`fL_neg_below`, `fL_pos_patch`, `fL_neg_above`), i.e. `xi` is timelike exactly on the static patch
and spacelike outside it (§5).

At and beyond the critical value there is no positive root: `f <= 0` on all of `r > 0` when
`1 <= 9 Lam M^2` (`fL_nonpos_of_crit`, from `nineLamMsq_lt_one`: `f > 0` anywhere forces
`9 Lam M^2 < 1`). At the degenerate (Nariai) value `Lam = 1/(9M^2)` the triple point is `r = 3M`:
`f(3M) = 0` (`nariai_root`), `f'(3M) = 0` (`nariai_deriv_zero`), `kappa = 0`
(`nariai_kappa_zero`).

## 5. Q4 — the Killing field at each root (T9, T10)

In the horizon-`kappa` Kruskal chart the static Killing field is `xi = kappa (V d_V - U d_U)`
(`xiU`, `xiV`). For `kappa != 0`, `xi` vanishes EXACTLY at `U = V = 0` (`xi_zero_iff`): zero exactly
on that horizon's bifurcation sphere, nowhere else in that chart. On the horizon itself `{U = 0}`
(e.g. `V = 1`) it is null but NOT zero as a vector (`xi_nonzero_on_horizon`).

In the static chart `g(xi,xi) = -f` (`xi_norm_static`, `xiNorm`): zero on each horizon
(`xi_null_at_root`), negative (timelike) exactly on the static patch (`xi_timelike_on_patch`),
positive (spacelike) outside it (`xi_spacelike_outside`).

So the answer to the task's question is: `xi` is zero exactly on the TWO bifurcation spheres, NOT on
the horizons themselves; on the horizons it is null and non-zero.

## 6. Q5 — one Kruskal identity, two roots (T12)

For every real `f`, `kappa != 0`, `Omega, U, V` with `Omega kappa^2 U V = f`:

    -f dt^2 + dr^2/f = -Omega (kappa U (dt - dr/f))(kappa V (dt + dr/f))       (`kruskal_metric_gen`),

one identity, no `Lam = 0` restriction, hence valid at the black-hole root and at the cosmological
root alike with that root's own `kappa` (`kruskal_metric_sds`, instantiated for `fL`).

What changes between the two charts is exactly the sign of `f'(r_i)`:

- `eps_h = +1`, `eps_c = -1` (§3). With `dr_*/dr = 1/f`, `r_* -> -infinity` at `r_h` and
  `r_* -> +infinity` at `r_c`: the tortoise covers the static patch as an interval, and the maximal
  extension is a LADDER of regions, not the four-region diamond.
- The conformal factor of the horizon-`i` chart is `Omega_i = f e^{-2 kappa_i eps_i r_*}/kappa_i^2`
  (§7). In the `Lam -> 0` limit the black-hole chart reduces to the QW4 one
  (`Omega(2M) = 16 M^2/e`).
- The region structure at each root is the one the sign of `f` dictates: at `r_h` the chart
  continues into `f < 0`, at `r_c` into `f < 0` again, so each horizon's Kruskal chart has the two
  signs of `UV` on its two sides, exactly as at `Lam = 0` but on the `f`-intervals of §4.

## 7. T15 — the conformal factor at each root

Computed with `r_* = -(3/Lam)[A_h ln|r-r_h| + A_c ln|r-r_c| + A_3 ln|r-r_3|]` (partial fractions;
`r_3 = -(r_h+r_c)`; additive constant 0) and `A_i = r_i/((r_i-r_j)(r_i-r_k))`. Two exact facts drive
the limit:

- the partial-fraction coefficient matches the root's surface gravity, `(3/Lam) A_i = -1/(2 kappa_i
  eps_i)`, verified at 50 digits (exponent `-1.0000...` at both roots), so the `|r-r_i|^{-1}` from
  the exponential cancels the `(r-r_i)` from `f`;
- the residual regular part is analytic and non-zero, so the limit is finite and positive.

Exact series (sympy), with `u = r - r_i`, `fp0 = 2 kappa eps`, `a1 = f''/(2fp0)`, `a2 = f'''/(6fp0)`,
`a3 = f''''/(24fp0)`:

    f = fp0 u (1 + a1 u + a2 u^2 + a3 u^3),
    r_* = 1/(fp0 u) + C + s1 u + s2 u^2 + s3 u^3,   s1 = -a1/fp0, s2 = (a1^2-a2)/(2fp0), s3 = (-a1^3+2a1a2-a3)/(3fp0),
    Omega kappa^2 e^{fp0 C} = 2 kappa (1 + c1 u + c2 u^2 + c3 u^3),

with `c1 = -(2 Lam/3 + 4M/r_i^2)/fp0`, `c2 = (Lam^2 r_i^6 + 12 Lam M r_i^3 + 36 M^2 + 27 M fp0 r_i^2)/(9 fp0^2 r_i^6)`,
`c3 = 8M(-Lam r_i^3 - 6M - 3 fp0 r_i^2)/(9 fp0^2 r_i^7)`. The constant term of the bracket is exactly
`1` (`series_leading_unity`, residual 0): no negative powers, and the leading coefficient is
`2 e^{-2 kappa_i eps_i C_i}/kappa_i`, finite and positive.

At the sample, `C_h = -2.814234708285401297449995523378`,
`C_c = 33.342119855850024542538064840661`, hence

    Omega_h = 32.008307142551968944623077248027,   Omega_c = 1135.7371797199643016303617780751.

The raw values at `|r-r_i| = 1e-8, 1e-15, 1e-25` approach these from below with signed relative
differences `-1.0285885e-8, -1.0285885e-15, -1.0285885e-25` (root h) and
`-7.5658103e-10, -7.5658104e-17, -7.5658103e-27` (root c) — the `O(delta)` first-order approach,
reported, not smoothed (see `DEPARTURES.md` §4). The limit itself is verified by 3-point Richardson
extrapolation (`4.2e-20` and `1.1e-24` relative) and by the exact series: the four-term truncation
leaves residuals `1.68e-17, 1.68e-21, 1.68e-25` (root h) and `5.19e-23, 5.19e-27, 5.19e-31` (root c)
at `u = 1e-4, 1e-5, 1e-6`, i.e. `O(u^4)`.

`Lam -> 0` control, exactly: with the standard Schwarzschild `r_* = r + 2M ln(r/2M - 1)`,
`C_0 = 2M(1 - ln 2M)` and `2 e^{-C_0/(2M)}/(1/(4M)) = 16 M^2/e` (sympy residual 0; `M = 1`:
`5.8860710587430771455`).

## 8. Q6 — the clock at the outer root (T16)

### (a) The `R`-family exists exactly on the static patch

Observers at rest on `Sigma_0 = {t = 0}` at radius `R` have `E^2 = f(R)`; they are timelike iff
`f(R) > 0`, i.e. iff `r_h < R < r_c` (`at_rest_timelike_iff`). At `R -> r_i` the "observer" is null
(`E^2 = f(R) -> 0`: `f(r_h+1e-6) = 4.7287e-7`, `f(r_c-1e-6) = 1.0051e-7`). The congruence is defined
exactly on the static patch and nowhere else.

### (b) The split at `f'(R) = 0`, and the crossing of both roots

`r''(0) = -f'(R)/2`, and `f'(R) < 0 <=> Lam R^3 > 3M` (`fp_neg_iff`), `r''(0) > 0 <=> Lam R^3 > 3M`
(`accel_sign`); the zero-acceleration point is `R = r_m = (3M/Lam)^{1/3}` (`accel_zero_iff`), the
maximum of `f`. At the sample `r_m = 6.6943295008216952188265932463993`, `Lam r_m^3 = 3` exactly,
`f(r_m) = 1 - (9 Lam M^2)^{1/3} = 0.5518595253442835291`.

- `R < r_m` (e.g. `R = 4`): `r''(0) = -0.0491666666666666667 < 0`, the observer falls inward and
  crosses `r_h`.
- `R > r_m` (e.g. `R = 10`): `r''(0) = +0.0233333333333333333 > 0`, the observer expands outward and
  crosses `r_c`.

At either root the crossing speed is `(dr/dtau)^2 = f(R) > 0`
(`crossing_speed_pos`; `f(4) = 0.44666666666666666667`, `f(10) = 0.46666666666666666667`), so the
congruence DOES reach the cosmological root, from inside. The crossing times are finite (the
integrand is integrable at both ends; it is finite at the horizon and has an integrable
`(R-r)^{-1/2}` turning-point singularity):

| family | crossing time | value | three-quadrature spread |
|---|---|---|---|
| `R = 3` inward to `r_h` | `tau_h(3)` | `4.1063496443057950703` | `1.3e-15` |
| `R = 4` inward to `r_h` | `tau_h(4)` | `7.94254136997224449` | `9.2e-16` |
| `R = 6` inward to `r_h` | `tau_h(6)` | `22.721154457666023082` | `7.7e-16` |
| `R = 10` outward to `r_c` | `tau_c(10)` | `21.127794635217337567` | `1.1e-15` |
| `R = 15` outward to `r_c` | `tau_c(15)` | `7.248568936655452209` | `1.6e-15` |

(Three quadrature evaluations: raw tanh-sinh, theta-substituted tanh-sinh, and Gauss-Legendre with
200 nodes; the last is an independent method, and all three agree to `1.7e-15`.)

The `R = r_m` observer is the static geodesic: `f'(r_m) = 0`, zero acceleration, and
`f(r_m) - f(r) > 0` at every other sampled radius of the patch — a particle placed at rest there
stays at rest (`rm_is_static_geodesic`).

### (c) The Gaussian-normal clock, and non-stationarity

The Novikov chart of the patch is `(tau, R, theta, phi)` with `g_tautau = -1` identically (geodesic
normalization), `g_tauR = 0` identically (the geodesics are normal to the time-symmetric slice), and
`g_RR = (d_R r)^2/f(R)`. At `tau = 0`, `d_R r = 1` and `g_RR = 1/f(R)`, the induced metric of
`Sigma_0`. Hence `Q(tau) = 1` (`g^{tau tau} = -1`) and `A = 0` (`Gamma^tau_tautau = 0`: `g_tautau`
constant and `g_tauR = 0`). `Sigma_0` is spacelike at both bifurcation spheres: its normal is `d tau`
with `g^{tau tau} = -1 != 0`, and in the horizon-`i` Kruskal chart `Sigma_0 = {U_i + V_i = 0}` with
`tau = (U_i+V_i)/sqrt(Omega_i) + O(3)`, coefficients `0.1767537543067498731` (root h) and
`0.02967297416193143149` (root c), both non-zero.

The chart is NOT stationary: `g_RR` depends on `tau`. Two frozen samples (frozen before the run):

| sample | `tau` | `w = d_R r` | `g_RR` | `dg_RR/dtau` |
|---|---|---|---|---|
| `(M, Lam, R, r) = (1, 1/100, 4, 3)` | `6.0102676359936875106` | `1.8031620412720668801` | `7.2792388367562246777` | `2.8396102132220242083` |
| `(M, Lam, R, r) = (1, 1/100, 10, 12)` | `12.655391253445876122` | `1.4423614508763403416` | `4.4580140463730747548` | `0.44701631748923016558` |

Both exceed the frozen threshold `|dg_RR/dtau| > 1e-6` by more than five orders of magnitude. At
`tau = 0` the derivative is identically 0 by the `tau -> -tau` symmetry (the initial data
`r = R, dr/dtau = 0` is even in `tau`, so `r` and `w` are even and `g_RR` is even); this is stated,
not hidden. `w` is the implicit derivative of the exact crossing time `tau(r,R)`, Richardson-
extrapolated over `delta = 1e-4, 1e-5, 1e-6` (three values agree to `1.1e-18` / `2.4e-19`); an
independent RK4 of the variational equation agrees to `5.6e-6` / `4.0e-6` (its convergence is slow;
reported in `DEPARTURES.md` §5).

So the Novikov construction extends to the outer root, and the regular-clock/stationary statements
become: the clock is regular at BOTH bifurcation spheres and has `Q = 1`, `A = 0`, but it is NOT the
record's static clock and the chart is not stationary.

### (d) The `kappa`-independent obstruction

For every clock `T` and every `kappa`, `xi(T)|_{U=V=0} = 0` (`xiT_at_B`), hence
`not forall U V, xiT kappa T U V = 1` (`no_unit_rate_clock`). The proof uses no hypothesis on `T`
and no hypothesis on `kappa`: the obstruction is structural. So "regular across the bifurcation AND
stationary" is REFUTED at BOTH roots, and the stealth/stationary-point statement of QW4's Reading A
extends to both.

### The stationary point of the action

CITED, not re-proved: the record's `BHS1H.A5.sds_einstein` (`G_bc + Lam g_bc = 0` for
Schwarzschild–de Sitter on the PG chart, from first principles) and
`BHS1H.A5.stealth_covariant` (every covariant equation of (A) at `P = 0`, `lambda = 0` vanishes on
the SdS chart, with `Q = 1`). The Novikov chart is the same metric in different coordinates, and
`Q = 1`, `A = 0` by §8(c); the four densities are smooth on the dense chart domain and vanish there,
so they vanish at each bifurcation sphere by continuity. Hence: STATIONARY POINT OF THE ACTION AT
EACH ROOT PROVED MODULO continuity. The Lean statement of the Novikov-chart/continuity step is OPEN.

## 9. Numbers, with sources

Every number below is a reading of `qd_lambda_verify.py` -> `QW5_B7_LAMBDA_results.json` / `.out`
(exact sympy plus 50-digit mpmath) or of `sds_clock.py` -> `sds_clock.json` / `sds_clock.out`, or of
the Lean captures `qw5b7_build.out`. None is hand-typed. Hypothesis set: `M = 1`, `Lam = 1/100`,
`r > 0`, `f = 1 - 2M/r - Lam r^2/3`; the roots are the two positive roots of `r^3 - 300 r + 600 = 0`.

| quantity | value | source |
|---|---|---|
| `r_h` | `2.027793946151302277684945176711` | `rh_32` |
| `r_c` | `16.217354832407434455056755586075` | `rc_32` |
| `r_3 = -(r_h+r_c)` | `-18.245148778558736732741700762786` | `r3_32` |
| `r_h` residual | `1.34e-61` | `rh_residual` |
| `r_c` residual | `1.24e-60` | `rc_residual` |
| `kappa_h` | `0.23643440669587026311038029259262` | `kappa_h_32` |
| `kappa_c` | `0.050255605628877811009485383689812` | `kappa_c_32` |
| `Q = 3/Lam` | `300.0` exactly | `Q`, `Lam_mul_Q_sample` |
| `2M Q - r_h r_c (r_h+r_c)` | `0.0` | `twoM_from_roots_sample` |
| `f(3M)` | `0.3033333333333333333333333` | `f_3M_sample` |
| `r_m` | `6.6943295008216952188265932463993` | `r_m`, `r_m_sample` |
| `f(r_m)` | `0.5518595253442835291252518` | `f_max_sample` |
| `C_h` | `-2.814234708285401297449995523378` | `C_h` |
| `C_c` | `33.342119855850024542538064840661` | `C_c` |
| `Omega_h` | `32.008307142551968944623077248027` | `Omega_closed_h` |
| `Omega_c` | `1135.7371797199643016303617780751` | `Omega_closed_c` |
| `Omega_h` Richardson limit rel. | `4.2e-20` | `Omega_h_rich_1.0e-6_rel` |
| `Omega_c` Richardson limit rel. | `1.1e-24` | `Omega_c_rich_1.0e-6_rel` |
| `c1, c2, c3` at `r_h` | `-1.0285885343351583244, 0.63971800103102657473, -0.33601015370236142943` | `series_h_relcoeffs` |
| `c1, c2, c3` at `r_c` | `0.07565810350707351592, 0.00099953132268611548456, 9.1415125805569104683e-6` | `series_c_relcoeffs` |
| `Omega(2M)`, `Lam -> 0` | `5.8860710587430771455` (`16 M^2/e`) | `Omega_Lam0_M1` |
| `tau_h(3)` | `4.1063496443057950703` | `tau_R3_raw` |
| `tau_h(4)` | `7.94254136997224449` | `tau_R4_raw` |
| `tau_h(6)` | `22.721154457666023082` | `tau_R6_raw` |
| `tau_c(10)` | `21.127794635217337567` | `tau_R10_raw` |
| `tau_c(15)` | `7.248568936655452209` | `tau_R15_raw` |
| `dg_RR/dtau`, `(R,r)=(4,3)` | `2.8396102132220242083` | `frozen_R4_r3_dgRR_dtau` |
| `dg_RR/dtau`, `(R,r)=(10,12)` | `0.44701631748923016558` | `frozen_R10_r12_dgRR_dtau` |
| `tau` coefficient at `B_h`, `B_c` | `0.1767537543067498731`, `0.02967297416193143149` | `tau_linear_coeff_h/_c` |
| `Lambda -> 0` cycloid control | `7.2713100629622790606` vs `7.2713100629045563446`, rel `7.9e-12` | `tau_Lam0_quad`, `tau_Lam0_cycloid` |
| peak child RSS | `6084.7 MiB` | `qw5b7_build.out` |

Cross-check against the record's printed numbers (a cross-check target, not a source): relative
differences `1.37e-16` (`r_h`), `2.81e-17` (`r_c`), `1.32e-17` (`kappa_h`), `2.01e-17` (`kappa_c`).
Every closed form of `kappa` agrees with `|f'|/2` to at worst `1.6e-61` relative (two of them are
exactly identical at 50 digits).

## 10. The Lean build

`build_qw5b7.py <empty folder outside the repository>` — from source, one Lean process at a time,
the record's lake build folder OFF `LEAN_PATH` (only Mathlib and its dependencies on it):

- `BHS1.H.Covariant` (the record module that carries `BHS1H.A5.fS`): exit 0, 44.0 s, 0 errors,
  0 sorry warnings.
- `QW5B7_Lambda`: exit 0, 17.8 s, 0 errors, 0 sorry warnings.
- Axiom audit over every theorem under `QW5B7L`: **82 theorems, non-standard 0**; every axiom list
  is `subset {propext, Classical.choice, Quot.sound}`; no `sorryAx`.
- Lane source scan (comment-stripped): `sorry / admit / axiom / native_decide / unsafe /
  implemented_by` lines: **0**.
- Twins: **4/4 FAIL as required**, each with a `Type mismatch` error inside the twin file
  (`TWIN_A_one_root`, `TWIN_B_schwarzschild_kappa`, `TWIN_C_cosmo_static`,
  `TWIN_D_unit_rate_clock`).
- Controls: **4/4 COMPILE** (`CONTROL_A_two_roots`, `CONTROL_B_kappa_below`,
  `CONTROL_C_f_neg_above`, `CONTROL_D_no_unit_rate`).
- Record anchors: 1 record source in the import closure, SHA-256 unchanged before = after.
- Peak child resident set size (getrusage `RUSAGE_CHILDREN`): **6084.7 MiB**; total wall 167.2 s.

The module declares 79 theorems/lemmas (the audit counts 82 including the three `def` equation lemmas
`fL.eq_1`, `xiU.eq_1`, `xiV.eq_1`).

## 11. OPEN, not attempted

- **OPEN (Lean form of the conformal-factor limit at each root).** The limit is exact in sympy and at
  50 digits (§7); the Lean statement of `Omega_i -> 2 e^{-2 kappa_i eps_i C_i}/kappa_i` is not written.
- **OPEN (Lean IFT / Gaussian-normal steps).** The smoothness of `tau` and `d tau != 0` at `B_i` are
  paper-grade (normal exponential map) and numerically evidenced (§8c); not in Lean.
- **OPEN (Lean form of the SdS ladder / maximal extension).** The ladder of regions and the maximal
  extension at `Lam > 0` are described, not constructed.
- **OPEN (stationary-point continuity step).** The extension of the record's `stealth_covariant` to
  the Novikov chart at `B_i` is cited/papers, not Lean.
- Not attempted at all: maximality, the isometry classification, `r = 0`, any gate word.
- No `a0` enters this lane. Footings are not pooled; nothing here is a footing-dependent statement.

## 12. Words, once

- LAMBDA>0 STRUCTURE PROVED (scope).
- NOVIKOV CLOCK AT THE COSMOLOGICAL ROOT PROVED MODULO the Gaussian-normal step (scope).
- The R-labelled congruence PARTIAL (exactly on the static patch, split at `f'(R) = 0`, both
  endpoints null, crossing both horizons at finite proper time).
- CLOCK REGULAR ACROSS EITHER BIFURCATION SPHERE AND STATIONARY REFUTED.
- STATIONARY POINT OF THE ACTION AT EACH ROOT PROVED MODULO continuity (scope: `P = 0`,
  `lambda = 0`, `Lam > 0`, `Ein = 0` from the record's `BHS1H.A5.sds_einstein`).
- OPEN (Lean form of the conformal-factor limit at each root); OPEN (Lean IFT / Gaussian-normal
  steps); OPEN (Lean form of the SdS ladder / maximal extension).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
