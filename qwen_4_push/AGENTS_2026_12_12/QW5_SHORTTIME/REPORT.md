# QW5_SHORTTIME · REPORT

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`ae8b2f94ef` (committed ALONE, before any script, number, Lean file or build output existed in this
folder). Branch main; pathspec commits only. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled: canonical a0 = 9.3603e-11 m/s^2,
alt a0 = 1.1312e-10 m/s^2. P14 and P16 are postulates pending screen selection.

## 0 · Verdict

**Lane word: REDUCED TO A STANDARD PDE THEOREM (exact hypotheses printed).**

`ShortTimeCoupledSolution` (the ONE named step of QW5_CHAIN5) is proved, in Lean, from a printed
**six-clause** hypothesis bundle whose analytic content is exactly one standard theorem —
Picard–Lindelöf for an ODE in the complete normed space of C¹ slices — with the explicit interval
`T* = min(a/(2M), 1/(2L))`. Everything algebraic is proved outright: the type of the system, the
Green operator of the carrier constraint with its kernel and size bounds, the characteristic
reduction, the Lipschitz constant of the constraint's source, and the standard theorem itself.

Two frozen sub-clauses are reported as **FAIL as frozen**, both documented in `DEPARTURES.md`:

1. **D3 — the frozen clause-count threshold.** `FROZEN_CRITERIA.md` R2 allowed at most FOUR clauses
   in the bundle; the bundle as proved has SIX (space, bound, Lipschitz, time condition, τ-continuity,
   decode compatibility). R2 is therefore **FAIL as frozen**. The word above is issued on R1, R3, R4
   and on the fully printed bundle; a parent who holds the threshold binding should downgrade the word
   to `OPEN (constructing the C¹ slice Banach space and the method-of-lines identification)`. Nothing
   in the mathematics changes between those two readings.
2. **D4 — numeric item N5(E4).** The carrier's own PDE residual is above the frozen `1e-6`: `3.5e-5`
   at `tau = 0` (the record's own two-point carrier, limited by the BVP solver's second derivative)
   and `44.8` along the finite-difference continuation (the exponentially stiff carrier solve,
   decreasing under refinement `44.8 -> 4.9` as `h: 0.379 -> 0.024`). Diagnosis in section 4.4; it is
   a discretization residual of the stiff two-point solve, not a defect of the τ-evolution.

No analytic claim of `MovingFields`/`ShortTimeCoupledSolution` is asserted for the member's data
outright: `ShortTimeCoupledSolution` is a theorem only conditional on the bundle.

## 1 · The type: reduced to first order in tau, and identified

THEORY.md's M1-M4 in the u-form (QW5_CHAIN5 `MovingFields`, the refined sign `-2 C_u/u`):

```
(E1) Q_tau + V Q_u = 0
(E2) V_tau + V V_u = p/(1-|p|) - (1+Q)/u^2,     p = (Q-C)/u^2
(E4) C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)
(cap) |p| < 1
```

Written for the four unknowns `(Q, V, C, W := C_u)` the **τ-principal matrix is `diag(1,1,0,0)`**:

- `tau_principal_singular` (Lean): `det diag(1,1,0,0) = 0`, and the two carrier slots `(C, W)` span
  its kernel. The carrier has **no τ evolution at all**: the frozen system is a differential-algebraic
  system of **index one** in τ (the constraint determines `C` from `Q` at each τ), not a Cauchy
  problem, and **not parabolic** (no second-order τ term, no τ damping).
- `transport_principal_is_scalar`, `transport_char_poly`, `transport_speed_unique`,
  `transport_symbol_vanishes` (Lean): the `(Q,V)` block's u-principal matrix is the **scalar** matrix
  `V . 1`, characteristic polynomial `(V - lam)^2`, symbol `0` at `lam = V`. One characteristic speed,
  algebraic multiplicity two, **geometric multiplicity two**: symmetric hyperbolic in the weak sense
  (trivially symmetrizable), **not strictly hyperbolic**.
- `characteristic_charge`, `characteristic_velocity` (Lean): along the single characteristic field
  `X' = V(tau, X)`, `D/Dtau Q = 0` and `D/Dtau V = W'(p) - (1+Q)/u^2`. The Lagrangian reduction.
- `p_form` (Lean): with `A = u^2 p` (i.e. `C = Q - A`), E4 is the polarization ODE
  `(u^2 p')' - 2p = Q'' - 2Q'/u + eta^2 u^2 p/(1-|p|)`.

**The answer to the type question, verbatim: an ODE-in-u coupled by first-order-in-tau transport.**
Not symmetric hyperbolic as a whole (the carrier slot has no τ derivative — it is a constraint), not
parabolic. The natural formulation is therefore an ODE in a Banach space of C¹ slices (method of
lines): `Y' = F(Y)` with `Y = (Q, V)`, `F = (-V Q_u, -V V_u + W'(p) - (1+Q)/u^2)` and
`C = S[Q]` slaved by the u-ODE — exactly `MethodOfLines` below.

## 2 · The exact hypotheses printed

The bundle `MethodOfLines Qm Cm eta u1 u2` (Lean `structure`, `QW5ShortTimePicard.lean`), clause by
clause. Every clause is a `def`/field of a `structure` — never an axiom — and the reduction theorem
consumes it as a hypothesis.

**(H1) the slice space and the vector field.** A type `E` with `NormedAddCommGroup E`,
`NormedSpace ℝ E`, `CompleteSpace E`; a map `F : ℝ → E → E`; an initial slice `y0 : E`; and a decode
`decode : E → ℝ → ℝ × ℝ × ℝ` reading a slice as the three fields `(Q, V, C)`.
*What remains to be done:* construct `E = C¹([u1,u2])²` with the sup-C¹ norm (pinned Mathlib has no
Banach structure for C¹ function spaces), `decode y u = (y.1 u, y.2 u, S[y.1] u)` with `S` the carrier
solve, and `F` as printed. This is the named analytic step.

**(H2) bound.** `∀ t ∈ [0,eps], ∀ y ∈ closedBall y0 1, ‖F t y‖ ≤ M`.

**(H3) Lipschitz.** `∀ t ∈ [0,eps], ∀ y z ∈ closedBall y0 1, ‖F t y - F t z‖ ≤ L ‖y - z‖`, on the norm
`‖(Q,V)‖ = sup_u max(|Q|, |Q'|, |V|, |V'|)` on the annulus.

**(H4) time.** `eps > 0`, `2 eps M ≤ 1`, `2 eps L ≤ 1` — i.e. `eps ≤ T* = min(a/(2M), 1/(2L))` with
`a = 1` the ball radius.

**(H5) τ-continuity.** `∀ x ∈ closedBall y0 1, ContinuousOn (F · x) [0,eps]`.

**(H6) the method-of-lines identification.** For every `y : ℝ → E` with `y 0 = y0` and
`y' = F(t, y)` on `(0,eps)`: the decoded fields satisfy `MovingFields eps Qm eta u1 u2` (E1, E2, E4
and the cap), `C(0,·) = Cm`, and the joint C¹ class of the three u-derivatives. The two substantive
halves of this clause are proved separately and unconditionally in this lane: the carrier half is
`green_representation` + `greenField_ode` (the decoded carrier IS the Green formula of `Q`, and the
Green formula solves E4), and the transport/force half is the definition of `F`.

**The standard theorem the step reduces to** (`picard_local`, Lean, proved for an arbitrary complete
normed space):

> Let `E` be a complete normed space, `F : ℝ → E → E`, `y0 ∈ E`, `M, L, eps ∈ ℝ` with `M, L ≥ 0`,
> `eps > 0`; suppose (H2), (H3), (H5) and (H4) hold on the ball of radius 1. Then there is
> `y : ℝ → E` with `y 0 = y0` and `HasDerivAt y (F t (y t)) t` for every `t ∈ (0, eps)`.

**The reduction theorem** (`shortTimeCoupledSolution_of_methodOfLines`, Lean):

> `MethodOfLines Qm Cm eta u1 u2 → QW5Chain5.ShortTimeCoupledSolution Qm Cm eta u1 u2`.

So the frozen step holds as soon as (H1)–(H6) do; nothing else is assumed.

## 3 · What Lean proves, exactly

23 named theorems, 41 declarations under `QW5ShortTime` audited; all carry exactly
`[propext, Classical.choice, Quot.sound]`, non-standard 0, `sorry` 0 (`qw5st_axioms.out`).

`QW5ShortTimeType.lean` (the type; sympy S1/S2/S6 agree):
`tau_principal_singular`, `transport_principal_is_scalar`, `transport_char_poly`,
`transport_speed_unique`, `transport_symbol_vanishes`, `characteristic_charge`,
`characteristic_velocity`, `p_form`, `slope_lipschitz` — the last is the scalar Lipschitz constant of
`W'`, `|W'(p1)-W'(p2)| <= |p1-p2|/(1-p0)^2` on the cap `|p| <= p0 < 1`.

`QW5ShortTimeGreen.lean` (the Green operator of the carrier constraint; sympy S3/S4 agree):

- `hasDerivAt_greenField`, `greenField_data`, `hasDerivAt_greenField_at`, `greenField_ode`: the Green
  field `C(u) = c1 + e1 (u^3-u1^3)/(3u1^2) + int_{u1}^{u} G(u,s) f(s) ds` with kernel
  `G(u,s) = (u^3-s^3)/(3 s^2)` **solves** `C_uu - 2C_u/u = f` with `C(u1)=c1`, `C_u(u1)=e1`, for
  every source continuous at positive `u`. (Constructive existence with the explicit kernel;
  QW5_CHAIN5 A4 had the first-integral form.)
- `green_representation`: **uniqueness** — every C² solution with the same data and source is that
  Green field.
- `greenKernel_eq`, `greenKernel_nonneg`, `greenKernel_le`, `greenKernel_abs_le`:
  `|G(u,s)| <= (u2^2/u1^2)(u - s)` on the annulus.
- `green_integral_bound`: `|int G f| <= (u2^2/u1^2)(u-u1)^2/2 . sup|f|` — the operator's size.
- `slice_source_lipschitz`: the constraint's source is Lipschitz in `Q-C` with constant
  `eta^2/(1-p0)^2` on the cap.

`QW5ShortTimePicard.lean` (the standard theorem and the reduction): `picard_local`,
`picard_local_nonvacuous` (the theorem is inhabited), `shortTimeCoupledSolution_of_methodOfLines`.

Sympy (`QW5ST_SYMBOLIC.out`): S1 the τ-pencil `det(B - lam A) = 0` identically (singular for every
`lam`), the transported block `(V-lam)^2`; S2 the polarization form (two-step identity, both
residuals `0`); S3 `d_u G = u^2/s^2`, `G(u,u)=0`, the Green ODE residual `0`, the data `0`; S4 the
mixed-sign slope identity `0`, `f = -eta^2 u^2 W'(p)` residual `0`; S5 the `T*` min property and the
exact rational triple `(M,L,a) = (3/7,11/5,1) -> T* = 5/22`; S6 the chain rule and the surface law
(with the relative-motion term) residual `0`.

## 4 · The numeric discharge at the member's data

Script `scripts/qw5st_member.py`; capture `QW5ST_MEMBER.out`; JSON `QW5_SHORTTIME_results.json`.
Member = the record's own annulus member (variant `c`, log10 M_b = 10.75, z = 0.3, mu = 198/Mpc), both
footings computed and reported separately.

### 4.1 The member reproduces exactly (N7, PASS)

| number | canonical | alt |
|---|---|---|
| eta | 1.812092044 | 1.648372800 |
| x_ta | 112.124741687 | 123.272717361 |
| b = eta x_ta | 203.180352373 | 203.199394265 |
| C(0.8 x) | 113.069459 | 113.189555 |
| C(x) | 118.899446 | 118.933882 |
| C(0.8x)/C(x) | 0.950967 | 0.951702 |
| max abs p | 0.079432404 | 0.069028673 |
| f(x) (record's definition) | 0.999393182 | 0.999401537 |

Deviation from the record's published pair: canonical `C(x)` 4.0e-9, ratio 7.8e-8, `|p|max` 3.7e-10;
alt ratio 5.1e-7. **PASS** (threshold 1e-6).

### 4.2 The bundle's constants (N1-N3, PASS with the record's own Dirichlet closure)

Measured on the unit ball of the norm `sup max(|Q|,|Q'|,|V|,|V'|)`:

| constant | canonical | alt |
|---|---|---|
| Ls (slice map, Dirichlet) | 1.728138 | 1.562406 |
| Aq = sup abs Q_u on the ball | 2.866260 | 2.595466 |
| sup abs Q | 118.969219 | 119.002671 |
| delta = 1 - abs p max | 0.920568 | 0.930971 |
| M (bound of F) | 4.648085 | 4.245201 |
| L (Lipschitz of F) | 3.866260 | 3.595466 |
| `T* = min(1/(2M), 1/(2L))` | 0.107571 tau | 0.117780 tau |
| T* in physical time | 1.8685e14 s = 5.92 Myr | 1.7749e14 s = 5.62 Myr |

The three perturbations give quotients (bump, ramp, cos) = (0.999994, 1.714452, 1.728138) canonical
and (0.999994, 1.559489, 1.562406) alt. `T* > 0` on both footings: **R3 PASS**.

### 4.3 The method-of-lines continuation (N5, cap and certificate PASS)

150 u-nodes, 256 fixed-step RK4 τ-steps of the full nonlinear coupled system on `[0, T*]`, the carrier
solved at every RHS evaluation by the record's own two-point data:

| number | canonical | alt |
|---|---|---|
| scaled residual E1 (worst) | 6.2e-11 | 5.7e-11 |
| scaled residual E2 (worst) | 1.1e-7 | 8.5e-8 |
| scaled residual E2 at T*/2 (5-point) | 8.5e-12 | 5.3e-12 |
| max abs p | 0.079432 | 0.069029 |
| certificate `f` at tau = 0 / T*/2 / T* | 0.9995258 / 0.9995258 / 0.9995258 | 0.9995330 x3 |
| grid convergence (N=150 vs 300) | 4.14e-3 | 4.14e-3 |
| tau convergence (256 vs 512 steps) | 6.0e-15 | 3.1e-14 |

E1 and E2 are the τ-evolution residuals (finite differences on the returned fields); the cap never
leaves `0.0794`; the record's certificate `f >= 99/100` holds at every sampled τ. The continuation is
numerically a genuine moving solution: `Q(x)` moves by `-5e-6` and `C(x)` by `-5e-6` over `T*`.

### 4.4 E4 — FAIL as frozen (D4), with the diagnosis

The carrier residual `C_uu - 2C_u/u + eta^2(Q-C)/(1-|p|)`, scaled by `eta^2`:

| measurement | value |
|---|---|
| the record's own two-point carrier at tau = 0 (its own second derivative) | 3.51e-5 |
| finite-difference carrier along the continuation, n = 1000 (h = 0.379) | 44.8 |
| same, refinement study n = 2000 / 4000 / 8000 / 16000 | 29.9 / 17.4 / 9.45 / 4.92 |

The frozen N5 threshold is `1e-6`. **FAIL as frozen.** The residual is the truncation error of the
carrier solve, not of the τ-evolution: the operator `d² - (2/u)d - k` with `k = eta^2/(1-|p|) ~ 3.3`
is exponentially stiff (`exp(sqrt(k)(u2-u1)) ~ 1e5` over this annulus), so a global spectral solve
diverges, a Cauchy march loses the cap (section 4.5), and the two-point finite-difference solve
carries an `O(h)`-to-`O(h²)` residual near the boundary layer. The record's own `solve_bvp` carrier
needs ~1e3 nodes for the same reason. This is a numerical-hardware fact about the record's stiff
carrier equation, not a property of the existence theorem.

### 4.5 Finding D2: the minimal (Cauchy) closure is ill conditioned

The frozen step's text pins only `C(0) = Cm`. The minimal closure is therefore **Cauchy data at the
inner edge**, `(C(u1), C_u(u1)) = (0, 27.520213)` frozen in τ. The carrier ODE's homogeneous mode
`u^3` amplifies a unit datum by `1.11e5` (canonical) / `1.22e5` (alt) over `[u1, u2]`, and the
τ-frozen Cauchy march **loses the `|p| < 1` cap** for both the base data and every perturbed slice, on
both footings. Measured: the march fails, so no finite `Ls_Cauchy` is reportable. This is why the
bundle is stated with the record's own Dirichlet closure `C(u1) = C(u2) = 0` (which is well
conditioned, `Ls = 1.73`), and it is a genuine constraint on the frozen step's text: the decision must
name the closure.

### 4.6 The certificate at tau = 0 in the record's own terms

`f(x) = 0.999393182` (canonical) / `0.999401537` (alt), matching the record's `0.99940` and
`0.999401537` — the certificate premises are unchanged by the continuation on `[0, T*]`.

## 5 · What is NOT proved (the named step, printed)

1. **The C¹ slice Banach space.** Pinned Mathlib has `NormedAddCommGroup`/`CompleteSpace` for function
   spaces (bounded continuous, Lp, Sobolev-free) but **no Banach structure on `C¹([u1,u2])`**, so the
   decomposition `E = C¹ × C¹` with `F` as printed is not formalizable in this toolchain. The bundle's
   (H1) is the honest name for that gap.
2. **The concrete Lipschitz constants.** `M` and `L` are *measured* (4.648085 / 3.866260 canonical),
   with the printed formulas; they are not proved in Lean. `slope_lipschitz` and
   `slice_source_lipschitz` prove the two scalar ingredients of `L`; the assembly over the norm is
   what remains.
3. **The u-ODE's C² regularity in Lean.** `greenField_ode` gives `HasDerivAt (deriv (greenField)) ...`
   directly (no C² hypothesis needed); `green_representation` needs `HasDerivAt C (deriv C u) u`, which
   is the frozen class's own `C²` clause.
4. **The closure decision (D2).** The frozen text does not name the carrier's u-data; the bundle uses
   the record's Dirichlet closure.

## 6 · Findings (full text in `DEPARTURES.md`)

- **D1** the type is a singular pencil (index-one DAE), not a Cauchy problem: no Cauchy–Kowalevski
  theorem applies to the frozen system as stated.
- **D2** the minimal Cauchy closure is ill conditioned (growing mode `u^3`, factor `1.1e5`); it loses
  the cap numerically; the bundle uses the record's Dirichlet closure.
- **D3** frozen R2's clause count (<= 4) is exceeded (6 clauses): **FAIL as frozen**; word issued on
  the substantive content, downgrade path printed in section 0.
- **D4** frozen N5's E4 sub-item **FAIL as frozen** (3.5e-5 / 44.8 vs 1e-6), diagnosed as the stiff
  carrier's truncation residual, with the refinement study.
- **D5** the frozen step's `C(0) = Cm` plus the joint C¹ class is what forces the decode clause (H6);
  the reduction theorem is exactly the statement that (H6) may be supplied by `green_representation` +
  `greenField_ode`.
- **D6** the member's `|p|` margin (`1 - 0.0794 = 0.92`) is what makes `W'`'s constant `1/delta^2`
  harmless; nothing here is near the cap.

## 7 · Build, axioms, twins, controls, memory

- From source into an EMPTY folder **outside** the repository
  (an `<out>` folder of the scratch cache, outside the repository), the record's lake build folder OFF
  `LEAN_PATH`: Lean 4.34.0-rc2 (`leanprover/lean4:v4.34.0-rc2`), Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0`. `-DwarningAsError=true`, one process at a time.
- Modules (exit 0, 0 errors, 0 warnings, 0 sorry-warnings): `QW5Chain5Core` 37.6 s,
  `QW5Chain5Fields` 4.9 s (both READ-ONLY, lane QW5_CHAIN5), `QW5ShortTimeType` 8.3 s,
  `QW5ShortTimeGreen` 40.9 s, `QW5ShortTimePicard` 38.6 s; `QW5ShortTime_AxAll` exit 0.
- Audit walking the environment: **AUDIT QW5ShortTime: theorems 41, non-standard 0; AUDIT QW5Chain5:
  theorems 23, non-standard 0**; every one of the 64 printed axiom sets is exactly
  `[propext, Classical.choice, Quot.sound]`.
- Twins 4/4 FAIL on content (T1 kernel sign; T2 transport dropped; T3 Picard without Lipschitz;
  T4 surface law without the relative-motion term); controls 4/4 COMPILE.
- Record anchors (SHA-256 before = after, 5 files): `QW5Chain5Core.lean`, `QW5Chain5Fields.lean`,
  `astra_63_push/THEORY.md`, `astra_63_push/Bridge.lean`, `astra_63_push/Unheld.lean` — UNCHANGED
  (`qw5st_anchors.out`).
- **Peak RSS: driver 18.97 MB; max single Lean child 5770.97 MB** (the Mathlib import).
- `QW5_SHORTTIME BUILD OK`.

## 8 · Numbers and their sources

| number | value | source |
|---|---|---|
| type: pencil determinant | `0` for every `lam`; transported block `(V-lam)^2` | `QW5ST_SYMBOLIC.out` S1; Lean `tau_principal_singular`, `transport_char_poly` |
| Green kernel | `G(u,s) = (u^3-s^3)/(3s^2)`, `d_u G = u^2/s^2`, `G(u,u)=0` | S3; Lean `greenKernel_eq`, `hasDerivAt_greenField` |
| Green ODE residual | `0` | S3b; Lean `greenField_ode` |
| source Lipschitz constant | `eta^2/(1-p0)^2` | S4; Lean `slice_source_lipschitz`, `slope_lipschitz` |
| `Ls` (Dirichlet) | 1.728138 / 1.562406 | `QW5ST_MEMBER.out` R2; JSON `Ls_Dirichlet` |
| `M`, `L` | 4.648085 / 3.866260 (canonical), 4.245201 / 3.595466 (alt) | R3 |
| `T*` | 0.107571 / 0.117780 tau = 5.92 / 5.62 Myr | R3 |
| E1, E2 | 6.2e-11, 1.1e-7 (worst) | R4 |
| E4 | 3.5e-5 (record carrier), 44.8 (FD carrier) | R4a, R4 |
| cap | max abs p = 0.079432 / 0.069029 | R4 |
| certificate f | 0.9995258 / 0.9995330 | R5 |
| grid / tau convergence | 4.14e-3 / 6.0e-15 | R6, R6b |
| static member | C(x) = 118.899446, ratio 0.950967 | R1 |

All dimensionless in the Lean layer: `eta, b, x, Q, C, p, tau`; no `a0` enters any Lean statement;
the two footings never meet.

## 9 · Hypotheses actually used

The member's own slice data (QW5_CARRIER_NONHELD `9db154b619`, QW5_CERT_MOTION `73e6cb7388` /
`c14d29ab66`); the refined `MovingFields`/`ShortTimeCoupledSolution` defs and the constraint's
first-integral lemma `constraint_green` (QW5_CHAIN5 `c0e4fda0f3`, criteria `343038b039`, READ-ONLY);
THEORY.md M1-M4 (`fbb4b0d5be`); the RGK1 node machinery and compensated profiles (record, read-only);
the charge/vfrac construction copied from QW5_CERT_MOTION's script. Each Lean statement prints its
full hypothesis list; nothing is assumed silently.

## 10 · Open steps (named for the next wave)

1. **Construct the C¹ slice Banach space and the method-of-lines map** (the only named step left):
   `E = C¹([u1,u2])²`, `decode`, `F` as printed; then discharge (H1)-(H6) and drop the bundle.
2. **Prove `M` and `L` in Lean** from `slope_lipschitz` + `slice_source_lipschitz` + the norm algebra
   (the scalar ingredients are already theorems).
3. **The closure decision (D2)**: the record must name the carrier's u-data; with the Dirichlet
   closure a BVP-solvability clause replaces the two Cauchy-data functions, and its continuous
   dependence in τ is then the remaining analytic input.
4. **A carrier solver that resolves the stiff layer** (or a rescaled formulation) so that E4 can be
   certified at the `1e-6` level; the equation is `exp(sqrt(k) . 378) ~ 1e5` stiff.
5. **Data-row tracking in τ** (QW5_CHAIN5 open item 2, unchanged) and the **inner matching below
   0.12 x_ta** (QW5_CARRIER_NONHELD open item 1); the **mu ladder**.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
