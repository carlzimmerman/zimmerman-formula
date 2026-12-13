# QW5_CARRIER_STATIONARY · REPORT

Lane QW5_CARRIER_STATIONARY, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`230edb8584` (committed alone, before any script, number or result JSON existed in this folder). Branch main;
pathspec commits only; footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

**Question (WAVE5_STATUS.md open list; QW5_INNER_MATCH REPORT §10 item 3).** The record's own variational
principle (astra_63_push/THEORY.md, "How to generate a candidate without fitting the split") is

    F[C,Q] = ∫ [ (∂ₓC)²/(2η²x²) + x² W((Q-C)/x²) ] dx,   W(p) = -|p| - log(1-|p|),
    W′(p) = p/(1-|p|),   W″(p) = 1/(1-|p|)²,   |p| < 1,

minimised over `C` at **fixed `Q(x)`** with **matching boundary values on a finite annulus**. Is the FULL
carrier member of QW5_INNER_MATCH (one member `0 -> 3.5 x_ta` per cell, degree-7 central carrier on
`[0, 0.20 x_ta]` joined to the record's annulus carrier on `[0.20 x_ta, 3.5 x_ta]`) a genuine stationary
configuration of that principle — Euler–Lagrange residuals vanishing on both interior pieces, no
distributional delta at the join, both endpoint boundary slots stated — or is there an exact residual
obligation?

## 1 · Verdict

**STATIONARY PROVED (scope).** On all six cells (three variants × two footings, separately) the full member
passes every frozen gate: the inner Euler–Lagrange residual is a literal algebraic zero (measured
`max|R4| = 9.5e-15 .. 1.2e-14`, roundoff), the annulus residual is `2.842e-14` at the member's own collocation
nodes and falls monotonically under solver refinement (`8.168e-05 -> 8.906e-07 -> 4.352e-09 -> 1.579e-10`),
the join carries **no distributional delta** (the flux-jump coefficient is `D_m = 1.14e-12 .. 1.38e-12`,
threshold `1e-8`), and the two endpoint boundary slots are explicit and finite. The weak form is stationary to
`|δF[φ]|/A[φ] = 6.64e-12 .. 7.18e-12` (threshold `1e-5`) with quadrature convergence `2.3e-13` between 10 and
20 nodes (frozen threshold `1e-9`). The second variation is strictly positive (`W″ ∈ [1, 1.003087]`,
Rayleigh gap `λ₁ = 1.000040`), so at fixed `Q` the member is the unique stationary point — and the minimiser
over `C` — of `F[C,Q]` on the record's Dirichlet class.

**Scope (exactly as frozen).** The record's own `F[C,Q]` (THEORY.md) at fixed `Q` = the member's own enclosed
charge (`Q_rec` on `[0.20 x_ta, 3.5 x_ta]`; the carrier-first inverse on `[0, 0.20 x_ta]`, **a data input the
record does not supply**); the record's own class (matching boundary values at both faces, regular origin
`C = O(u³)`, `|p| < 1`); one member per cell; MKV1 stiffness `mu = 198/Mpc`; both footings separate; the six W1
CENTRAL rows as controls. **Not claimed:** stationarity under variations of `Q` (the record fixes `Q`; the `Q`
slot is nonzero and reported), any global minimisation **over `Q`**, any moving or time-dependent solution,
any formation history, the `mu` ladder.

**This answers QW5_INNER_MATCH §10 item 3 within the frozen scope.** Their caveat was that the inner carrier's
homogeneous `u³` amplitude is fixed by matching, not by a natural boundary condition at the origin. Under the
record's own Dirichlet class that is not a residual obligation: the record asks for matching boundary values
at both faces, the natural condition is explicitly not its requirement (Section 6), and at the member's own
fixed `Q` the Euler–Lagrange residual vanishes on both pieces and the join carries no delta (Sections 4–5).
The amplitude is the ODE's response to the Dirichlet datum at the origin and the matching data at `u_m`; the
caveat about an undetermined `Q` is respected by keeping `Q` fixed and reporting the nonzero `Q` slot.

**The boundary fork.** THEORY.md's own words are "minimise over `C` with matching boundary values on a finite
annulus": **Dirichlet at both ends**. The member has `C(0) = 0` exactly and `|C(3.5 x_ta)| <= 6.7e-18`. Both
slot coefficients are nonzero — `B_0 = -3c₃/η² = -1.545e-02 .. -1.704e-02` and
`B_U = C_u(U)/(η²U²) = -1.950e-04 .. -2.144e-04` — but they multiply `φ(0) = φ(U) = 0` for every admissible
variation and therefore vanish. The natural reading (`C_u(0⁺) = 0`, `C_u(U) = 0`) is **not** the record's; the
member's distances from it are `|c₃| = 0.0140 .. 0.0187` and `|C_u(U)| = 98.7 .. 108.4`. There is exactly one
boundary condition in play (Dirichlet), and it is satisfied at both ends; the lane therefore does **not** use
the "PROVED MODULO one boundary condition" word.

## 2 · S0 · the first variation, every slot, boundary terms kept (`QW5CS_DERIVE.out`)

With `L(u, C, C_u; Q, eta) = C_u²/(2η²u²) + u² W(p)`, `p = (Q-C)/u²`, every line below is a sympy literal
zero (`scripts/qw5cs_derive.py`, sympy 1.13.1):

    (V1)  ∂L/∂C_u   = C_u/(η²u²)                                  [flux slot]
    (V2)  ∂L/∂C     = -W′(p) = -p/(1-|p|)                         [bulk slot]
    (V3)  ∂L/∂Q     = +W′(p) = +p/(1-|p|)                         [data slot; Q is held]
    (V4)  ∂L/∂u|_expl = -C_u²/(η²u³) + 2uW(p) - 2(Q-C)W′(p)/u     [explicit-coordinate slot]
    (V5)  ∂L/∂η     = -C_u²/(η³u²)                                [stiffness slot; η is held]

    (V6)  δF[k] = ∫_a^b [ -(C_u/(η²u²))_u - W′(p) ] k du + [ C_u k/(η²u²) ]_a^b ,   δQ = δη = 0

    (V7)  bulk EL:  (C_u/(η²u²))_u = -W′(p)  <=>  C_uu - 2C_u/u = -η²(Q-C)/(1-|p|)   [(N4)/(N5)]

    (V8)  d²F[k] = ∫_a^b [ k_u²/(η²u²) + W″(p) k²/u² ] du ,   W″ = 1/(1-|p|)² > 0

The boundary slots of (V6) are `B_a = -C_u(a)k(a)/(η²a²)` and `B_b = +C_u(b)k(b)/(η²b²)`. The carrier-first
inversion `u²p/(1-|p|) = B`, `p = B/(u²+|B|)`, is a literal identity on both `|B|` branches; substituting it
gives the member's inner (N4) residual zero identically. The origin flux is finite:
`C_u/u² = 3c₃ + 5c₅u² + 6c₆u³ + 7c₇u⁴ -> 3c₃`, so the origin slot is `B_0 k(0)` with
`B_0 = -3c₃/η²`, not an infinity. At the join the delta coefficient is `[C_u]/(η²u_m²)` alone: `W′(p)`
depends on the **value** of `Q`, never on `Q_u`, so a jump in `Q_u` changes the residual function by a bounded
jump and contributes no delta. Every S0 identity is a literal zero: **PASS**.

## 3 · S1 · the member, rebuilt and controlled

The member is reconstructed from the read-only inputs by the frozen QW5_INNER_MATCH algorithm (annulus
collocation solve with `C = 0` at `0.12 x_ta` and `3.5 x_ta`, `Q = Q_rec`; the degree-7 carrier on
`[0, 0.20 x_ta]` with `c₂ = c₄ = 0`, the eight frozen conditions and the one scalar root in `a₇`). Control
against the stored QW5_INNER_MATCH member: `C(0.8 x_ta)` and `C(x_ta)` reproduce to relative
`2.32e-14 .. 3.24e-12` (threshold `1e-9`), the eight inner coefficients to `max|Δ| = 4.2e-17 .. 3.8e-16`
(threshold `1e-9`), the root `a₇` to `|Δ| = 1.0e-12 .. 2.4e-11`, and `Q(u_m)` to relative `0.0e+00`
(threshold `1e-9`). **PASS 6/6.**

| cell | eta | u_m | U = 3.5 x_ta | C(0.8x) | C(x) | root a₇ | c₃ | Q(u_m) |
|---|---|---|---|---|---|---|---|---|
| c\|canonical | 1.812092 | 22.424948 | 392.436596 | 113.069458747 | 118.899446481 | -620.434364 | +0.018029 | 35.105378 |
| m\|canonical | 1.812092 | 22.424948 | 392.436596 | 113.123929534 | 118.900061051 | -635.116638 | +0.018652 | 35.463171 |
| p\|canonical | 1.812092 | 22.424948 | 392.436596 | 113.012086435 | 118.898799174 | -604.970020 | +0.017374 | 34.728526 |
| c\|alt | 1.648373 | 24.654543 | 431.454511 | 113.189555288 | 118.933881755 | -644.404149 | +0.014330 | 35.695103 |
| m\|alt | 1.648373 | 24.654543 | 431.454511 | 113.228984688 | 118.934326578 | -655.032150 | +0.014669 | 35.954096 |
| p\|alt | 1.648373 | 24.654543 | 431.454511 | 113.150813533 | 118.933444690 | -633.961507 | +0.013997 | 35.440626 |

## 4 · S2/S3 · interior Euler–Lagrange residuals

`R4(u) = C_uu - 2C_u/u + η²(Q-C)/(1-|p|)` (the record's own (N4) form); `R5 = R4/(η²u²)` is the same zero
set. Inner piece `(0, 0.20 x_ta)`: the polynomial and the carrier-first inverse make `R4` an exact algebraic
zero; at 2001 nodes `max|R4| = 1.155e-14` (canonical) and `9.55e-15 .. 9.77e-15` (alt), with the
501/2001/8001 ladder flat (`1.1e-14 .. 1.2e-14`, roundoff). **PASS 6/6** (threshold `1e-9`).

Annulus `(0.20 x_ta, 3.5 x_ta)`: at the member's own collocation nodes `max|R4| = 2.842e-14` on all six cells
(threshold `1e-8`). On the 40001-node dense grid `max|R4| = 4.025e-09` (canonical, worst at
`u = 392.4273 = 3.49992 x_ta`) and `3.337e-09` (alt, `u = 431.4443`), `rms = 9.13e-11 / 7.68e-11`; that
between-node value is the cubic interpolant's own representation error. Under solver refinement it is
non-increasing: `tol = 1e-6 -> 1e-8 -> 1e-10 -> 1e-12` gives `8.168e-05 -> 8.906e-07 -> 4.352e-09 ->
1.579e-10` (nodes `2395 -> 6662 -> 27263 -> 280926`). An independently tightened solve (`tol = 1e-12`)
reproduces the stored `C(0.8 x_ta)`, `C(x_ta)` to relative `4.7e-13 .. 4.2e-12` (threshold `1e-4`).
**PASS 6/6 on (a), (b), (c).**

## 5 · S4 · the join at `u_m = 0.20 x_ta`

| cell | [C] | [C_u] | [C_uu] | [Q] | D_m = [C_u]/(η²u_m²) | [R4] | Q_u jump | W′ jump |
|---|---|---|---|---|---|---|---|---|
| c\|canonical | 4.36e-09 | 2.28e-09 | 1.14e-09 | 3.95e-09 | 1.38e-12 | 1.33e-14 | 0.917726 | 9.68e-13 |
| m\|canonical | 4.35e-09 | 2.28e-09 | 1.13e-09 | 3.93e-09 | 1.38e-12 | 5.11e-15 | 0.919728 | 9.64e-13 |
| p\|canonical | 4.38e-09 | 2.28e-09 | 1.15e-09 | 3.96e-09 | 1.38e-12 | 2.60e-14 | 0.915617 | 9.72e-13 |
| c\|alt | 3.94e-09 | 1.88e-09 | 8.50e-10 | 3.57e-09 | 1.14e-12 | 1.69e-14 | 0.837936 | 7.23e-13 |
| m\|alt | 3.93e-09 | 1.88e-09 | 8.46e-10 | 3.56e-09 | 1.14e-12 | 1.73e-14 | 0.839254 | 7.21e-13 |
| p\|alt | 3.96e-09 | 1.88e-09 | 8.53e-10 | 3.58e-09 | 1.14e-12 | 6.44e-15 | 0.836640 | 7.25e-13 |

Thresholds: `[C] <= 1e-9 max(1,Cmax)` (= `1.19e-07`), `[C_u] <= 1e-8 (1+|[C_u]|)`, `[C_uu] <= 1e-6`,
`[Q] <= 1e-9 max(1,Q)` (= `3.5e-08`), `D_m <= 1e-8`, `[R4] <= 1e-6`, `|[W′(p)]| <= 1e-2`. All pass.
The record's charge indeed has its own shell-edge kink at `u_m`: `Q_rec′(u_m⁻) = 2.433607 / 2.427269 /
2.440284` (canonical c/m/p), `Q_rec′(u_m⁺) = 1.515882 / 1.507541 / 1.524667` (alt: `2.204821 / 2.200648 /
2.208922` and `1.366885 / 1.361394 / 1.372281`). The carrier's slope is continuous to `2.3e-9`, so the delta
coefficient is `1.38e-12 / 1.14e-12` — below the frozen gate by four orders: **no distributional delta at the
join**. The `Q_u` jump is a bounded jump of `W′(p)` (≤ `9.7e-13`), which S0 proves contributes no delta.
**PASS 6/6.**

## 6 · S5 · the two endpoint slots, Dirichlet vs natural

| cell | C(0) | C(U) | B_0 = -3c₃/η² | B_U = C_u(U)/(η²U²) | C_u(U) | natural defects: \|c₃\|, \|C_u(U)\| |
|---|---|---|---|---|---|---|
| c\|canonical | +0.00e+00 | -3.90e-18 | -1.647159e-02 | -2.144038e-04 | -108.425619 | 0.018029, 108.425619 |
| m\|canonical | +0.00e+00 | -6.70e-18 | -1.704019e-02 | -2.144038e-04 | -108.425619 | 0.018652, 108.425619 |
| p\|canonical | +0.00e+00 | -6.70e-18 | -1.587269e-02 | -2.144038e-04 | -108.425619 | 0.017374, 108.425619 |
| c\|alt | +0.00e+00 | +2.38e-18 | -1.582147e-02 | -1.950466e-04 | -98.655061 | 0.014330, 98.655061 |
| m\|alt | +0.00e+00 | +2.38e-18 | -1.619578e-02 | -1.950466e-04 | -98.655061 | 0.014669, 98.655061 |
| p\|alt | +0.00e+00 | +2.38e-18 | -1.545370e-02 | -1.950466e-04 | -98.655061 | 0.013997, 98.655061 |

`B_0` is the finite limit `-lim_{u→0⁺} C_u/(η²u²) = -3c₃/η²`; the carrier density at the origin is
`rho(0⁺) = 3c₃/(4π) = +3.34e-03 .. +4.45e-03`. The Dirichlet data satisfy `|C(0)| <= 1e-12` and
`|C(U)| <= 1e-9 max(1,Cmax)` (= `1.19e-07`). The natural conditions `C_u(0⁺) = 0` (i.e. `c₃ = 0`, zero central
density) and `C_u(U) = 0` are **not** the record's requirement: THEORY.md states "minimize over `C` with
matching boundary values on a finite annulus", i.e. Dirichlet. With `φ(0) = φ(U) = 0` both slots vanish for
every admissible variation. The free-end probes measure exactly what a relaxed boundary would cost:
`dF = -2.144038e-04` with the bulk part `4.3e-16` for `φ(U) = 1`, and `dF = -1.647159e-02` with bulk
`1.5e-15` for `φ(0) = 1`; in each case the whole first variation is the boundary slot and the identity
`dF = B_0 φ(0) + B_U φ(U) + bulk` closes to `1.0e-15 .. 3.0e-15`. **PASS 6/6; the record's boundary
requirement is Dirichlet at both ends and the member meets it.**

## 7 · S6/S7 · second variation and the `Q` slot

`max|p| = 1.27e-03 .. 1.54e-03 < 1`, so `W″ = 1/(1-|p|)²` lies in `[1.000000, 1.003087]`; the exact bound is
`W″ >= 1 > 0`. The Galerkin Rayleigh quotient on the Dirichlet class (`k(0) = k(U) = 0`) is
`λ₁ = 1.000040` on every cell, stable over two meshes and an inner-cutoff variant (relative drift
`9.9e-10 .. 1.1e-09`, threshold `5e-2`), above the `0.99` gate and consistent with the exact bound
`λ₁ >= min W″ >= 1`. **PASS 6/6.** At fixed `Q` the quadratic form is strictly positive, so the stationary
member is the unique stationary point of `F[C,Q]` on the record's Dirichlet class (and the minimiser over `C`
there); this is the exact content of the Lean theorem `second_variation_pos`, not a numerical claim.

The `Q` slot is `∂F/∂Q = W′(p)`: `max|W′(p)| = 1.272e-03 .. 1.542e-03 > 1e-9`, i.e. the member is **not**
stationary under a variation of `Q`. This is the scoped finding the criteria expect: the record holds `Q(x)`
fixed (THEORY.md), so `Q` is data, not a variational field; no minimisation over `Q` is claimed anywhere.
**PASS 6/6.**

## 8 · S8 · weak-form stationarity (`δF[φ]`)

Twelve Dirichlet test functions (four global polynomials `((u/U)^m (1-u/U)^n)`, four `C^∞` compact-support
bumps, four piecewise-polynomial bumps), all with `φ(0) = φ(U) = 0`, integrated by composite Gauss–Legendre
on each test function's own element decomposition: the member's spline nodes, the join `u_m`, every record
shell edge and donor edge, the charge's own kinks (`xset`, `x_ta`, `x_t = sqrt(X(X+1))` — see DEPARTURES D3),
the exact support endpoints, and every sign change of `base·φ_u` and `W′(p)·φ`. At the reference member the
worst `|δF[φ]|/A[φ]` is

| cell | worst test | \|dF\|/A | quadrature 10 vs 20: max \|dA\|/A | max \|dF\|/A |
|---|---|---|---|
| c\|canonical | cx_0.25 | 6.719e-12 | 2.94e-13 | 2.26e-13 |
| m\|canonical | cx_0.25 | 6.643e-12 | 2.18e-13 | 1.68e-13 |
| p\|canonical | cx_0.25 | 6.751e-12 | 2.16e-13 | 1.71e-13 |
| c\|alt | cx_0.25 | 6.943e-12 | 1.58e-13 | 3.27e-13 |
| m\|alt | cx_0.25 | 7.182e-12 | 1.58e-13 | 3.27e-13 |
| p\|alt | cx_0.25 | 6.961e-12 | 1.58e-13 | 3.27e-13 |

Threshold `|dF|/A <= 1e-5`; the frozen quadrature convergence threshold is `1e-9`, met by more than three
orders. At the tightened solve (`n0 = 6000`, `tol = 1e-12`, 280926 nodes) the worst Dirichlet ratio is
`2.111e-12`, **below** the reference `6.719e-12` (the defect does not grow under refinement). The four global
polynomials give `dF = -3.36e-16 / -2.69e-16 / -6.79e-17 / -5.30e-17` (canonical c); the four `C^∞` bumps
`|dF| <= 3.4e-16`; the four piecewise-polynomial bumps `|dF| <= 2.8e-09` with `A` up to `5.3e+02`. The
free-end probes reproduce the boundary slots (Section 6). The action-difference tests confirm the same
member: for `k = (u/U)³(1-u/U)²` the fitted `c₂ = 2.022464e-06` matches half the second variation
`2.022464e-06` (dev `8.3e-08`), with fitted `c₁ = -4.36e-15` against the weak-form `dF = -1.12e-17`; for
`k = cx_0.50` the fit `8.308588e-05` matches `8.308578e-05` (dev `1.2e-06`). **PASS 6/6.**

## 9 · S9 · twins and controls; S10 · the Lean layer

**Numeric twins (5/5 fire) and controls (3/3 pass), `QW5CS_TWINS.out`.** T1 record-charge inner: replacing
the carrier-first inverse by the record's charge fires the inner residual (the inner stationarity is the
inversion, not the record charge). T2 free outer end: the member is stationary on the Dirichlet class only,
not on a free end (the free-end defect is `2.144e-04`). T3 perturbed carrier: the instrument detects a
non-stationary carrier. T4 stiffness slip: the residual measures the stiffness, not just the carrier shape.
T5 origin `c₂ > 0`: `c₂ != 0` makes the origin slot infinite and the functional ill-posed. Controls:
C1 member, 12 Dirichlet functions, worst `|dF|/A = 6.710e-12`; C2 free-end undone, `4.153e-13`;
C3 stiffness undone, `max|R4| = 2.842e-14`.

**Lean closed-form layer (`QW5CarrierStationary.lean`, `QW5CS_LEAN.out`, `QW5CS_LEAN_AXIOMS.out`,
`QW5CS_LEAN_TWINS.out`).** Built from source into an empty folder outside the repository with the record's
own lake build folder OFF `LEAN_PATH` (Lean 4.34.0-rc2, Mathlib revision `85e3a25e00`). The module compiles
with 0 errors and 0 `sorry` warnings; the source scan finds 0 `sorry / admit / axiom / native_decide /
unsafe / implemented_by` code lines. Fifteen theorems under `QW5CarrierStationary` report only the standard
axioms `[propext, Classical.choice, Quot.sound]`: `wp_zero_iff`, `wp_abs`, `wpp_pos`, `inv_den`, `inv_ratio`,
`inv_lt_one`, `residual_zero`, `flux_identity`, `euler_iff_flux`, `origin_flux`, `origin_flux_tendsto`,
`boundary_dirichlet_zero`, `boundary_free_ne_zero`, `join_no_delta`, `second_variation_pos`. Four Lean twins
each **fail to compile on content** (LT1 drops the `|p| < 1` hypothesis; LT2 mutates `3c₃` to `4c₃`;
LT3 mutates `2c₁` to `3c₁`; LT4 mutates the second-variation sign), 4/4; four controls (the same statements
with the mutation undone) compile, 4/4. The lane module's SHA-256 anchor is unchanged by the build.

## 10 · What remains open, and hypotheses

1. **The inner charge is a data input.** The record supplies no charge below `0.12 x_ta`; `Q_in` here is the
   carrier-first inverse of the chosen carrier. A record-supplied central charge profile would remove that
   choice; the stationarity statement is scoped to the member's own `Q`.
2. **The annulus member is a collocation representation, not an exact closed form.** Its exact residual is
   nonzero as a numerical function: `2.842e-14` at its own nodes, `4.0e-9` between nodes, falling under
   refinement. The lane word is the frozen gate word; it does not assert a closed-form annulus solution.
3. **The join is continuous to `2.3e-9`, not exactly.** The delta coefficient `1.38e-12` is four orders below
   the frozen gate; an exact-continuum member would have `[C_u] = 0` exactly.
4. **The `Q` slot is nonzero by construction** (`max|W′| = 1.5e-03`): the record fixes `Q`; minimisation over
   `Q` (and any statement about the stability of `Q` itself) is out of scope, exactly as THEORY.md says.
5. **The `mu` ladder below the MKV1 benchmark `198/Mpc` is untouched;** the member was solved only at the
   benchmark. Both footings are reported separately everywhere and never pooled.
6. **The six fitted scores stay controls.** Nothing here regrades them; PRX1's new-data rule still applies.
7. **No moving solution, formation history, or time evolution is claimed.**

Files: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `scripts/qw5cs_derive.py`,
`scripts/qw5cs_common.py`, `scripts/qw5cs_res.py`, `scripts/qw5cs_twins.py`, `scripts/qw5cs_build.py`,
`QW5CS_DERIVE.out`, `QW5CS_RES.out`, `QW5CS_TWINS.out`, `QW5CS_LEAN.out`, `QW5CS_LEAN_AXIOMS.out`,
`QW5CS_LEAN_TWINS.out`, `QW5_CARRIER_STATIONARY_results.json`, `QW5CarrierStationary.lean`,
`twins/T1..T5`, `twins/LT1..LT4`, `twins/controls/C1..C3`, `twins/controls/LC1..LC4`. Run:
`python3 -B scripts/qw5cs_derive.py` (sympy, 1 s); `python3 -B scripts/qw5cs_res.py` (**330 s wall, peak RSS
2586 MB**; six cells × four solves, the tolerance ladder, six tightened solves, twelve test functions × three
node counts); `python3 -B scripts/qw5cs_twins.py` (~20 s); `python3 -B scripts/qw5cs_build.py <empty folder
outside the repository>` (~60 s). numpy 1.26.4, scipy 1.14.1, sympy 1.13.1, Python 3.13.9. No network.
`_scratch/` is untracked and NOT committed.

Hypotheses actually used: THEORY.md's `F[C,Q]` split, `W`, `W′`, `W″`, the fixed-`Q` Dirichlet statement
and the second variation (`fbb4b0d5be`); the QW5_INNER_MATCH frozen construction and stored member
(`4ddab68c5b`, `183b5fcafa`); the QW5_CARRIER_NONHELD annulus member, `C = 0` at both faces and its own
stationary-point statement (`ffea781f25`, `9db154b619`, `68a731632c`); the QW4 carrier-first convention
(`fc09dd2e05`, `89f8dce588`); the point-baryon split and the six stored `static` records
(`compensated_results.json`, `74fbabafbb`); the record's compensated shell table and matched donor
(`compensated.json`, `74fbabafbb`); the MKV1 conditional benchmark; the committed RGK1 node machinery
(`2b49fa87e9`). Both footings reported separately everywhere; nothing pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
