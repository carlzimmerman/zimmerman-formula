# QW4_SLIP_LIFT — FROZEN CRITERIA (lane dispatch 2026-12-11, restart)

Carl's decision context (2026-12-11). Information only: this adopts nothing, changes no gate word, edits no
record file. kappa = 1/2, the share 5.41 and L* stay FITTED. Footings never pooled; this lane contains no
footing number at all (it is pure mathematics on the static reduced density).

Lane folder: `qwen_4_push/AGENTS_2026_12_11/QW4_SLIP_LIFT/` (the only place this lane writes).
Shared brief: `qwen_4_push/AGENTS_2026_12_11/BRIEF.md`. Read-only record inputs are pinned in SOURCES.md.

Committed ALONE, before any script, number, Lean file or build output exists in the lane folder.

## 1. The frozen question

SLP1 (`closure_2026_12_11/SLP1_radial_slip/VERDICT.md`, commit pin in SOURCES.md) proved that the radial (A)
metric slot of the static reduced density fixes TPS1's slip constant at first order, `E1 = 2 r (Psi' - Phi') -
Lam r^2 = 2 c/r`, so `c = 0` at first order on a static class, and named four open steps. This lane owns
exactly two of them:

**(1) The compact-support lift.** SLP1's radial equation is the A slot of the reduced density read pointwise:
`E = (dD/dA)/N = Erad`. It is not derived from a compactly supported variation of the action: a static radial
variation is not compact in time, and time cutoff, angular localisation and boundary terms were named as
needed. Frozen question: show that static variations of (N, A, R) can be replaced by compactly supported ones
without changing the first-order residual `E1`, or prove exactly where it fails and what the corrected
residual is.

**(2) Common weak ordering.** SLP1's first-order statement holds on the family `N = 1 + eps Phi`,
`A = 1 - eps Psi`, `R = r (1 - eps Psi)`, `Lam -> eps Lam` in the A slot only. Frozen question: prove that
the `eps -> 0` expansion is uniform/common across all slots simultaneously, or name the slot where it breaks.

Scope guard. This lane proves (1) on the record's *reduced* static density (SLP1's `Dbulk`): the step from
HIL1's 4-D chart density to that reduced density is SLP1's open step (ii) and is NOT claimed here (the sibling
lane QW4_CHART_DENSITY owns it). This lane proves (2) for the three metric slots of the same reduced density
(N, A, R) and for the three sectors (Lam, mu, a0); the interface sector and SLP1's steps (ii), (iii) stay
cited, not claimed.

## 2. Setting (definitions frozen, reused, none redefined)

Imports: `SLP1_Defs` (which brings the record through `TPS1_Equations`) and `TPS1_Var` (for the record's
dominated-differentiation lemma `TPS1.tv_dint` and the record's fundamental lemma `TPS1.tv_fund`).
`SLP1.Dbulk`, `SLP1.Erad`, `SLP1.E1`, `SLP1.weak` and `SRA1.legH` are used as they stand; this lane defines
no density of its own.

- `Ared` — the reduced A-slot action *difference* of the static class,
  `eps |-> ∫ r, (Dbulk a0 Lam mu N N1 (A r + eps * δA r) R1 R - Dbulk a0 Lam mu N N1 (A r) R1 R)`.
- `Avar U δA Kc` — the variation class (frozen): `ContDiff ℝ ∞ δA`, `IsCompact Kc`, `tsupport δA ⊆ Kc`,
  `Kc ⊆ U`. (The same shape as the record's `TPS1.TVar`, one slot.)
- `spvar g χ η ψ` — the (reduced) spacetime first variation under a product variation
  `δA(t,θ,r) = χ t * η θ * ψ r` with the record's reduced density: the iterated integral
  `∫ t, ∫ θ, ∫ r, χ t * (η θ * Real.sin θ) * (ψ r * g r)`.
- Slot residuals of the density at the jet level: `ENjet`, `ERjet`, `EAjet` — the Euler–Lagrange expressions
  `dD/dn - d/dr(dD/dn1)`, `dD/drr - d/dr(dD/dr1)`, and `(dD/da)/n`, evaluated on the common weak family.
- The five partials of `Dbulk` have closed forms (frozen in section 5, K1/K2): `dD/da = n * Erad` (SLP1's own
  L2, cited), and `dD/dn`, `dD/dn1`, `dD/drr`, `dD/dr1` as in QW4LIFT_Defs.lean. The Abs enters only through
  `SRA1.legH (|n1| / (a0 n a))`, and the identities `|x| * sign x = x` and `legH (0) = 0` are used.

## 3. Frozen Lean statements (namespace `QW4LIFT`)

Every statement is proved with standard axioms only (`[propext, Classical.choice, Quot.sound]`), zero
`sorry`/`admit`, and a witness for every hypothesis set.

### Step 1 — the lift

- **L1 `ared_hasDeriv`**: for `a0 > 0`, `U` open, `N, N1, A, R1, R` continuous on `U` with `N > 0`, `A > 0`
  on `U`, and every admissible `δA`, the action difference has derivative at `eps = 0`
  `∫ r, δA r * (N r * SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))`.
  The derivative value contains `δA` and no `deriv δA`: the A slot is algebraic, so there is no boundary
  term to correct.
- **L2 `ared_stationary_iff`**: stationarity of the reduced A-slot action under *every* admissible `δA`
  (i.e. the first variation vanishes for every element of the class) holds if and only if
  `∀ r ∈ U, SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r) = 0`.
- **L3 `spvar_factor`**: `spvar g χ η ψ = (∫ t, χ t) * ((∫ θ, η θ * Real.sin θ) * (∫ r, ψ r * g r))`.
- **L4 `lift_pointwise`**: if `χ, η ≥ 0` with `0 < ∫ t, χ t` and `0 < ∫ θ, η θ * Real.sin θ`, and the product
  first variation vanishes for every admissible `ψ`, then `∀ r ∈ U, g r = 0`.
- **L5 `lift_iff`**: under the same positivity, the product-variation stationarity of the reduced spacetime
  action is equivalent to `∀ r ∈ U, SLP1.Erad ... = 0` — the lift is exact: the equation, and hence the
  first-order residual, is unchanged (with SLP1's `weak_first_order` the first-order residual is `E1`, and
  the correction is zero).
- **L6 `mean_not_pointwise`** (the refutation that makes twin T1 fail): there is a continuous `g` with
  `∫ x in (0:ℝ)..1, g x = 0` and `∃ x ∈ Ioo 0 1, g x ≠ 0` (witness `g x = x^2 - 1/3`). Dropping compact
  support (keeping only the mean/vacuum class) does NOT imply the pointwise equation.

### Step 2 — the common ordering

- **O1 `dDn`, `dDn1`, `dDrr`, `dDr1`**: the exact closed forms of the four partials (frozen in section 5,
  K1/K2 exact at rational jet points).
- **O2 `EA_zero`, `EN_zero`, `ER_zero`**: along the common family, all three slot residuals vanish identically
  at `eps = 0` for every `r > 0` (the flat background solves every slot with the same `eps`).
- **O3 `EA_first`**: the A slot's first-order coefficient is `SLP1.E1` (SLP1's `weak_first_order`, restated in
  this namespace and reused, not reproved twice).
- **O4 `Lambda_orders`**: the Lam sector is order 1 in the density and in the `n`, `a`, `rr` partials, with
  explicit coefficients `-Lam r^2` (density, `n`, `a`) and `-2 Lam r` (`rr`), and order 2 (absent) in the
  `n1`, `r1` partials. The Lam sector is COMMON across all slots.
- **O5 `mu_orders`**: the mu sector is order 2 in the density and in the `a` and `rr` partials, and order 1
  in the `n` partial with coefficient `2 mu^2 r^2 Phi` (exact identity). The mass sector is NOT common.
- **O6 `law_orders`**: the a0 (law) sector is order 2 in the density and in the `a`, `rr` partials (explicit
  bounds from `0 ≤ legH u ≤ u^2`), and order 1 in the `n1` partial with coefficient `2 r^2 Phi'` (exact
  identity). The law sector is NOT common.
- **O7 `mu_rescale`**: `(M^2/eps) * (1/(1+eps*Phi) - 1)^2 = eps * M^2 * Phi^2 / (1+eps*Phi)^2` for `eps ≠ 0`:
  the mass reaches order 1 only under `mu^2 ∝ 1/eps`, a different ordering.
- **O8 (named, NOT Lean)**: the explicit first-order coefficients of the N- and R-slot residuals,
  `EN1 = r*(-Lam*r + 2 mu^2 r Phi - 2 r Phi'' + 2 r Psi'' - 4 Phi' + 4 Psi')` and
  `ER1 = -2 Lam r - 2 r Phi'' + 2 r Psi'' - 2 Phi' + 2 Psi'`, are certified by exact rational computer
  algebra (K3, K4) and by a numerical rate audit (K6) in this lane; they are NOT Lean-proved here and are
  named OPEN for a future Lean lane. The A-slot coefficient `EA1 = E1` IS Lean-proved (O3).

## 4. Words (frozen)

- **Step 1**: LIFT PROVED (scope: the reduced static density; the 4-D chart-density step cited as SLP1's
  open step (ii)) — compact support can be imposed without changing the residual; the corrected residual is
  `E1` itself (no correction). The reading that drops compact support is REFUTED (`mean_not_pointwise`).
- **Step 2**: COMMON ORDERING PROVED for the metric + Lam sector (O2-O4 + O3): zeroth order vanishes in every
  slot, the Lam sector and the gravity sector are order 1 in every slot, the A-slot first-order coefficient is
  SLP1's `E1`. NOT COMMON for the mass and law sectors: the break is at the N SLOT — the mu sector enters the
  N-slot residual at order `eps` (coefficient `2 mu^2 r^2 Phi`) and the A- and R-slot residuals only at order
  `eps^2`; the law sector's flux `dD/dn1` is order `eps` (coefficient `2 r^2 Phi'`) while the law sector is
  order `eps^2` in the density and in the A and R slots. No single weak ordering puts all sectors at one
  order in all slots; the ordering is common exactly on (metric + Lam).
- If a frozen statement cannot be proved, it is weakened only as a recorded departure in DEPARTURES.md, and
  the word above is reduced accordingly; a FAIL or OPEN word is a deliverable.

## 5. Checks, thresholds, controls

- `qw4lift_sympy_check.py` (rerunnable, no network): K1 `dD/da = n*Erad` exact; K2 the four other closed
  forms exact at 40 rational jet points (threshold: all deviations `< 1e-18`); K3 zeroth order zero, A slot
  first order `= E1`, remainders `eps^2 * finite`; K4 the sector orders of section 3 (exact); K5 branch
  independence of the coefficients (`eps > 0` vs `eps < 0`); K6 numerical rate audit on the exact residuals,
  threshold: rate in `[1.9, 2.1]` in all three slots with the same `eps` ladder; K7 the mu rescaling identity.
  Run ends `QW4_SLIP_LIFT SYMPY CHECK OK` only if all pass.
- Lean build: from source into an empty folder OUTSIDE the repository, the record's own build folder off the
  search path, the pattern of `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` with REPO depth three
  levels (`LANE/../../..`). Thresholds: every module exit 0, zero errors, zero `sorry` warnings in lane
  modules; axiom audit over every theorem under `QW4LIFT` on `[propext, Classical.choice, Quot.sound]` with
  zero non-standard and no `sorryAx`; lane source scan zero `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`;
  record source anchors unchanged (SHA-256 before = after); peak resident memory reported; run ends
  `QW4_SLIP_LIFT BUILD OK` only if everything holds.
- Twins (each must FAIL to compile with an error inside the twin file, not an import error; each with a
  control that compiles):
  - **T1 `twin_mean_to_pointwise`**: the lift with compact support dropped — claims the mean equation implies
    the pointwise radial equation. Refuted by L6.
  - **T2 `twin_time_factor_dropped`**: the time cutoff's positivity dropped — claims the product-variation
    vanishing with `∫ chi = 0` implies the pointwise equation.
  - **T3 `twin_mu_first_in_A`**: the mass sector's N-slot coefficient transplanted into the A slot — claims
    `2 mu^2 r^2 Phi` as the A-slot first-order coefficient of the mass sector (it is 0; the mass is order 2
    there).
  - **T4 `twin_law_flux_zero`**: claims the law flux `dD/dn1`'s first-order coefficient is 0 (it is
    `2 r^2 Phi'`), i.e. that the law sector is order 2 in the N slot as in the A slot.
- No network; no fabricated numbers; every number printed by a rerunnable script with its hypothesis set.

## 6. Deliverables

FROZEN_CRITERIA.md (this file, committed alone first), REPORT.md, QW4LIFT_Defs.lean, QW4LIFT_Lift.lean,
QW4LIFT_Order.lean, build_qw4lift.py, qw4lift_sympy_check.py, captured `.out` files, twins/controls,
QW4_SLIP_LIFT_results.json, DEPARTURES.md, SOURCES.md, record copies under `record_copies/` (never edited).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
