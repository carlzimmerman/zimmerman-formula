# QW4_SLIP_LIFT — REPORT

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED. Footings never pooled; this lane produces no footing number (pure mathematics on the static
reduced density).

Criteria: `FROZEN_CRITERIA.md` (commit `f117b7d645`, committed ALONE before any script, number, Lean file or
build output existed in the lane folder). Lane: `qwen_4_push/AGENTS_2026_12_11/QW4_SLIP_LIFT/`.

## Words

**Step 1 (the compact-support lift): LIFT PROVED (scope: the record's reduced static density).** The A slot
of `SLP1.Dbulk` is algebraic (the density has no `A'` slot), so the static radial variation lifts to a
compactly supported one — time cutoff, angular localisation and radial support — with NO boundary term and NO
correction: the equation the lifted action forces is exactly SLP1's `Erad = 0`, and its first-order residual
is exactly SLP1's `E1 = 2 r (Psi' - Phi') - Lam r^2`. The reading that drops compact support is REFUTED with
a witness (a continuous `g` with vanishing mean on `(0,1)` and a non-zero value inside).

**Step 2 (the common weak ordering): COMMON ORDERING PROVED MODULO (D1-D2: the N- and R-slot zeroth order and
the full sector order statements are exact computer algebra, not Lean); the break is NAMED: the N SLOT.** The
`Lam` sector and the gravity sector are order `eps` in every slot; the mass sector and the law sector sit at
order `eps` in the N slot and at order `eps^2` in the A and R slots. No single weak ordering therefore puts
all sectors at one order in all slots: the ordering is common exactly on (metric + Lam), and it breaks at the
N slot (through `dD/dN` and the `N'` flux `dD/dN'`). The N- and R-slot first-order coefficients are given
exactly (`EN1`, `ER1` below, computer algebra + rate audit), not Lean-proved.

## Step 1 — what is proved (Lean, `QW4LIFT_Lift.lean`)

Setting. `SLP1.Dbulk` (reused unchanged) is the record's reduced static density; `Ared` is the reduced A-slot
action difference `eps |-> ∫ r, (Dbulk ... (A r + eps * dA r) ... - Dbulk ... (A r) ...)`; `Avar U dA Kc` is
the variation class (smooth, supported in a compact `Kc ⊆ U`); `spvar g chi eta psi` is the (reduced)
spacetime first variation under a product variation `dA(t,theta,r) = chi t * eta theta * psi r`.

- **L1 `ared_hasDeriv`** (hypotheses printed: `a0 > 0`, `U` open, `N, N1, A, R1, R` continuous on `U`, `N > 0`
  and `A > 0` on `U`, and every admissible `dA`): the action difference has derivative at `eps = 0`
  `∫ r, dA r * (N r * Erad ...)`. The derivative value contains `dA` and no `deriv dA`. Proof route: the
  record's `TPS1.tv_dint` pattern, with the differentiation under the integral on a ball around `eps = 0` where
  `A + eps dA > 0` (uniform positivity from compactness of `Kc` and a bound on `dA`); the A slot is algebraic,
  so no integration by parts and no boundary term can arise.
- **L2 `ared_stationary_iff`** (same hypotheses): stationarity under every admissible `dA` holds iff
  `∀ r ∈ U, SLP1.Erad a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r) = 0`. Route: the record's fundamental lemma
  `TPS1.tv_fund` with `g = N * Erad`; the direction back uses `N > 0`.
- **L3 `spvar_factor`**: `spvar g chi eta psi = (∫ t, chi t) * ((∫ θ, eta θ * sin θ) * (∫ r, psi r * g r))` —
  the time cutoff and the angular localisation are positive scalars in the first variation (iterated-integral
  identity, no Fubini needed).
- **L4 `lift_pointwise`** (hypotheses printed: `U` open, `g` continuous on `U`, `0 < ∫ t, chi t`,
  `0 < ∫ θ, eta θ * sin θ`, and the product-variation stationarity for every admissible `psi`): then
  `∀ r ∈ U, g r = 0`. So the compactly supported product variation reproduces the pointwise equation.
- **L5 `lift_iff`** and **`lift_iff_erad`**: the product-variation stationarity of the reduced spacetime action
  is EQUIVALENT to `Erad = 0` on `U` — the lift is exact, the residual is unchanged. With SLP1's
  `weak_first_order` the lifted equation's first-order residual is `E1`: the correction is ZERO.
- **`lift_no_correction`**: restates SLP1's `weak_first_order` in this namespace (the lifted equation is
  literally SLP1's `Erad = 0`, whose first-order coefficient is `E1`).
- **L6 `mean_not_pointwise`** (the refutation; witness `g x = x^2 - 1/3`): there is a continuous `g` with
  `∫ x in (0)..1, g x = 0` and a point of `(0,1)` where `g ≠ 0`. Dropping compact support (keeping only the
  mean/vacuum variation) does NOT imply the pointwise radial equation.

What this answers in SLP1's open step (1): a static radial variation CAN be replaced by a compactly supported
spacetime variation without changing the equation; the time cutoff enters as a positive factor `∫ chi`, the
angular localisation as `∫ eta sin`, and no boundary term appears because the A slot is algebraic. Hence the
first-order residual stays `E1`, and the corrected residual is `E1` itself (zero correction). Scope: the
reduced density; the step from HIL1's 4-D chart density to it is SLP1's open step (ii), cited (D4).

## Step 2 — what is proved, and where the ordering breaks

The common family (ONE `eps` for every slot): `N = 1 + eps Phi`, `A = 1 - eps Psi`, `R = r (1 - eps Psi)`,
`Lam -> eps Lam`. `ENjet`, `ERjet`, `EAjet` are the N-, R- and A-slot residuals of `SLP1.Dbulk` on it;
`Dn`, `Dn1`, `Drr`, `Dr1` are the density's slot partials in closed form (exact against the density: K2).

Lean (`QW4LIFT_Order.lean`): `EA_zero` (the A slot vanishes at `eps = 0`, SLP1's `weak_zero`), `EA_first` (its
first-order coefficient is SLP1's `E1`), `lam_orders` (the Lam sector is order 1 in the density and in the
`n`, `a`, `rr` partials, each value `eps` times an explicit expression) with `lam_first` (`-Lam r^2`,
`-Lam r^2`, `-2 Lam r`), `mu_first` (the mass sector's N-slot first-order coefficient is `2 mu^2 r^2 Phi`;
its A-slot first-order coefficient is zero), `law_n1_order` and `law_n1_first` (the law flux `dD/dn1` is order
1 with coefficient `2 r^2 Phi'`, NOT zero), `mu_rescale` (`mu^2 ∝ 1/eps` brings the mass sector to order 1).
Exact computer algebra (K3a, K4; D1-D2): the N- and R-slot residuals vanish at `eps = 0`, and the full sector
orders per slot.

The exact first-order coefficients of the three slot residuals (K3; `EN1`, `ER1` computer algebra only):

```
EA1 = 2 r (Psi' - Phi') - Lam r^2                                   (SLP1's E1; Lean: EA_first)
EN1 = -Lam r^2 + 2 mu^2 r^2 Phi - 4 r Phi' - 2 r^2 Phi'' + 2 r^2 Psi'' + 4 r Psi'
ER1 = -2 Lam r - 2 r Phi'' + 2 r Psi'' - 2 Phi' + 2 Psi'
```

Sector split of the first-order coefficients (K3, exact):

```
EN1:  Lam -Lam r^2  |  mu +2 mu^2 r^2 Phi  |  law -2 r (2 Phi' + r Phi'')  |  gravity 2 r (r Psi'' + 2 Psi')
ER1:  Lam -2 Lam r  |  mu 0               |  law 0                        |  gravity -2 (Phi' + r Phi'' - r Psi'' - Psi')
EA1:  Lam -Lam r^2  |  mu 0               |  law 0                        |  gravity 2 r (Psi' - Phi')
```

Order per slot (K4, exact; order `k` = divisible by `eps^k` with a finite quotient at `eps = 0`):

| sector | density | `d/dn` | `d/dn1` | `d/da` | `d/drr` | `d/dr1` | N slot | A slot | R slot |
|---|---|---|---|---|---|---|---|---|---|
| Lam | 1 | 1 | 2 | 1 | 1 | 2 | 1 | 1 | 1 |
| mu | 2 | **1** | 2 | 2 | 2 | 2 | **1** | 2 | 2 |
| a0 (law) | 2 | 2 | **1** | 2 | 2 | 2 | **1** | 2 | 2 |

Read: the Lam sector is order `eps` everywhere (COMMON, and Lean-proved for the density and the `n`, `a`, `rr`
partials). The mass sector is order `eps` ONLY in the N slot (`+2 mu^2 r^2 Phi`) and order `eps^2` in the A and
R slots (zero first-order coefficient). The law sector's flux is order `eps` (`d/dn1`, coefficient
`2 r^2 Phi'`), so the law sector enters the N-slot residual at order `eps` (`-2 r (2 Phi' + r Phi'')`) while it
is order `eps^2` in the A and R slots. **The slot where the common ordering breaks is the N slot.** This is
the precise answer to SLP1's open step (4): the expansion is common across all slots for the Lam + gravity
sector, and it is NOT common for the mass and law sectors, whose order is slot-dependent with the N slot as the
break; no rescaling-free single ordering puts every sector at the same order in every slot, and the mass
sector reaches order `eps` only under `mu^2 ∝ 1/eps` (`mu_rescale`).

## The numerical rate audit (K6)

On the exact symbolic residuals with polynomial potentials (`Phi = 1 - 0.3 r + 0.05 r^2`,
`Psi = 0.7 + 0.2 r - 0.02 r^2`, `a0 = mu = 1`, `Lam = 1/2`), `|R(eps) - eps R1|` at
`eps = 1e-2, 1e-3, 1e-4, 1e-5` falls by a factor `0.010` per decade in ALL THREE slots, rate 2.000:

```
r = 1:  A 1.28e-4 -> 1.29e-10   N 5.29e-4 -> 5.38e-10   R 2.64e-4 -> 2.66e-10    (R1: 0.220000000, 2.160000000, -0.560000000)
r = 2:  A 5.51e-4 -> 5.58e-10   N 1.26e-3 -> 1.28e-9    R 4.52e-4 -> 4.55e-10    (R1: -1.120000000, 3.440000000, -2.120000000)
```

So every slot has a finite first-order coefficient with an `eps^2` remainder at the SAME rate — the
"simultaneously" part of the ordering holds in this numerical sense in all three slots.

## Run of record

`qw4lift_sympy_check.py`: K1-K7 all PASS, `QW4_SLIP_LIFT SYMPY CHECK OK` (`qw4lift_sympy_check.out`). K1 the
A slot is `n * Erad` exactly; K2 the five closed forms are exact at 40 rational jet points (0.0 deviation);
K3a zeroth order zero in all three slots, K3b `EA1 = E1`, K3c `eps^2`-finite remainders; K4 the sector table
above; K5 the first-order coefficients agree on both `eps` branches; K6 rate 2.000; K7 the mu rescaling.

`build_qw4lift.py` (pattern of `build_slp1.py`, REPO depth three levels) from source into an empty folder
outside the repository, the record's build folder OFF the search path, one Lean process at a time, Mathlib
pinned in the log: 70 record modules and 3 lane modules (`QW4LIFT_Defs`, `QW4LIFT_Lift`,
`QW4LIFT_Order`) each exit 0, no error, no `sorry` warning; lane Lean 786 lines; 33 theorems under `QW4LIFT` on
`[propext, Classical.choice, Quot.sound]`, zero non-standard, no `sorryAx`; source scan 0; twins 4/4 fail,
controls 4/4 compile; 70 anchors unchanged; Lean 4.34.0-rc2, Mathlib `85e3a25e006c`; wall 486.79 s; peak
resident memory 6.53 GB (6,531,563,520 bytes; set by the record's import closure, as in SLP1's 6.51 GB); run
ends `QW4_SLIP_LIFT BUILD OK` (`qw4lift_build.out`, `qw4lift_run.out`).

Twins: 4/4 FAIL with an error inside the twin file; controls 4/4 COMPILE (`qw4lift_twins.out`): T1 the lift
with compact support dropped; T2 the time cutoff's positivity dropped; T3 the mass sector's N-slot coefficient
transplanted into the A slot; T4 the law flux's coefficient claimed zero. Each mutation is refuted by a lane
result (`mean_not_pointwise`; the product factorisation; `mu_first`; `law_n1_first`), and each control cites
the corresponding true statement.

Anchors: every record source in the import closure has the same SHA-256 before and after.
Axioms: every theorem under `QW4LIFT` on `[propext, Classical.choice, Quot.sound]`, zero non-standard, no
`sorryAx` (`qw4lift_axioms.out`); lane source scan zero `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`.
No record file, `astra_63_push` file, lakefile or other lane folder edited.

## Hypothesis sets (printed for every nonemptiness/positivity claim)

- `ared_hasDeriv` / `ared_stationary_iff`: `a0 > 0`; `N > 0`, `A > 0` on `U`; `U` open; the five jet functions
  continuous on `U`. Satisfied by the record's own static class (`SLP1`'s witnesses have `N, A > 0`).
- `lift_pointwise` / `lift_iff`: `g` continuous; `0 < ∫ chi`, `0 < ∫ eta sin` (D5: witness documented by hand,
  not Lean).
- `EA_first`: `a0 > 0` (SLP1's own hypothesis, carried).
- `mu_rescale`: `eps ≠ 0` and `1 + eps Phi ≠ 0` (D3).

## Named open steps (NOT closed here)

1. The Lean identification of the assembled closed forms `Dn`, `Dn1`, `Drr`, `Dr1` with the actual slot
   partials of `SLP1.Dbulk` (four `HasDerivAt` chain-rule lemmas); exact in computer algebra (K2) only (D1).
2. The Lean form of the N- and R-slot zeroth order (`EN_zero`, `ER_zero`) and of the full sector order
   statements, including the law sector's order-2 bounds (D2).
3. The N- and R-slot first-order coefficients `EN1`, `ER1` as Lean derivatives (computer algebra + rate audit
   here).
4. SLP1's remaining open steps, untouched: (ii) the unfixed-chart density (sibling lane QW4_CHART_DENSITY),
   (iii) baryon radial pressure, layer stress and the gamma term set to 0 (a source `S` changes the test to
   `2c/r + S = 0`), and the interface sector of the ordering question.
5. A lean witness for L4/L5's positivity hypotheses (D5).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
