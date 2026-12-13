# QW6_PHANTOM_HEALTH — REPORT

Lane QW6_PHANTOM_HEALTH, qwen_4_push wave 2026-12-12. Claude E1 step 1 (`instructions_from_claude/01_OPEN_QUESTIONS.md`
§E1 + STEER), the GLM watcher's phantom-fossil rule (`glm_suggestions/02_BREAKTHROUGH_PHANTOM_FOSSIL.md`) and the
QW5_QCD_DE_JOIN background (`e2cdbab8de`; criteria `5f9dc38863`).

Criteria `FROZEN_CRITERIA.md`, committed ALONE as **`f2a52beb6e`** before this lane held any script, number,
result or Lean file. Numerical run `python3 -B qw6_health.py` (exit 0), twins
`MUTATE=flip_cs2|drop_grad|infinite_era` (each exit 1), merge `python3 -B qw6_results.py`, build
`python3 -B build_qw6.py <empty folder outside the repo>` → `QW6_PHANTOM_HEALTH BUILD OK`.
**Information only: adopts nothing; changes no gate word.** kappa = 1/2, the share 5.41 and L* are FITTED.
Footings are never pooled — this lane prints no footing-dependent quantity at all (its background is the join's
arms A1/A2, the paper's own `Omega_m` bracket, not the two a0 footings).

---

## 1. Verdict

**NO-GO — the rule dies. Pre-registered hard stop: no data are graded in this lane.** SLACS, X-COP, the
cluster inner band, G13a and KiDS were not read; no pooling rule is frozen.

None of the four named cut-off candidates satisfies the frozen bar (i) a finite `k_max` derived from its own term,
(ii) amplification `<= e` at the pooling wavenumbers, (iii) S14b/G8 health intact:

| candidate | word | the number that kills it |
|---|---|---|
| (a) the action's gradient term | **REFUTED** | the record's `A`, `B` are `k`-independent (Schur complement at `k = 1, 5, 50` constant to `9.2e-14` / `3.7e-16`); with `c_s^2 = B/A < 0` the symbol is negative for **every** `k`. A mass term cuts at **low** `k` only (the record's own `mu_K = 198/Mpc` puts the unstable set at `k > 198/\|c_s\| Mpc^-1`, i.e. **below 5.05 kpc**), and a genuine UV cut needs a **new** `k^4` coefficient the action does not carry |
| (b) the finite phantom duration | **REFUTED** | `eta_ph = 4173.863 Mpc` (A1, `z_max = 3`) bounds `E(k)` at each fixed `k` but produces **no** `k_max`; the amplification at 10 kpc is `10^{181268.56}`, at 1 Mpc `10^{1812.69}`. The `k_max` that would make `E <= 1` is `2.3959e-4 Mpc^-1`, **5.6 decades below** the 10 kpc pooling wavenumber |
| (c) Hubble friction | **REFUTED** | `Gamma(k)/(\|c_s\| k) = 0.999997483` at `k = 100 Mpc^-1`, `z = 3` (`0.999997990` at `z = 1`): friction is a rate reduction and an IR suppression, never a `k_max` |
| (d) the record's G8/S14b health | **REFUTED** | the record's health conclusion is `0 < c_s^2` (`DRV1.scalar_healthy`, re-proved as `QW6.record_health_pos_cs2`); the rule needs `c_s^2 < 0`. Health **excludes** the regime — it cannot cut the instability off (`QW6.health_excludes_phantom`) |

**0 of 4 pass. The word is NO-GO.** The pre-registered line fired exactly as frozen: no candidate bounds the
amplification at a finite scale while leaving S14b/G8 health intact.

**The decisive structural theorem, and the reason no cut-off can rescue the mechanism.** For any cut-off of the
form "unstable for `k < k_max`, stable above", the amplification at the largest unstable wavenumber is
`exp(k_eff eta_ph |c_s|)`. The finite duration therefore *is* a bound only if
`k_max <= 1/(eta_ph |c_s|) = 2.3959e-4 Mpc^-1`, i.e. a comoving cut-off length of `4173.9 Mpc = 4.17 Gpc` — the
conformal horizon itself. Any cut-off at an astrophysical scale leaves `E = k eta |c_s| >> 1` at the well; any
cut-off large enough to bound the growth sits below the well scale, so **the fossil cannot form in the well at
all**. (i) and (ii) are mutually exclusive at the mechanism's own scales: `k_gal/k_max* = 4.174e5`.

---

## 2. The record's perturbation equation (quoted, not invented)

The record already carries the linear perturbation equation for the scalar. It is `DRV1.Scalar` (S14b addendum A2)
and `ELV1.D3`:

- `DRV1.Scalar.reduced_scalar`: eliminating the two constraints of KM1's 3x3 system leaves the mode
  **`A omega^2 - B k^2`** with `A = (8 + 12 eps)/eps`, `B = 4 (2 - alpha)/alpha`, and
  **`c_s^2 = B/A = eps (2 - alpha)/(alpha (2 + 3 eps))`**.
- `DRV1.Scalar.scalar_healthy`: for `eps > 0`, `0 < alpha < 2`: `A > 0` (no ghost), `B > 0` (no gradient
  instability) and `c_s^2 > 0`.
- `DRV1.Scalar.ghost_if_eps_neg`: for `-2/3 < eps < 0`, `A < 0` (a ghost).
- `ELV1.D3.km1_energy_conserved`: the same sector in spacetime form, **`A psi_tt = B Laplacian psi`**, with
  energy density `e = (1/2)(A psi_t^2 + B |grad psi|^2)`; `morawetz_neon_bulk` (the no-growing-mode estimate)
  requires `A, B > 0`.
- `ELV1.FRW`: the background is the record's perfect fluid `p = w rho` with `rho' + 3H(rho+p) = 0` a *conclusion*
  of `nabla_mu T^{mu nu} = 0`; `lambda_rho_const` is the `w = -1` case.

In an FRW background the same quadratic form gives the mode equation the lane integrates:
`psi'' + 2 H psi' + c_s^2 k^2 psi = 0` in conformal time. The friction coefficient's normalization
(`2H` for the `a^2` measure, `3H` for `a^3`) changes only the power-law prefactor, not the exponential rate:
for `k >> H` the growth rate tends to `|c_s| k` under either convention, so the verdict is independent of
that choice. **With `c_s^2 < 0` this is not a wave equation at all:
`psi'' + 2H psi' - |c_s|^2 k^2 psi = 0` has a growing solution `exp(k eta |c_s|)` and no `k` at which the growth
stops.** For `A, B > 0` the record's own theorems (`km1_energy_conserved`, `morawetz_neon_bulk`) certify exactly
the opposite: a positive-definite energy and no growing mode. The phantom era lives on the other side of that
sign, and the record's `ghost_if_eps_neg` names it.

### 2.1 The negative-`c_s^2` premise: PROVED in scope, and NOT supplied by the join

The rule asserts `w_DE < -1 => c_s^2 < 0`. The lane reports **two readings, both printed**:

- **The record's quadratic form (PROVED, Lean).** For a single scalar `rho + p = 2X P_,X` and
  `c_s^2 = P_,X/(P_,X + 2XP_,XX)`: the record's `B` is the coefficient of `(grad delta-phi)^2` and its `A` the
  coefficient of `(delta-phi-dot)^2`. A phantom `w_DE < -1` violates the NEC (`rho + p < 0`), so on the no-ghost
  branch `B < 0`; on the ghost branch `A < 0`. **Either way `A*B < 0` and `c_s^2 = B/A < 0`** —
  `QW6.cs2_neg_of_coeff_product` (abstract), `QW6.cs2_neg_of_product_neg` (the record's coefficients),
  `QW6.cs2_neg_ghost_band` (the record's ghost band `-2/3 < eps < 0`, extending `ghost_if_eps_neg` to the sound
  speed) and `QW6.cs2_neg_alpha_branch` (`eps > 0`, `alpha > 2`: a gradient instability **without** a ghost).
- **The join's own `w(z)` alone (NOT SUPPLIED).** The join is a background-only model; its REPORT §11 item 5
  records that "a QCD-DE perturbation sector is absent by construction" (the paper calls it "purely a background
  effect"). The record's own fluid route gives the adiabatic sound speed
  `c_a^2 = w - (1/3)(dw/d ln a)/(1+w)`, computable from the join's numbers — and **its sign does not track
  `(1+w)`'s sign**:

  | z | 0.30 | 0.50 | 0.60 | 0.63 | 0.70 | 0.80 | 1.00 | 1.50 | 2.00 | 3.00 | 5.00 | 10.0 | 30.0 | 100 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | A1 `w` | -0.950 | -0.974 | -0.993 | -1.000 | -1.017 | -1.045 | -1.110 | -1.319 | -1.560 | -2.048 | -2.927 | -4.971 | -13.100 | -41.552 |
  | A1 `c_a^2` | -1.531 | -4.227 | -17.93 | **-1002.6** | **+7.618** | **+2.933** | **+1.065** | -0.114 | -0.677 | -1.448 | -2.493 | -4.596 | -12.753 | -41.215 |

  Above the crossing, over 3000 points in `(z_cross, 30]`, `c_a^2 < 0` at **2920** and `c_a^2 > 0` at **80**, the
  positive window being **`[0.640, 1.414]`** (A1) / `[0.753, 1.494]` (A2). `c_a^2` also diverges **at** the
  crossing (`1+w -> 0`) and is negative **below** it, where `w > -1`. **So the join alone supplies no
  "negative-sound-speed theorem": that is a model reading, and this lane says so.** The exact missing object is
  the DE sector's own `c_s^2(z)` — OPEN, and named in §7.

  This makes the kill two-horned and model-independent: **if `c_s^2 < 0`** (the rule's own reading, and what the
  record's quadratic form gives in the phantom sign) the amplification is unbounded and nothing cuts it off
  (§3); **if `c_s^2 >= 0`** (the record's health band, or the join's own positive window above the crossing)
  there is no negative-sound-speed pooling at all, and the rule's stated mechanism evaporates. **Either horn ends
  the rule.**

---

## 3. The four candidates, in closed form

### 3.1 (a) The gradient term with its coefficient from the action — REFUTED

The record's action (form (A), QX17 `RESULT.md:21`, quoted in PNX1 §"The action") is
`sqrt(-g){ [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P } + L_m`.
`Q` depends on `|grad Phi|^2` **only**. Consequences, each computed:

1. **`A` and `B` are `k`-independent.** The numerical Schur complement of KM1's `km1M` at `k = 1, 5, 50`
   (with `eps = 0.7`, `alpha = r*eps = 0.91`) returns `A = 23.428571428571`, `B = 4.791208791209` at all three,
   deviations `9.2e-14` / `3.7e-16`. A `k`-independent gradient coefficient cannot produce a `k_max`.
2. **The symbol is negative for every `k`** (`QW6.dispersion_neg_everywhere`), and
   **for every candidate `k_max` there is a larger unstable `k`** (`QW6.no_finite_kmax`); the growth rate
   `Gamma(k) = k sqrt(-c_s^2)` is **unbounded** (`QW6.growth_rate_unbounded`).
3. **A mass term is a cut-off in the WRONG direction.** With `omega^2 = c_s^2 k^2 + m^2` and `c_s^2 < 0` the
   unstable set is `k > m/|c_s|` — an IR cut (`QW6.mass_cuts_low_k`). Using the record's own mass scale
   `mu_K = 198/Mpc` (MKV1): `k_Jeans = 198/|c_s| Mpc^-1`, i.e. a length `5.05 kpc` at `|c_s| = 1`. **The record's
   mass would confine the instability to sub-5-kpc scales and leave it unbounded there**: at
   `k = 1e6 Mpc^-1`, `Gamma = 1.000e6 Mpc^-1` and `E = 4.174e9`. For `m = H_0`: `k_Jeans = 2.2596e-4 Mpc^-1`.
4. **The only genuine UV cut is a `k^4` term with a positive coefficient** (`QW6.quartic_uv_cut`):
   `k_max = |c_s|/sqrt(c_4)`. But then `Gamma_max = |c_s|^2/(2 sqrt(c_4)) = |c_s|/(2 ell)` with
   `ell = sqrt(c_4)/|c_s|`, so `E_max <= 1` requires **`ell >= |c_s| eta_ph/2 = 2086.9 Mpc = 2.087 Gpc`
   (comoving) = `0.50 eta_ph`** — a cut-off length of half the conformal horizon. `c_4` is a new coefficient with
   the dimensions of a length squared: **a new postulate, not an action coefficient** (`QW6.quartic_needs_a_coefficient`
   is the `c_4 = 0` case the action actually has).

**Word: REFUTED.** No action coefficient gives a finite `k_max` in the required direction; the only UV cut is a
new super-horizon-length postulate, and a super-horizon cut-off smooths over the wells the mechanism needs.

### 3.2 (b) The finite duration of the phantom era — REFUTED

The join's phantom era is `z in (z_cross, 300]` at 4000/4000 sampled points on both arms (no return above `-1`;
`w(3) = -2.04792`, `w(10) = -4.97095`, `w(100) = -41.55205` on A1). Its conformal duration `eta_ph` (Mpc):

| `z_max` | A1 | A2 |
|---|---|---|
| 3 (the join's word-bearing range) | **4173.863** | 3520.009 |
| 10 (extrapolation) | 7343.341 | 6391.815 |
| 100 (extrapolation) | 10559.797 | 9307.664 |
| 300 (extrapolation) | 11213.036 | 9901.954 |

`eta_ph` is **finite** (doubling 100 -> 300 changes it by 6.19 %), so at each fixed `k` the amplification is
finite. But the frozen bar is not "finite at each `k`": the amplification is
`log10 A(k) = k eta_ph |c_s| / ln 10`, which is **unbounded in `k`**. The numbers (`|c_s| = 1`, A1, `z_max = 3`):

| `k` [Mpc^-1] | `1e-3` | `1e-2` | `1e-1` | `1` | `10` | **`100`** (10 kpc) | `1e3` | `1e6` |
|---|---|---|---|---|---|---|---|---|
| `log10 A` | 1.81 | 18.13 | 181.27 | **1812.69** | 18126.86 | **181268.56** | 1812685.55 | 1812685553.27 |

The `E <= 1` bar fails at both pooling wavenumbers on both arms: `E(100 Mpc^-1) = 4.174e5` and
`E(1 Mpc^-1) = 4.174e3` (A1, `|c_s| = 1`). With `|c_s| = 0.1` the same table shifts one decade down and still
fails by 4.6 / 2.6 decades. **The exact integration of the record's own equation confirms the closed form**:
integrating `psi'' + 2H psi' - |c_s|^2 k^2 psi = 0` on the join's own background gives
`ln A = 415.798965` at `k = 0.1` against `k eta |c_s| = 417.386273` (`1.66e-3` relative),
`40.180004` at `k = 0.01` against `41.738627` (`1.62e-2`), after the fixed power-law prefactor
`ln(a_start/a_end) = -0.897382`. The exponent is `k eta_ph |c_s|`; the `O(1)` offset is a prefactor
(`0.69` absolute at `k >= 0.01`), not a cut-off.

**Word: REFUTED.** A finite duration bounds `E` at each `k` and produces **no** `k_max`; the cut-off that would
make `E <= 1` is `2.3959e-4 Mpc^-1` (length `4173.9 Mpc`), 5.6 decades below the 10 kpc pooling wavenumber and
`4.174e5` times below it in wavenumber.

### 3.3 (c) The expansion rate and Hubble friction — REFUTED

With the record's conformal friction (`2 H` in `psi'' + 2H psi' + c_s^2 k^2 psi = 0`) the damped rate is
`Gamma(k) = -H + sqrt(H^2 + |c_s|^2 k^2)`. Numbers (A1, `|c_s| = 1`):

| `z` | `H` [Mpc^-1] | `Gamma/(|c_s| k)` at `k = 1` | at `k = 10` | at `k = 100` |
|---|---|---|---|---|
| 1 | 2.010e-4 | 0.999799019 | 0.999979900 | **0.999997990** |
| 2 | 2.229e-4 | 0.999777090 | 0.999977707 | 0.999997771 |
| 3 | 2.517e-4 | 0.999748323 | 0.999974829 | **0.999997483** |

`Gamma(k)/(|c_s| k) -> 1` for every fixed `H`: friction suppresses the **low-`k`** rate
(`Gamma -> |c_s|^2 k^2/(2H)`) and is negligible at the pooling scales. It reduces the rate; it never removes the
growth.

**Word: REFUTED.**

### 3.4 (d) The record's own G8/S14b health conditions — REFUTED as a cut-off

The record's health conditions are a **sign condition** (`DRV1.scalar_healthy`, re-used verbatim):

| `(eps, alpha)` | branch | `A` | `B` | `c_s^2` | health |
|---|---|---|---|---|---|
| (1.00, 1.00) | health band | +20.0000 | +4.0000 | +0.20000 | **YES** |
| (0.10, 1.00) | health band | +92.0000 | +4.0000 | +0.04348 | **YES** |
| (-0.10, 1.00) | ghost band `-2/3 < eps < 0` | **-68.0000** | +4.0000 | **-0.05882** | NO |
| (0.10, 3.00) | no-ghost branch `alpha > 2` | +92.0000 | **-1.3333** | **-0.01449** | NO |

Health requires `0 < c_s^2`; the rule requires `c_s^2 < 0`. **The conditions are contradictory with the regime,
not a bound on it** (`QW6.health_excludes_phantom`); Morawetz's own side conditions (`A, B > 0`) are exactly what
the phantom branch violates. G8 is graded on form B at its own constants, and QW5 already says the
`sqrt(rho_DE(z))` reading lives in the **reading**, not in form B's action (AZT1: `a0` and `Lambda` are constant
coefficients): either the rule is outside G8's scope (then G8 provides no cut-off) or it is inside it (then G8's
no-gradient-instability clause is violated). Neither gives a cut-off.

**Word: REFUTED.**

---

## 4. What is proved in Lean (`QW6PhantomHealth.lean`, namespace `QW6`, imports `DRV1.Scalar`)

Build from source, one Lean process at a time, into an empty folder outside the repository, the record build
folder off `LEAN_PATH`: toolchain Lean 4.34.0-rc2 (`6a10ac8c22beadecabdbb0919c2b50214762f91d`), Mathlib
`85e3a25e006c35636f0e53b0e9296caca2685bc0`. **14 record modules** compiled from source (all exit 0, zero sorry
warnings), **1 lane module** (exit 0, zero sorry warnings), **source scan 0** lines with
`sorry/admit/axiom/native_decide/unsafe/implemented_by`, **anchors 14/14 unchanged**,
**peak child RSS 2797.9 MiB**, `QW6_PHANTOM_HEALTH BUILD OK`.

| # | theorem | content | word |
|---|---|---|---|
| 1 | `cs2_eq_Bc_div_Ac` | `c_s^2 = B/A` — the identity behind `reduced_scalar` | **PROVED** |
| 2 | `cs2_neg_of_coeff_product` | `A*B < 0` ⟹ `B/A < 0`: the dictionary-independent phantom sign | **PROVED** |
| 3 | `cs2_neg_of_product_neg` | the same on the record's `A = (8+12eps)/eps`, `B = 4(2-alpha)/alpha` | **PROVED** |
| 4 | `cs2_neg_ghost_band` | the record's ghost band `-2/3 < eps < 0` gives `c_s^2 < 0` (extends `ghost_if_eps_neg`) | **PROVED** |
| 5 | `cs2_neg_alpha_branch` | the no-ghost branch `eps > 0`, `alpha > 2` gives `c_s^2 < 0` | **PROVED** |
| 6 | `record_health_pos_cs2` | the record's health conclusion, discharged verbatim by `DRV1.scalar_healthy` | **PROVED** |
| 7 | `health_excludes_phantom` | health (`c_s^2 > 0`) and the phantom sign are contradictory | **PROVED** |
| 8 | `dispersion_neg_everywhere` | `c_s^2 < 0` ⟹ `omega^2 = c_s^2 k^2 < 0` for every `k != 0` | **PROVED** |
| 9 | `no_finite_kmax` | for every `k_max` there is a larger unstable `k` | **PROVED** |
| 10 | `growth_rate_unbounded` | `Gamma(k) = k sqrt(-c_s^2)` is unbounded | **PROVED** |
| 11 | `mass_cuts_low_k` | a mass cuts at low `k` only: `k^2 > m^2/(-c_s^2)` ⟹ `c_s^2 k^2 + m^2 < 0` | **PROVED** |
| 12 | `quartic_uv_cut` | the only UV cut: `k^2 > -c2/c4` ⟹ `c2 k^2 + c4 k^4 > 0` with `c4 > 0` | **PROVED** |
| 13 | `quartic_needs_a_coefficient` | with `c4 = 0` (the record's action) the symbol stays negative for every `k` | **PROVED** |
| 14 | `marginal_zero_growth` | the `w = -1` marginal control: `c_s^2 = 0` ⟹ zero symbol for every `k` | **PROVED** (control) |
| 15 | `exp_unbounded` | a finite duration never bounds the amplification uniformly in `k` | **PROVED** |

**Axiom audit: `AUDIT QW6: theorems 17, non-standard 0`** (17 = the 15 named theorems + 2 equation lemmas); every
line is exactly `[propext, Classical.choice, Quot.sound]` (`qw6_axioms.out`).

**Scope of the Lean arm, stated exactly.** The module certifies: the sign theorems over the record's own
coefficients; that the symbol is negative at every `k` when `c_s^2 < 0`; that no finite `k_max` exists; that the
growth rate is unbounded; that a mass is an IR cut; that the only UV cut needs a new `k^4` coefficient; and the
`w = -1` marginal control. It does **not** certify the numerical claim that the join's `w(z)` implies `c_s^2 < 0`
— that dictionary is a reading (§2.1), and the join has no perturbation sector.

---

## 5. Twins and controls

**Twins — each fails on content, numerically exit 1 and in Lean fails to compile** (`qw6_twins.out`):

| twin | asserts | why it is false | numeric | Lean |
|---|---|---|---|---|
| T1 `flip_cs2` | `c_s^2 > 0` on the record's ghost band | `cs2_neg_ghost_band` proves `< 0`; the flipped mode gives amplification `0.437027256 <= 1` — no instability | exit 1 | `QW6T1_flip_cs2.lean` exit 1, error in the twin file |
| T2 `drop_grad` | the instability survives with the gradient term removed (`c_s^2 := 0`) | with no gradient term the amplification is `1.000000000000` — zero growth (`marginal_zero_growth`) | exit 1 | `QW6T2_drop_grad.lean` exit 1 |
| T3 `infinite_era` | a finite duration bounds the amplification uniformly in `k` | `sup_k E(k) = 1.121e10 > 1` at `z_max = 300` and beyond (`exp_unbounded`) | exit 1 | `QW6T3_infinite_era.lean` exit 1 |

**Controls — each compiles / passes** (`qw6_twins.out`, `qw6_health.out`):

- **C1 the `w = -1` marginal control: ZERO GROWTH.** The ODE with `c_s^2 = 0` returns amplification
  `1.000000000000` (bar `|x-1| < 1e-9`); Lean `marginal_zero_growth` compiles; the record's own `p = -rho` case
  is `ELV1.FRW.lambda_rho_const` (constant density). `Marginality is what w = -1 supplies; not a cut-off.`
- **C2 the record's healthy band.** `c_s^2(1,1) = 0.200000000000 > 0` (the QW4_HEALTH_CONST C-I anchor `1/5`);
  the ODE with `c_s^2 = +1` at `k = 1 Mpc^-1` returns an envelope `0.437027256 <= 1` — no growth.
- **C3 the join reproduction.** The join's own `Model`, imported read-only, reproduces the committed `w` at
  `z = 0, 0.5, 1, 2, 3` on both arms with `|dev| = 0.0e+00`, and the crossings `0.630542` / `0.743323` exactly.
- **C4 the record's algebra.** `A(1,1) = 20`, `B(1) = 4`, `c_s^2 = 1/5`; the `c_s^2 = B/A` identity over 5
  points, worst relative deviation `0.0e+00`.
- **C5 ODE convergence.** At `k = 0.1 Mpc^-1`, `ln A` at 60 000 and 120 000 steps agree to `4.43e-11`.
- **C6 analytic vs exact exponent.** The exact integration reproduces `k eta |c_s| + ln(a_s/a_e)` to `1.62e-2`
  relative at `k >= 0.01 Mpc^-1` (the `O(1)` offset `0.69`).

Numeric run: `QW6_PHANTOM_HEALTH COMPLETE: 11/11 checks PASS; controls 5/5 PASS.`

---

## 6. What this lane does and does not say

**Does not say:**
- that the second-scalar class is dead. The rule under test — *"`w < -1` pools the scalar in wells, the pooled
  amount is set by the well-depth history"* — is dead. A second scalar with its own healthy (`c_s^2 > 0`)
  perturbation sector is untouched by this lane, and QW4_A1_CENTRES' NOT-DERIVABLE class remains open.
- that `w < -1` is impossible in the record. The **background** `w(z)` of the join is a real, committed curve; it
  is the perturbation sector that has no negative-sound-speed theorem (§2.1) and no cut-off.
- that the phantom-fossil kink (F1 of the GLM doc) is tested. No data are graded here — pre-registered.

**Does say (the three findings worth carrying):**
1. **The record's own health theorem excludes the rule's regime.** `c_s^2 > 0` (health) and `c_s^2 < 0` (the
   rule) are contradictory; G8/S14b cannot be "left intact" by any phantom branch.
2. **No finite scale bounds the amplification.** The exponent is `k eta_ph |c_s|` with
   `eta_ph = 4173.863 Mpc` (A1, `z_max = 3`); the only cut-off that would bound it sits at
   `2.3959e-4 Mpc^-1` (length `4.17 Gpc`), 5.6 decades below the 10 kpc well. **Bounded amplification and
   pooling in wells are mutually exclusive at the record's numbers.**
3. **The join supplies no `c_s^2(z)` at all**, and its own adiabatic sound speed is negative on **both** sides of
   the crossing (`[0.640, 1.414]` is the only positive window on A1). The rule's premise is a model reading, not
   a join output.

---

## 7. Remaining open steps, named

1. **The DE sector's own perturbation sector** (the exact missing computation): a `c_s^2(z)` for the field whose
   background is the join's `rho_DE(z)`, `w_DE(z)`. The join is background-only by construction (its REPORT §11
   item 5); until such a sector exists, "the scalar's effective sound speed squared" is a supplied reading.
2. **The UV completion** that would make the phantom branch healthy: a `k^4` term with `c_4 > 0` and
   `ell = sqrt(c_4)/|c_s| >= 2086.9 Mpc` (comoving) for `E_max <= 1` — a new coefficient, i.e. a new postulate,
   and one whose length is half the conformal horizon: state it as a postulate or report that the branch is
   uncontrolled. NO candidate on record supplies it.
3. **If the owner wants the fossil mechanism in a healthy sector**: it must come from a scalar with `c_s^2 > 0`
   — i.e. a mechanism other than a negative sound speed (a source term, a coupling, or a background-driven
   growth), which the A1 exhaustion map's second-scalar class would have to supply. Not attempted here.
4. **The GLM suggestion folder is untracked** (`git status`: `?? qwen_4_push/glm_suggestions/`): the rule under
   test has no commit pin. The parent should commit or strike it; this lane tests the rule as written.

---

## 8. Files

`FROZEN_CRITERIA.md` (`f2a52beb6e`), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`;
`qw6_health.py` + `qw6_health.out` + `QW6_PHANTOM_HEALTH_results.json`; `qw6_results.py`;
`QW6PhantomHealth.lean`, `build_qw6.py`, `qw6_build.out`, `qw6_axioms.out`, `qw6_twins.out`, `qw6_anchors.out`;
`twins/twin_flip_cs2.out`, `twins/twin_drop_grad.out`, `twins/twin_infinite_era.out`,
`twins/QW6_PHANTOM_HEALTH_MUTATE_*.json`, `twins/QW6T1_flip_cs2.lean`, `twins/QW6T2_drop_grad.lean`,
`twins/QW6T3_infinite_era.lean`, `twins/controls/QW6C1_ghost_neg.lean`, `twins/controls/QW6C2_marginal.lean`,
`twins/controls/QW6C3_exp_witness.lean`. `_scratch/` is untracked and not committed. No absolute repo path appears
in any committed output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
