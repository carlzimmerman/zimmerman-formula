# QW5_CARRIER_DYN · REPORT

Lane QW5_CARRIER_DYN, qwen_4_push wave 2026-12-12. Frozen criteria: `FROZEN_CRITERIA.md`, commit `1b2e449824`
(committed alone, before any script, number, Lean file or build output existed in this folder). Branch main;
pathspec commits only; footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.

**Question (WAVE5.md + WAVE4_CLOSE.md item 2).** Does the held class of the static action contain a carrier that is
DERIVED as a solution of the held equation itself - not inserted - with positivity, endpoint behaviour and matched
donors, that also passes the six W1 CENTRAL controls (c,m,p x canonical,alt at log10 M_b = 10.75, z = 0.3) on each
footing separately? QW4_CARRIER_BUILD (8c5ade882d) passed positivity and endpoint tests in 30/30 cells and failed
the held equation in all 30 because its carrier was a running-maximum repair of the fitted profile.

## 1 · Verdict

**NO-GO (scoped).** The named family is excluded for EVERY member, by an explicit inequality that holds for every
stiffness mu > 0 and every amplitude, applied BEFORE any lens projection:

> static held solutions of (E1)-(E6) below, unit point baryon, |p| < 1, T(0) = 1, regular core, carrier density
> rho >= 0 on (0, x_ta], matched donors (C(3.5 x_ta) = 0, debit confined outside turnaround), that reproduce the
> six stored endpoint pairs (A, B) within 1e-3 relative

Each such member satisfies `64/125 <= C(x_ta)/C(0.8 x_ta) <= 1` (`Astra63`-independent, proved here in Lean as
`QW5CarrierDyn.two_shell_window` and `two_shell_sharp`). The six stored pairs give `C(x_ta)/C(0.8 x_ta)` =
**+0.221504, +0.220950, +0.222090 (canonical c, m, p)** and **-0.178823, -0.178336, -0.179304 (alt c, m, p)** -
**6/6 strictly below 64/125 = 0.512**. No member of the family reproduces any of the six records. The exclusion is
the *lower* bound of the window, and that bound is the content of the radial equation (the density proxy
`w = C'/u^2 = 4 pi rho~` is strictly decreasing for every eta > 0, (E6)); it is not the known inner-amplitude
obstruction, which is cited as a control only (`Astra63.all_inner_amplitudes`, QW4_CARRIER_BUILD K9a).

Three further results, all measured, all in the same direction:

1. **The benchmark member does not exist.** At mu = 198/Mpc (MKV1) no held solution reaches turnaround for any
   amplitude: the branch ends where `1 + C = 0` at `u_max = z1/eta` with `z1 = 4.493409457909064` the first
   positive root of `tan z = z`, i.e. **u_max = 2.4797 = 0.0221 x_ta** (canonical), 2.7260 = 0.0221 x_ta (alt).
   Nonvacuous reach of 3.5 x_ta requires **eta <= 1.145003e-02, i.e. mu <= 1.2511/Mpc** - a factor 158 below the
   benchmark. W3 (frozen) therefore FAILS in all six cells: no matched-donor member reaches 3.5 x_ta.
2. **The six W1 CENTRAL controls FAIL on all six rows** for the benchmark family (no freedom of shape: every
   member projects to a central mass) and for the record-amplitude member. Numbers in section 6.
3. **The record-amplitude member cannot hold both nodes.** Matching the stored outer carrier `C(x) = 0.134054`
   selects mu = 0.040702/Mpc (descriptive; the ladder bracket), whose inner carrier is `C(0.8x) = 0.053440`
   (ratio 0.597548, inside the window) and whose apparent inner mass is `T(0.8x) = 92.594` against the stored
   `A = 114.452`: the held profile is **21.9 short at the inner node** - the mirror image of the record's 22.9
   deficit at the outer node. For alt the stored outer carrier is *negative* (`-0.059728`), so no positive-density
   member can match it at all (`NOT EVALUATED`, D11).

Not claimed: any statement about non-static (a_c != 0) dynamics, other radial shapes, extended-source baryon
profiles, or any gate word. The six fitted scores stay controls; nothing here is evidence and nothing is adopted.

## 2 · W1 - the held system DERIVED (not inserted)

From the action's own equations (DJN1 EL_rho `rho = -(mu^2/K) S`; EL_Phi `(1/r^2)(r^2 Phi_r)_r = 4 pi G (rho_b + N)`
with `N = rho + div P`; `p = K P_r/a0`; `C_r = 4 pi r^2 rho/M`; static spherical; uniform mu; held branch
a_c = 0 so `S_r = g = G M T/r^2`), in units `r_M = sqrt(G M_b/a0)`, `u = r/r_M`, `eta = mu r_M`, `M = a0 r_M^2/G`,
`K = 4 pi G`:

    (E1) p/(1-|p|) = T/u^2          (E2) C = Q - p u^2 = T^2/(T+u^2) - 1,  Q = T - 1
    (E3) C_u = 4 pi u^2 rho~        (E4) rho_r = -(mu^2/K) S_r
    (E5) C_uu - 2 C_u/u = -eta^2 T  (E6) (C_u/u^2)_u = -eta^2 T/u^2 < 0

`scripts/qw5_derive.py` (sympy 1.13.1, capture `QW5_DERIVE.out`) checks every step as a **literal zero**:
E1 solved to `p = T/(T+u^2)`; E2 `C - (T^2/(T+u^2)-1) = 0`; step A `C''-2C'/u - 4 pi u^2 rho~' = 0`;
step D `r_M^4 mu^2 a0/(M K) - eta^2/(4 pi) = 0`; step E `rho~_u + eta^2 T/(4 pi u^2) = 0`;
E5 `4 pi u^2 rho~_u + eta^2 T = 0`; E6 identity `C''-2C'/u = (C'/u^2)' u^2 = 0`. The origin series
(with `C = a2 u^2 + a3 u^3 + a4 u^4 + a5 u^5 + a6 u^6 + a7 u^7`) gives, order by order,

    a2 = eta^2/2,  a3 FREE,  a4 = -eta^2 (a2+1)/4,  a5 = -eta^2 a3/10,  a6 = eta^2 (1-a4)/18,  a7 = -eta^2 a5/28,

so `C = (eta^2/2) u^2 + a3 u^3 + O(u^4)` and `rho~ = eta^2/(4 pi u) + 3 a3/(4 pi) + O(u)`: the held carrier is a
positive **1/u cusp** at the centre for every eta > 0, with exactly one free amplitude a3 and one free stiffness
eta. (The frozen text said "a3 the single free amplitude"; the recursion confirms it and additionally fixes every
higher coefficient - D1.) At eta = 0 the exact family is `C = a3 u^3` (uniform density), used as the W2 control.

## 3 · W2 - machinery controls: PASS

`scripts/qw5_solve.py` (`QW5_SOLVE.out`; scipy 1.14.1, DOP853, rtol 1e-12, atol 1e-30, integrated in u from the
origin series at u0 = 1e-5 x_end):

| control | measured | threshold | verdict |
|---|---|---|---|
| eta = 0 exact family `C = 0.3 u^3`, max abs error | 3.908e-14 | <= 1e-12 | PASS |
| same, uniform `rho~` spread | 1.665e-16 | — | PASS |
| E5 normalised residual, 1001 -> 2001 nodes | 1.065e-06 -> 2.670e-07, ratio **3.991** | >= 3.5 | PASS |
| algebraic self-consistency `T(C,u)` | 0.000e+00 | <= 1e-12 | PASS |

The controls validate the solver, not the equation; the equation is pinned by W1 (each step a literal zero) and
is the record's own (astra_63_push/THEORY.md).

## 4 · W3 - the family at the MKV1 benchmark: FAIL (frozen outcome)

**The reach law.** Over an amplitude scan a3 in [1e-8, 1e24] x eta^2/(2 x_don), the largest survival radius is
`u_max = 4.493409457909064/eta`, identical to 15 digits at eta = 1.8121, 0.18121, 0.018121 (three stiffnesses,
`QW5_SOLVE.out` section "the reach law"): `4.493409457909064` is the first positive root of `tan z = z`, i.e. the
first zero of `J_{3/2}`. That is the large-amplitude limit of E5, where `T ~ C + u^2 ~ C` and the equation becomes
`u^2 C'' - 2u C' + eta^2 u^2 C = 0`, whose regular solution `u^{3/2} J_{3/2}(eta u)` vanishes first at `z1`.
The branch ends where `C = -1` (the carrier cancels the whole baryon charge, `Y = 1 + C = 0`).

| cell | eta | u_max | u_max / x_ta | x_ta | matched-donor member | W3 |
|---|---|---|---|---|---|---|
| c\|canonical | 1.812092 | 2.4797 | 0.0221 | 112.124742 | **none reaches 3.5 x_ta** | REJECTED |
| m\|canonical | 1.812092 | 2.4797 | 0.0221 | 112.124742 | none | REJECTED |
| p\|canonical | 1.812092 | 2.4797 | 0.0221 | 112.124742 | none | REJECTED |
| c\|alt | 1.648373 | 2.7260 | 0.0221 | 123.272717 | none | REJECTED |
| m\|alt | 1.648373 | 2.7260 | 0.0221 | 123.272717 | none | REJECTED |
| p\|alt | 1.648373 | 2.7260 | 0.0221 | 123.272717 | none | REJECTED |

Reach of 3.5 x_ta requires `eta <= z1/(3.5 x_ta) = 1.145003e-02`, i.e. `mu <= 1.2511/Mpc` at these nodes. At
mu = 198/Mpc the held carrier is a compact object of radius ~4.5 r_M = 0.041 Mpc, inside 0.0221 turnaround - it
cannot be a halo profile at all, for any amplitude.

## 5 · W3c - matched-donor members on the descriptive mu ladder (post hoc, never evidence)

| mu /Mpc | eta | a3 | C(0.8x) | C(x) | ratio | x_z | rho_min | donors |
|---|---|---|---|---|---|---|---|---|
| 198 | 1.8121 | — | — | — | — | — | — | no member (u_max/x_ta 0.022) |
| 19.8 | 0.18121 | — | — | — | — | — | — | no member (0.221) |
| 1.98 | 0.018121 | — | — | — | — | — | — | no member (2.212) |
| 0.198 | 1.8121e-03 | +1.2221e-05 | +4.940764 | +8.926508 | 0.553493 | 284.32 | 1.3e-06 | PASS |
| 0.0198 | 1.8121e-04 | +6.6239e-08 | +0.01192257 | +0.01980223 | 0.602082 | 281.28 | 2.5e-09 | PASS |
| 0.00198 | 1.8121e-05 | +6.5933e-10 | +0.00011713 | +0.00019407 | 0.603520 | 281.08 | 2.4e-11 | PASS |

(c|canonical; c|alt gives 0.552743 / 0.601909 / 0.603488 at the same mu.) In every member: `rho >= 0` on (0, x_ta],
`C(3.5 x_ta) = 0`, the density zero `x_z` sits inside (x_ta, 3.5 x_ta) so all of the debit is outside turnaround,
`C(x) >= C(0.8x)`, and the ratio lies inside [0.512, 1] - the frozen two-radius test passes on the derived profile
for every member that exists. The amplitude scales as `C ~ eta^2`: the record's `C(x) = 0.134054` needs
mu = 0.040702/Mpc, and there `C(0.8x) = 0.053440`, `T(0.8x) = 92.594` against the stored 114.452.

## 6 · W4 - record comparison (descriptive, no threshold)

| cell | stored C(0.8x) | stored C(x) | stored ratio | window | forced R(y,x) | B stored | excess |
|---|---|---|---|---|---|---|---|
| c\|canonical | +0.605201 | +0.134054 | **+0.221504** | OUTSIDE | 142.863016 | 119.972247 | +22.890769 |
| m\|canonical | +0.606718 | +0.134054 | **+0.220950** | OUTSIDE | 142.930880 | 119.972247 | +22.958633 |
| p\|canonical | +0.603604 | +0.134054 | **+0.222090** | OUTSIDE | 142.791537 | 119.972247 | +22.819290 |
| c\|alt | +0.334005 | -0.059728 | **-0.178823** | OUTSIDE | 143.047470 | 120.005700 | +23.041769 |
| m\|alt | +0.334917 | -0.059728 | **-0.178336** | OUTSIDE | 143.096617 | 120.005700 | +23.090917 |
| p\|alt | +0.333108 | -0.059728 | **-0.179304** | OUTSIDE | 142.999179 | 120.005700 | +22.993479 |

The forced outer values reproduce CLOSURE.md's stored deficits exactly (22.891 / 22.959 / 22.819 canonical,
23.042 / 23.091 / 22.993 alt) - an independent cross-check of the arithmetic against QW4_CARRIER_BUILD's K1.

## 7 · W5 - the six W1 CENTRAL controls (both footings separate)

**Machinery control: PASS, 12/12 rows.** `astra_63_push/population.py` and `response.py` were run UNCHANGED into
`_scratch/score/` (1.2 s + 54.0 s, no network); the rebuilt base and the committed `shells.json` table at m = 0.9
and 1.0 reproduce the committed numbers to relative 0.0e+00 .. 4.8e-15 and group z to <= 6.2e-14:

| row | base chi2 committed = rebuilt | m = 0.9 | m = 1.0 |
|---|---|---|---|
| c\|canonical | 199.11175883 | 72.04168250 | 71.69247695 |
| c\|alt | 195.82665415 | 70.16885807 | 69.98105227 |
| m\|canonical | 200.15554473 | 73.96931906 | 73.71831914 |
| m\|alt | 198.73905389 | 73.72775556 | 73.61178284 |
| p\|canonical | 202.32119417 | 74.18471259 | 73.71701756 |
| p\|alt | 196.49080000 | 70.09591155 | 69.82620660 |

Row rule (frozen): PASS iff chi2_48 with p >= 0.01 (chi2 <= 73.68263852) and all five group |z| <= 2.

**P1 - the benchmark family.** No member reaches 0.12 x_ta (section 4), so every member projects to a central
mass: the family's image is the cone `base + sum_b s_b cols[b][:,0]`, `s_b >= 0`.

| row | best single ray chi2 | cone chi2 (NNLS, free per-body amplitudes) | cone max\|z\| | verdict |
|---|---|---|---|---|
| c\|canonical | 170.516 | 62.673 (25 active) | 2.7199 | **FAIL** |
| c\|alt | 169.444 | 62.431 (24) | 2.6985 | **FAIL** |
| m\|canonical | 173.351 | 65.254 (23) | 2.7054 | **FAIL** |
| m\|alt | 173.756 | 66.262 (24) | 2.6864 | **FAIL** |
| p\|canonical | 171.498 | 64.003 (25) | 2.7187 | **FAIL** |
| p\|alt | 168.502 | 62.110 (25) | 2.7064 | **FAIL** |

The cone is an unpenalised 23-25 parameter fit, so its chi2 is not calibrated; even so it fails every row on the
group score (2.69-2.72 against 2). No assignment of central masses passes.

**P2 - the record-amplitude matched-donor member** (mu = 0.040702/Mpc, descriptive), its 11-shell increments at the
frozen node applied to every body, matched debit included:
`shells/X = [1.974e-05, 5.051e-05, 1.064e-04, 2.652e-04, 4.499e-04, 6.051e-04, 1.143e-03, 1.734e-03, 1.804e-03,
-9.671e-04, -5.217e-03]`.

| row | chi2 with debit | max\|z\| | chi2 without debit | verdict |
|---|---|---|---|---|
| c\|canonical | 198.827 | 7.4690 | 198.836 | **FAIL** |
| c\|alt | 195.542 | 7.3560 | 195.551 | **FAIL** |
| m\|canonical | 199.870 | 7.3725 | 199.880 | **FAIL** |
| m\|alt | 198.454 | 7.2779 | 198.464 | **FAIL** |
| p\|canonical | 202.036 | 7.5759 | 202.046 | **FAIL** |
| p\|alt | 196.206 | 7.4398 | 196.216 | **FAIL** |

The scores sit at the base because this profile deposits most of its mass between 1.3 and 3.5 x_ta, where the
CENTRAL lensing kernel is blind. No falsified number: the record's own line is NOT reproduced by a derived profile.

**W5 verdict: FAIL on all six rows for both scored profiles, on both footings separately.** This is a permitted
frozen outcome and it is not corrected by omitting or reversing the debit (both variants fail).

## 8 · Lean layer (algebraic; `QW5CarrierDyn.lean`, `qw5_lean.out`, `qw5_axioms.out`, `qw5_twins.out`)

9 theorems, 0 errors, 0 sorry, axioms exactly `[propext, Classical.choice, Quot.sound]`, non-standard **0**
(`AUDIT QW5CarrierDyn: theorems 9, non-standard 0`): `held_equiv` (E1 -> E2 identity), `p_bounds` (0 < p < 1),
`two_shell_window` (`s^3 C(Y) <= C(sY) <= C(Y)` for 0 <= rho2 <= rho1), `two_shell_sharp`
(`C(Y) <= (125/64) C(0.8Y)`), `leading_coeff` (`a = eta^2/2`), `record_below_window` (the six stored ratios
< 64/125), `exclusion`, `witnesses` (nonvacuity: equality at rho2 = rho1, strict inside), `branch_end_value`.
Twins 3/3 FAIL on content (`window_reversed`, `sharp_wrong_factor`, `leading_coeff_wrong`); controls 3/3 COMPILE.
Build: `python3 scripts/build_qw5.py <empty folder outside the repo>`, from source, LEAN_PATH without the record
lake build folder, Lean 4.34.0-rc2, Mathlib 85e3a25e006c, `QW5_CARRIER_DYN BUILD OK`; driver peak RSS 16.67 MB.
Scope: the algebra of the reduction only; the reduction itself is analytic and recorded above, and the existence
statements are numerical.

## 9 · Compute, files, hypotheses

Run: `scripts/qw5_derive.py` (sympy, seconds); `scripts/qw5_solve.py` **102.96 s wall, peak RSS 76.89 MB**;
`scripts/qw5_score.py` 0.26 s after the 54 s response rebuild; `scripts/build_qw5.py` Lean build, driver peak RSS
16.67 MB. numpy 1.26.4, scipy 1.14.1, sympy 1.13.1, Python 3.14.9. No network. Scratch (`_scratch/`, including the
rebuilt `responses.npz`) is NOT committed.

Files: `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `MUTATE.md`, `scripts/qw5_derive.py`,
`scripts/qw5_solve.py`, `scripts/qw5_score.py`, `scripts/build_qw5.py`, `QW5_DERIVE.out`, `QW5_SOLVE.out`,
`QW5_SCORE.out`, `QW5_CARRIER_DYN_results.json`, `QW5_SCORE_results.json`, `QW5CarrierDyn.lean`, `qw5_lean.out`,
`qw5_axioms.out`, `qw5_twins.out`, `twins/*.lean`, `twins/controls/*.lean`.

Hypotheses actually used: the point-baryon split with a unit baryon and the six stored records at log10 M_b = 10.75,
z = 0.3 (astra_63_push/compensated_results.json, commit 74fbabafbb); THEORY.md's spherical held system; the MKV1
stiffness benchmark mu = 198/Mpc; matched donors per the record's own convention ("the debit starts at 1",
certify.py `static`) at the donor outer edge 3.5 x_ta (compensated.json `donor_edges`); the frozen projection
machinery run unchanged. Both footings reported separately everywhere; nothing pooled.

## 10 · Open steps (named for the next wave)

1. **A non-held (a_c != 0) spherical carrier.** The held branch is what fails here. The named next object is
   THEORY.md's own variational split: minimise `F[C,Q]` over C with |p| < 1 on a finite annulus (Euler equation =
   the radial equation; strictly convex second variation), then check positivity after solving. That object has a
   velocity, stress, charge current and boundary conditions, which the held class does not.
2. **A small-mu held family with resolved shells, scored over its full amplitude cone.** Only the matched-donor
   amplitude was scored (P2, chi2 ~ base because the mass sits at 1.3-3.5 x_ta where the kernel is blind). The
   regime mu ~ 0.02-0.2/Mpc, where the residual chi2 is closest, was not scanned over per-body amplitudes.
3. **The reach law's exact status.** `u_max = z1/eta` is measured to 1e-15 at three stiffnesses and derived in the
   large-amplitude limit (Bessel J_{3/2}); a proof for all amplitudes (i.e. that the maximum survival radius over
   a3 is exactly z1/eta and not merely attained in the scan) is not given here.
4. **Extended-source baryon profiles** at these nodes (no committed profile exists; D6 of QW4_CARRIER_BUILD stands).
5. **The six fitted scores stay controls.** Nothing here regrades them; a derived profile that reproduces them
   would still be a mechanism target, not evidence, and PRX1's new-data rule still applies.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
