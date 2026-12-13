# QW6_EPOCH_BBN_AUDIT — FROZEN CRITERIA

Lane QW6_EPOCH_BBN_AUDIT (neon #1), wave 2026-12-12. This file is committed ALONE, before any
script, result, capture, number or Lean file exists in this folder. Read-only refs:
`astra_63_push/gravity/Epoch.lean` (pin 63a9fb49), `astra_63_push/gravity/Expansion.lean`,
`astra_63_push/gravity/Tensor.lean`, `astra_63_push/gravity/Certificate.lean` (pin 2fe55519),
`closure_2026_12_10/FPC1_first_principles_chain/FPC1_A10.lean` (pin cdd77b4c), the B2 background
`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` (pin 215ea5a0), the
BOLTZ/BBN record `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/` (pin 7c6a191b) and the L84 BBN note
`fable_independent_2026/L84_STIFF_BBN_BOUND.md` (pin e692a21e), `QW5_QCD_DE_JOIN/REPORT.md`
(pin e2cdbab8), and the claim text `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md`
and `04_TWENTY_LANES_FOR_QWEN4.md` (untracked working-tree files, read-only, quoted). Nothing is
edited outside this lane. No network. No fabricated numbers. Footings are reported separately and
never pooled or averaged.

## 1. The claim under audit

The frozen claim (neon #1, quoting the Epoch.lean reading):

> Constant `mu = 198/Mpc` leaves the exact stiff-carrier term `(K D / mu)^2 a^-6` in the
> Friedmann equation. With `Omega_stiff,0 ~ 6.81e-14` this gives
> `rho_stiff/rho_rad(z) ~ 6.8e7` at `z_BBN = 3e8`; constant `mu` is therefore killed by BBN
> unless `mu_phys` grows toward the past as `mu_phys(a) = mu_0 a^-p` with `p >= 1`.

Three separable claims are audited:

- **C1 (coefficient):** the term is exactly `(K D/mu)^2 a^-6` in the record's units, with
  `rho_stiff = K D^2/(2 mu^2 a^6)`, `p_stiff = rho_stiff` (w = +1), and no other coefficient.
- **C2 (magnitude):** with `mu = 198/Mpc` and the record's background,
  `rho_stiff/rho_rad(z=3e8)` is `6.8e7` (the claim prints 6.81e7 from 6.8075e-14).
- **C3 (threshold):** the exact minimum exponent is `p_min = 1`, i.e. the stiff term must dilute
  at least as fast as radiation (`a^-4`), so any `p < 1` is excluded.

The audit can return **BLOW-UP CONFIRMED** (C2 magnitude and the kill exist; C3's exact
threshold is replaced by the derived `p_min`), **BLOW-UP REFUTED** (the term or the magnitude does
not exist as claimed; the exact error is printed), or **OPEN (missing element)** with the missing
element named. The figure word is one of **EXACT**, **APPROXIMATE**, **WRONG**, each with the
hypothesis set named.

## 2. Exact coefficient and provenance (no numerical hypothesis)

In the record's Lean units (c = 1), from `FPC1_A10.lean`:
`f(q) = mu^2 (q-1)^2/(2K)`, `Lred = N a^3 f(tau'/N)`, `q = tau'/N`. Then
`n = f'(q) = mu^2(q-1)/K`, `D = a^3 n = mu^2 a^3 (q-1)/K`, hence `q-1 = K D/(mu^2 a^3)`;
`p = f(q) = K D^2/(2 mu^2 a^6)` and `eps = q f' - f = D/a^3 + K D^2/(2 mu^2 a^6)`.
`Expansion.lean` names `stiff := K D^2/(2 mu^2 a^6)` and proves
`3 H^2 = Lambda + 2K[(B+D)/a^3 + stiff]`; `Tensor.lean` proves `rho = (B+D)/a^3 + stiff` and
`pressure = stiff`; `Epoch.lean` prints `load K mu B D = 2K(B+D) + (K D/mu)^2` at `a = 1`.
Thus `2K rho_stiff = (K D/mu)^2 a^-6` exactly. Restoring c in physical units (the Friedmann
equation carries `2K rho/c^2`) gives the coefficient `(K D/(c mu))^2 a^-6`; this is the c-restored
form used for every physical number below. The provenance is the conserved quadratic clock charge
(`Expansion.lean` `clock`, `conserved`; `Certificate.lean` `sameAction`, `noVacuumRefit`), not a
refit and not an added fluid. The audit must reproduce this chain as literal zeros in sympy.

## 3. Frozen hypothesis sets (inputs; no result is frozen here)

All numbers are printed per hypothesis set and per footing; nothing is pooled.

- **H_A (word-bearing, record background + first-principles radiation):** flat FRW, GR; B2 fit
  `h = 0.6740783101172539`, `omega_b = 0.022356930725653812`,
  `omega_c = 0.12094167604861616` (B2 JSON, pin 215ea5a0); `T_CMB = 2.7255 K`, `N_eff = 3.046`
  (stated, standard, as in QW5_BOLTZ2); `omega_gamma` computed from
  `pi^2 k_B^4 T^4/(15 hbar^3 c^3 c^2)` with `G = 6.67430e-11`, `hbar = 1.054571817e-34`,
  `k_B = 1.380649e-23`, `c = 299792458`; `f_nu = (7/8)(4/11)^(4/3)`;
  `Omega_r(h) = omega_r/h^2`. `mu_0 = 198/Mpc`; `H_0/(c mu_0)` is evaluated as
  `h * 1e5/(c * 198)` (the Mpc cancels exactly when `mu_0` is per Mpc and `H_0` is in km/s/Mpc).
  `Omega_c = omega_c/h^2`; `Omega_stiff,0 = (3/4) Omega_c^2 (H_0/(c mu_0))^2`, from
  `2K D/c^2 = 3 H_0^2 Omega_c` (D is the dark charge; the 5.41 share is FITTED).
- **H_B (record BOLTZ2 radiation constant):** H_A but `omega_gamma = 2.4697e-5` exactly as used
  by the record's committed recombination module (`QW5_BOLTZ2/qw5_boltz2_recomb.py`). This is the
  background that prints `z_rec = 1089.3402189807564`; it is carried separately, never averaged
  with H_A.
- **H_C (the claim's own rounded inputs, control):** `H_0 = 67.74 km/s/Mpc`,
  `Omega_c = 0.264`, `Omega_r = 9.0e-5`, `mu = 198/Mpc`, `Mpc = 3.0857e22 m` (the QW4 convention).
  This set is used only to reproduce the printed `6.8075e-14` and `6.81e7` of the claim.

Footing mapping (both printed, never pooled):

- **F-stiff (primary, a0-independent):** the stiff term contains no `a0`. With the same
  `(h, Omega_c, Omega_r, mu_0)` the canonical and alt footings give bit-identical `R(z)` and
  `p_min`; this is an identity by construction (the record's own statement in L84 and QW5_BOLTZ2),
  not a pooled average. Both columns are printed.
- **F-closure (secondary):** if the record's law `a0 = c H_Lambda/Z`, `Z = sqrt(32 pi/3)`,
  `H_Lambda = H_0 sqrt(Omega_Lambda)`, and flatness with the B2 `omega_b, omega_c, Omega_r` are
  imposed, each footing fixes its own `h`:
  `h_foot = sqrt((a0 Z/(c H100))^2 + omega_b + omega_c + omega_r)`, `H100 = 100 km/s/Mpc`.
  The canonical footing must reproduce the B2 `h` (control), and `Omega_stiff,0` is printed per
  footing. `R(z)` remains footing-identical because `Omega_stiff ∝ h^-2` and `Omega_r ∝ h^-2`;
  the cancellation is checked to 1e-12 and stated, never used to average the absolute columns.

BBN anchors (all printed; the strictest is word-bearing for `p_min`):

- **A-frozen:** `z_BBN = 3e8`, the claim's own anchor; `Delta N_eff` conversion in the
  post-e±-annihilation convention: `rho_stiff/rho_rad = Delta N_eff f_nu/(1 + N_eff f_nu)`.
- **A-1MeV (record L84):** `T_BBN = 1 MeV`, `a_BBN = 2.35e-10` (L84's own simple row),
  `g_*(1 MeV) = 10.75`; `rho_stiff = Delta N_eff (7/8) rho_gamma`,
  `rho_rad = (g_*/2) rho_gamma`, so `R_max = Delta N_eff (7/8)/(g_*/2)`.
- **A-D (record L84):** `T_BBN = 0.07 MeV`, `a_BBN = 3.36e-9` (L84's deuterium-bottleneck row),
  same `R_max` as A-1MeV.
- **CMB equality:** matter-radiation equality `z_eq = Omega_m/Omega_r - 1` computed on the same
  background, and the record's `z_rec = 1089.3402189807564` anchor (QW5_BOLTZ2, pin 7c6a191b,
  `QW5_BOLTZ2_results.json`). The stiff-radiation equality redshift (where `R = 1`) is printed as
  a diagnostic.

## 4. The p_min problem (exact statement)

For `mu_phys(a) = mu_0 a^-p` the frozen substitution (the claim's own, N1's background reading) is
`(K D/(c mu_phys))^2 a^-6 = (K D/(c mu_0))^2 a^{-6+2p}`, so

    R(z; p) = rho_stiff/rho_rad = R_0 (1+z)^{2-2p},   R_0 = Omega_stiff,0/Omega_r,0.

The requirement `|Delta N_eff| < 0.1` at every epoch from today through BBN and CMB equality is

    R(z; p) < R_max   for z in {z_eq, z_rec, z_BBN},

with `R_max` fixed by the anchor's `Delta N_eff` conversion. Because `R(z;p)` is monotone in z for
`p != 1` (growing toward the past for `p < 1`, decaying for `p > 1`), the binding epoch is either
BBN (for `p < 1`) or `z = 0` (for `p > 1`); the exact root is

    p_min = 1 - ln(R_max/R_0) / (2 ln(1+z_BBN)).

`p_min` is solved twice: by this closed form (mpmath, 80 digits) and by bisection on the monotone
function (independent code path); the two must agree to 1e-12. The exact root is printed with its
hypothesis set and its anchor; the carrier-term exponent `n = -6 + 2 p_min` is printed beside it.
The word `p_min = 1` from C3 is tested explicitly. `p` values tested:
`p = 0` (the constant benchmark, boundary), `p = 1` (the claim's radiation-slope threshold),
`p = 3/2` (the record's N1 amplitude-weighted candidate, `mu_eff^2 ∝ rho_c ∝ a^-3`), and
`p = p_min` on every anchor. The full N1 action derivation is NOT attempted; the substitution is a
named hypothesis and is reported as such (OPEN: the N1 background solution's exact charge
normalization).

## 5. The 1e-12 rule

Every number that carries a word must be produced twice by independent code paths, and the two
must agree to **<= 1e-12 relative** (or <= 1e-12 absolute for numbers of order 1) before it is
printed. The two paths are: (i) the mpmath closed form at 80 digits; (ii) a Decimal/direct
`rho_stiff = K D^2/(2 mu^2 a^6)` over `rho_rad = Omega_r rho_crit c^2 a^-4` evaluation at
`a = 1/(1+z)`, with `D` obtained from `2K D/c^2 = 3 H_0^2 Omega_c`. Constants are exact literals
as stated; no intermediate rounding; the printed value carries at least 13 significant digits and
its relative difference from the second path. The claim's own `6.81e-14` and `6.8e7` are compared
to the computed values at their printed precision; a difference larger than the printed precision
is reported as APPROXIMATE, never as exact. The `z_rec` anchor is reproduced by running the
record's committed recombination module unchanged (read-only import, no writes) and comparing to
the committed JSON; the `Omega_stiff,0` control is reproduced algebraically both ways. "Exact"
is claimed only for a value reproduced under its own stated hypothesis set to 1e-12; "approximate"
for a printed figure that differs by more than its last printed digit; "wrong" if the sign,
exponent, or order of magnitude is not reproduced.

## 6. Controls (must run and PASS; each is a separate code path)

- **K1 (coefficient):** sympy literal-zero checks of the derivation of section 2:
  `p - K D^2/(2 mu^2 a^6) = 0`, `eps - (D/a^3 + stiff) = 0`, `2K stiff - (K D/mu)^2 a^-6 = 0`,
  the `Epoch.lean` `load` identity at `a = 1`, and the c-restored form `(K D/(c mu))^2`.
- **K2 (Omega_stiff,0):** H_C reproduces the claim's `6.8075e-14` to 1e-12 relative.
- **K3 (z_rec):** the record's committed recombination module reproduces
  `z_rec = 1089.3402189807564` (exact against its JSON, and within 2 % of the frozen 1089.34
  anchor, the record's own R1 line).
- **K4 (closure):** on H_A, the canonical footing's `h` reproduces the B2 `h` to <= 1e-7 relative;
  the alt footing's `h` is printed; the `R_0` cancellation between footings is <= 1e-12 relative.
- **K5 (independent magnitude):** the direct `rho_stiff/rho_rad` evaluation and the closed form
  agree to 1e-12 at z = 0, z_rec, z_eq and z_BBN.

A control failure means NO VERDICT for the row it carries; it is reported, not repaired.

## 7. Twins (each must FAIL on content; a twin that passes means these criteria are wrong)

- **T1 `signflip`:** the exponent sign is flipped (`a^{-6-2p}` instead of `a^{-6+2p}`), asserting
  `p_min = -0.572...` and "any p >= 0 passes". It must fail: `p_min` must lie in `(0, 1)`, and its
  own `p = 0` row still gives `R(3e8) = 6.7e7`.
- **T2 `drop_a6`:** the `a^-6` is dropped and the stiff term treated as radiation-like `a^-4`,
  asserting "constant mu is BBN-safe (`R = R_0 = 7.4e-10`)". It must fail: the frozen term is
  `a^-6`; its `R(3e8)` is 15 orders below the `a^-6` value and below the blow-up line.
- **T3 `p0`:** constant `mu` (`p = 0`) is asserted to pass `|Delta N_eff| < 0.1`. It must fail:
  `R(3e8) = 6.7e7` and `Delta N_eff = 5.0e8`.

Each twin prints its own measured number, the criterion it fails, and exits non-zero. A runner
checks exit codes and the named failure reason; a twin that exits zero is a criteria failure.

## 8. Words (fixed before the run)

- Verdict: **BLOW-UP CONFIRMED (numbers, p_min)** / **BLOW-UP REFUTED (exact error)** /
  **OPEN (missing element)**. Sub-claims use the lane vocabulary **PROVED (scope)** /
  **PROVED MODULO (named step)** / **OPEN (step)** / **REFUTED** / **NOT EVALUATED** /
  **STATEMENT FALSE**.
- Figure words: **EXACT** / **APPROXIMATE** / **WRONG**, each attached to a named hypothesis set.
- `p_min` is **DERIVED (hypothesis set)** only if both solvers agree to 1e-12 and the anchors are
  printed; otherwise **NOT EVALUATED (missing element)**.
- The claim's `p >= 1` threshold is one of: **CONFIRMED** / **REFUTED (exact p_min)** /
  **NOT EVALUATED**.
- No gate word is changed; nothing is adopted. `kappa = 1/2`, the share `5.41` and `L*` are
  FITTED.

## 9. Failure rules

- Any fabricated or unprinted number is the fatal error; the lane reports FAIL.
- Any twin that passes falsifies these criteria; the lane reports the criteria defect and does not
  claim a verdict it cannot support.
- Any control failure removes the word from the row it carries.
- If the coefficient chain or the `a^-6` cannot be reproduced, the verdict is REFUTED with the
  exact error, not softened.
- If the background or the `Delta N_eff` conversion is ambiguous, both readings are printed and
  neither is pooled; the word is carried only by the frozen primary H_A + A-1MeV (strictest).
- A negative or null result is a deliverable; an invented PASS is not.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
