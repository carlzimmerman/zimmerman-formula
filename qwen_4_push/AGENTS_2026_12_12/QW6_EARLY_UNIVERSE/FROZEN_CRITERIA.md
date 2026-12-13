# QW6_EARLY_UNIVERSE — FROZEN CRITERIA

Lane QW6_EARLY_UNIVERSE (glm_suggestions/03_EARLY_UNIVERSE_FRONT.md section 2, lane E1),
qwen_4_push wave 2026-12-12. Written **before any script, number, capture or JSON exists in this
folder**; this file is committed alone first. After the commit, changes go in a new dated file,
never by editing this one. Information only: **adopts nothing, changes no gate word.**
kappa = 1/2, the share 5.41 and L* are FITTED. Footings never pooled: canonical
a0(0) = 9.3603e-11 m/s^2, alt a0(0) = 1.1312e-10 m/s^2. No network. No fabricated numbers.
Every number this lane will print depends on the hypothesis set spelled out here, and on no other.

## 0. The frozen question

QW5_QCD_DE_JOIN (e2cdbab8de) supplies `a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0))` and the record's
reading makes that the framework's a0(z). glm E1's question: **does the falling a0(z) actually
suppress linear early structure relative to constant-a0 MOND, or is the time dependence
COSMETIC?** Concretely, on each footing and each of the three frozen arms, and never pooled:

- (Q1) solve the linear growth equation with a0(z) entering the effective gravitational coupling as
  the record prescribes (§2), and with constant-a0 MOND and LCDM-on-the-same-background as the two
  frozen controls;
- (Q2) report `D(z=1)/D(0)`, `D(2)/D(0)`, `D(3)/D(0)` and `f sigma8` at z = 0.5 and z = 1 for the
  three cases on every arm and footing;
- (Q3) apply the decision rule of §6: **COSMETIC** if the framework sits within 1 sigma of
  constant-a0 MOND, **LIVE** if it separates from **both** controls, with the direction and size of
  the separation reported;
- (Q4) carry the join's z = 3 miss (-0.0912 dex in a0(3), canonical arm) **visibly**: the canonical
  arm's growth is quoted on both the join's a0(z) and the record's CPL a0(z) (the miss band), and the
  band's growth cost is printed in the same table as the verdict, never hidden.

## 1. The growth equation (frozen)

Flat FRW background, sub-horizon, scale-independent linear growth of the matter density contrast on
the arm's own background `H(z)`, with an effective, time-only Newton coupling
`mu(z) = G_eff(z)/G`:

```
D'' + ( 2 + dlnH/dN ) D' - (3/2) Omega_m(N) mu(N) D = 0 ,      ' = d/dN ,  N = ln a
Omega_m(N) = Omega_m0 e^{-3N} / E(N)^2 ,      E(N) = H/H0
```

`dlnH/dN` is taken from each arm's own `H(z)` (for w = -1 it reduces to `-1.5 Omega_m(N)`, which is
the form L180/L93 use; the QCD-DE background has w != -1, so the general term is required and the
identity is not used). Growing-mode initial conditions at `N_i = ln(1/1001)` (z = 1000):
`D = a`, `D' = a` (matter-era growing mode). `D(z)/D(0) = D(N)/D(0)` is the reported quantity, so
`D(0)` is the N = 0 value of the same solution. `f = D'/D = dlnD/dln a`; `f sigma8(z) = f(z)
sigma8(0) D(z)/D(0)` with **sigma8(0) = 0.811** (Planck-LCDM, the record's L93/L180 anchor) applied
identically to all three cases, so every F/M and F/L ratio is sigma8-free (control C9).

Derivation of the equation (stated here so the criterion is checkable): conservation of the matter
stress tensor in a perturbed FRW metric gives `delta'' + (2 + dlnH/dN) delta' = 4 pi G_eff rho_m
delta / H^2` at sub-horizon scales for a scale-independent `mu`; `4 pi G rho_m / H^2 =
(3/2) Omega_m(N)`. The same equation is the record's `prep_2026/mi_covariant_pt/solve_growth.py`
line 21 and L180 lines 19-24 (there with `dlnH/dN = -1.5 Omega_m`, exact for matter+Lambda).

Validation (control C1, frozen): with `mu = 1` on a pure LambdaCDM background
(`Omega_m0 = 0.306`, `Omega_Lambda = 0.694`, radiation neglected exactly as L93 does) the ODE must
reproduce the standard growing-mode integral

```
D(a) = (5 Omega_m / 2) E(a) integral_0^a da' / (a' E(a'))^3
```

to **max relative error <= 1e-4** at z = 0.5, 1, 2, 3. A pure-LambdaCDM control is used for this
check (not an arm background) so that the comparison is against the textbook integral, not against a
re-implementation of the same modified background.

## 2. The coupling mapping (frozen) — and its exact status

**Frozen mapping (the only one that lets a0 enter the growth at all, and the record's own):**

```
mu(z) = G_eff(z)/G = nu( x(z) ) ,     nu(x) = 1 / (1 - exp(-sqrt(x))) ,     x(z) = c H(z) / a0(z)
```

Source in the record: `fable_independent_2026/L180_hubble_kernel_growth_prediction.py`, docstring
lines 2-4 ("G_eff(z)/G = nu(cH(z)/a0) with cH0/a0 = (1/kappa) sqrt(8 pi/(3 Omega_Lambda))") and code
line 14 (`nu = lambda x: 1.0/(1.0 - np.exp(-np.sqrt(x)))`); carried in
`L181_desi_dr1_fsigma8_check.py` lines 5-6 and 15. L180 uses a0 constant; **this lane substitutes
the join's a0(z) for a0**, which is the framework's own reading
`a0(z) = a0(0) sqrt(rho_DE(z)/rho_DE(0))` (FINAL_CLOSURE_2026_12_12 section 5; QW5_QCD_DE_JOIN
section 4; A0ZB5_CRITERIA.md section 0).

**Status: POSTULATE — the record's "prescription (B)" — NOT DERIVED.** The record's *derived*
linear-order statement points the other way: L93 / A93 (`L93_LINEAR_GROWTH_SIGMA8.md`) shows that for
the F(Q)Theta Noether dust the MOND operator is cubic in the perturbation, the dust has c_s^2 = 0
exactly, and `G_eff = G`; a0 then appears in **no** linear-cosmology equation. Under that derived
statement all three cases of §3 coincide identically and the time dependence cannot be anything but
cosmetic. This lane therefore states its result **modulo prescription (B)** (`PROVED MODULO ...` in
the §7 words) and freezes the derived null as **control C7**, reported beside every verdict. No claim
of this lane is a derivation of prescription (B).

Two frozen consequences of the mapping, used in the report (both elementary, both checked in code):

- **Monotonicity:** `nu` is strictly decreasing in `x`; `a0(z) <= a0(0)` (i.e. `R(z) <= 1`) implies
  `x_F(z) >= x_M(z)` and hence `1 <= mu_F(z) <= mu_M(z)`. The framework's coupling is therefore
  bracketed between LCDM and constant-a0 MOND wherever R <= 1.
- **The ceiling:** the largest growth suppression any falling a0(z) can produce, at any z with
  R(z) <= 1, is bounded by the constant-a0 MOND enhancement at that z, `mu_M(z) - 1` (in the limit
  `a0(z) -> 0` the framework case tends exactly to the LCDM case). The ceiling is therefore
  computable from the constant-a0 control alone, and is printed as the lane's analytic bound.

Information-only robustness variants (frozen; printed; can change no word unless §6 says so):

- **R1 — alternative nu shape.** `nu = 1/K(X)`, `K(X) = (sqrt(1+4X)-1)/(2 sqrt X)`,
  `X = (cH/a0)^2`, the record's other growth coupling (`prep_2026/mi_covariant_pt/solve_growth.py`
  lines 79-93). Same argument, steeper shape.
- **R2 — the paper's 68 % box envelope.** The join's 9 corners `z_q in {0.54, 0.68, 0.99}` x
  `Delta z_q in {0.64, 0.82, 0.95}` (join section 7), each with its own closed background and Hbar;
  the maximum `S_M` over all 9 corners (framework vs constant-a0 MOND) is reported.
- **R3 — the z = 3 miss band.** The record's CPL a0(z) (`w0 = -0.752`, `wa = -0.86`,
  R(3) = 0.7370362342) in place of the join's R(3) = 0.5974105694 on the canonical arm: the growth
  cost of the -0.0912 dex miss, in dex and in units of the §6 sigma. This is the miss **carried**,
  and it is the one variant that can qualify the canonical arm's word (§9).
- **R4 — the derived null.** `mu = 1` on each arm's background (the L93/A93 statement, C7); all
  three cases collapse to the LCDM case bit-for-bit. Reported as the structural alternative.

## 3. The three cases (frozen)

Per arm and per footing, three and only three word-bearing cases, all on the **same** background
`H(z)`, the **same** `Omega_m0`, and the **same** initial conditions; **only `mu` differs**:

| case | mu(z) | what it is |
|---|---|---|
| **F** framework a0(z) | `nu(cH(z) / [a0(0) R_arm(z)])` | the join's a0(z) in prescription (B) |
| **M** constant-a0 MOND | `nu(cH(z) / a0(0))` | the same prescription with a0 frozen today |
| **L** LCDM on the same background | `1` | no MOND response, same expansion history |

`R_arm(z) = sqrt(rho_DE,arm(z)/rho_DE,arm(0))` from the join's own equations (Eqs. 16-19 of Lee et
al., `z_q = 0.68`, `Delta z_q = 0.82` central; `H0 = 67.74 km/s/Mpc`, `Omega_r h^2 = 4.177e-5`,
`Lambda_QCD = 100 MeV`), implemented here and checked against the join's printed table to 1e-9
(control C2). The M and L columns exist so that the F column's separation has a denominator; no
other control case is admitted.

## 4. The arms (frozen)

| arm | (z_q, Delta z_q) | Omega_m | R_arm(3) | source |
|---|---|---|---|---|
| **canonical** | (0.68, 0.82) | 0.306 | **0.5974105694256834** | join A1, word-bearing (join section 4) |
| **CMB** | (0.68, 0.82) | 0.373 | **0.6273343457192005** | join A2, word-bearing (join section 4) |
| **paper 68 % box** | (0.68, 0.95) | 0.306 | **0.729699** | join section 7, corner (0.68, 0.95), A1's Omega_m |

The box arm is the corner the join itself names as delivering the record's z = 3 value to 0.0043 dex;
it is the paper's-own-1-sigma arm. R_arm(3) values above are the join's printed numbers, quoted, not
recomputed; control C2 recomputes all three to 1e-6 and must pass before any word is issued. Each arm
is run on both footings: `a0(0) = 9.3603e-11` (canonical) and `1.1312e-10` (alt), each at its own
level, never averaged, never mixed.

Every arm's background is closed by `1 = Omega_m + Omega_r + Hbar beta(0)` exactly as the join's
section 2 does; `h(0) = 1` and the Friedmann residual is a control (C3).

## 5. The numbers (frozen)

Word-bearing, printed for all three cases on all three arms on both footings (18 rows), never pooled:

1. `D(1)/D(0)`, `D(2)/D(0)`, `D(3)/D(0)`.
2. `f sigma8(0.5)`, `f sigma8(1)` (sigma8(0) = 0.811, §1).
3. The separations `R_M(X) = X_F/X_M - 1` and `R_L(X) = X_F/X_L - 1` for X in
   {D(1), D(2), D(3), f sigma8(0.5), f sigma8(1)}, in per cent, with sign: **negative = the
   framework is lower (suppressed) relative to that control**.
4. The decision statistic §6 and the verdict.

Information-only (printed, not word-bearing): the a0(z) and mu(z) tables; `dlnH/dN`; the analytic
ceiling `mu_M(z)-1`; R1-R4; the 9-corner envelope; the `f` values; the growth index
`gamma = ln f / ln Omega_m` at z = 0.

## 6. The decision rule (frozen)

**Sigma bar.** `sigma_bar = 0.010` — a 1 % fractional error on `f sigma8`, the record's own tightest
named RSD reach (L181 line 46: "Precision needed to test the equation at 3 sigma at z ~ 0.3-0.6: ~1%
on f sigma8 (DESI DR1: 10-19%; DESI final ~ 1-2%)"). Secondary, reported beside it and never
substituted: `sigma_leg = 0.10`, DESI DR1's smallest per-bin error (10-12 % at z = 0.51-0.92,
L181 Table 9).

**Probes.** The five frozen probes are `z in {1, 2, 3}` on D and `z in {0.5, 1}` on f sigma8.

**Statistics.** For each control X in {M, L}:

```
S_X = max over the five probes of |R_X| / sigma_bar      (dimensionless, in sigma_bar units)
```

**Verdicts, per arm and per footing** (6 verdicts, never pooled):

- **COSMETIC** iff `S_M <= 1` (the framework is within 1 sigma of constant-a0 MOND at every probe).
- **LIVE** iff `S_M > 1` **and** `S_L > 1` (it separates from **both** controls); the separation
  direction and size at the separating probe(s) are the front's first numbers.
- **UNDECIDED BY RULE** iff `S_M > 1 >= S_L`. Frozen as a possible outcome; with the frozen
  monotone mapping it cannot occur (a larger MOND response than the constant-a0 one is impossible at
  R <= 1), and if it did occur it would be reported as a DEPARTURE, not silently scored.

**Lane word.** `LIVE` if **any** of the 6 verdicts is LIVE (one live separation makes the front
live); `COSMETIC` only if **all 6** are COSMETIC. If mixed, both counts are printed and the lane word
is LIVE with the counts. This asymmetry is deliberate and frozen: a negative result must hold
everywhere to be reported as a closure; a positive one needs one witness.

## 7. Words (frozen)

House words exactly: `PROVED (scope)` / `PROVED MODULO <named step>` / `OPEN (step)` / `REFUTED` /
`NOT EVALUATED` / `STATEMENT FALSE`. Lane words: `COSMETIC` / `LIVE` / `UNDECIDED BY RULE`, each
always printed with its scope. This lane may write **"COSMETIC (PROVED MODULO prescription B)"** at
most: it does not derive prescription (B), does not adopt the join, does not re-fit anything, and
never writes a gate word. The non-linear/formation regime (glm E2) and the JWST number densities
(glm E3) are `NOT EVALUATED` here.

## 8. Twins (frozen; each must FAIL on content, exit 1)

Twins are run as `MUTATE=<name> python3 -B qw6_eu_growth.py`. Each twin mutates one load-bearing
piece; each frozen clause below must then **fail**, with the measured violation printed. A twin that
passes means the criteria were wrong and is a DEPARTURES item, not a result.

| twin | mutation | frozen clause that must fail | why it must fail |
|---|---|---|---|
| **T1 `frozen_a0`** | hold a0 constant: `a0(z) := a0(0)` in case F | `W1`: `|D_F(3)/D_M(3) - 1| > 1e-5` **and** `R_F(3) = 0.5974105694 +- 1e-9` | with a0 constant, case F is case M bit-for-bit: the separation is exactly 0 and R(3) = 1, so both halves of W1 fail |
| **T2 `drop_join_rho`** | drop the join's `rho_DE(z)`: use the record's CPL `R(z)` in every arm | `W2`: `R_canonical(3) = 0.5974105694 +- 1e-9` **and** `R_CMB(3) = 0.6273343457 +- 1e-9` | the CPL shape gives 0.7370362 in both arms: the join's rho_DE(z) is load-bearing and its removal is detectable at 0.14 in R |
| **T3 `swap_arms`** | swap the canonical and CMB `R(z)` (and their backgrounds' Omega_m) | `W3`: `R_canonical(3) = 0.5974105694 +- 1e-9` **and** `R_canonical(3) < R_box(3) - 0.10` | after the swap the canonical arm carries 0.6273343 and the CMB arm 0.5974106: the arm identities and their ordering fail |

Each twin prints, beside its failure, what it does to the D(z) table and to the verdict, so the
report can state whether even the mutated model would have been COSMETIC (diagnosis, not a word).

## 9. Controls (frozen; each must compile and pass, exit 0)

| id | control | tolerance |
|---|---|---|
| **C1** | the ODE with mu = 1 on a pure LambdaCDM background reproduces the standard integral `D(a) = (5 Omega_m/2) E(a) int_0^a da'/(a'E(a'))^3` | max rel <= 1e-4 at z = 0.5, 1, 2, 3 |
| **C2** | the `rho_DE(z)` implementation reproduces the join's printed R(z) for A1 and A2 (z = 0.5, 1, 2, 3) and the box corner's R(3) | <= 1e-9 (A1/A2), <= 1e-6 (box) |
| **C3** | the Friedmann residual `|h^2 - src - Hbar h beta|/h^2` on every arm at every grid z | <= 1e-12 |
| **C4** | initial-condition independence: `N_i = ln(1/1001)` vs `ln(1/3001)` leaves D(z)/D(0) unchanged | <= 1e-6 at every probe |
| **C5** | solver convergence: rtol 1e-10 vs 1e-12, and a 2x denser output grid, leave D(z)/D(0) unchanged | <= 1e-6 |
| **C6** | the `nu` implementation reproduces L180's own printed values `G_eff/G = 1.0765` (canonical) and `1.0988` (alt) at z = 0 **using L180's own constants** (h = 0.6736, Omega_m = 0.3138, a0 = 9.3619e-11 / 1.1279e-10) | <= 2e-4 |
| **C7** | the derived null (L93/A93): with mu = 1 for all three cases, `|D_F - D_M|/D <= 1e-15` and `|D_F - D_L|/D <= 1e-15` | as stated |
| **C8** | bracketing: `min(mu_L, mu_M) <= mu_F <= max(mu_L, mu_M)` at every grid z on every arm (the mapping's own algebra) | exact, 1e-15 |
| **C9** | sigma8-independence: recomputing f sigma8 with sigma8(0) = 0.7 and 0.9 leaves every F/M and F/L ratio unchanged | <= 1e-14 |
| **C10** | physical sanity: `f(z=0)` of case L on the canonical arm lies in [0.51, 0.55] (the record's L93 value for Omega_m = 0.315 is 0.5271) and `gamma(0) = ln f/ln Omega_m` in [0.50, 0.60] | as stated |

Additionally `controls/check_growth.py` is an **independent** implementation (fixed-step RK4 at
1e-4 step, separate constants, `rho_DE` rebuilt from `beta` and `H` in a different algebra) that must
reproduce the main script's D-ratios to <= 1e-5 and must pass its own copies of C1, C2, C7, C8. Its
capture is `controls/controls.out`.

## 10. Failure rules (frozen, in order)

1. If **C1** fails, no growth number is reported (word: `OPEN (solver)`), because a code that cannot
   reproduce LCDM cannot compare three cases.
2. If **C2** fails, the background is not the join's and no word is issued (`OPEN (background)`);
   the join's own numbers are quoted instead, with the violation shown.
3. If any **twin passes**, the criteria were wrong: DEPARTURES records it and the affected clause is
   withdrawn, not reinterpreted.
4. If **R3** (the z = 3 miss band) moves `f sigma8` by more than `sigma_bar` at any probe, the
   canonical arm's verdict is quoted as a **band** on both a0(z) shapes and the word carries the
   qualifier `MISS CARRIED`; the miss is never removed from the table.
5. If the two footings disagree in verdict, both are printed; the lane word follows §6's rule over
   the 6 verdicts and the disagreement is named in the REPORT.
6. A number enters the REPORT only from a committed script and its committed capture; no number is
   quoted from memory, from the join's text, or from an uncommitted run.

## 11. What this lane does not do

No non-linear collapse, no formation machinery, no JWST number densities (glm E2/E3: `NOT
EVALUATED`). No re-fit of the join or of the paper; the arms are the join's own arms. No
Boltzmann/CMB transfer (QW4_BOLTZ/`QW5_BOLTZ2` are read only to establish that no D(z) machinery
exists there; they carry C_l, not growth). No adoption of QCD-DE, of prescription (B), or of the
framework's a0(z) reading. No gate word, no change to any gate word. `_scratch/` is untracked and
never committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
