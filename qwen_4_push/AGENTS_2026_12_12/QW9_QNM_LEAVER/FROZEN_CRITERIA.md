# QW9_QNM_LEAVER · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW9_QNM_LEAVER`, the successor of
`QW8_QNM_SOLVER` (pillar 28b of `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`).
`QW8_QNM_SOLVER` validated the Schwarzschild anchor (`M omega = 0.3736716843 -
0.0889623158 i`, `1.16e-6` from the transcribed `0.373672 - 0.088962 i`) and then
**failed** its own SdS `Lambda -> 0` gate (`2.02e-1` vs the frozen `1e-4`), naming
the exact missing step: *"Leaver's continued fraction in the SdS geometry ... or a
hyperboloidal time-domain extraction"*. Its coefficient was `NOT EVALUATED` and its
word `OPEN`.

This lane takes that named step and produces the `ell = 2` axial coefficient `c1`.

This file is the frozen question. It is committed **ALONE**, pathspec-only, through
a private `GIT_INDEX_FILE`, before the lane contains any script, number, capture or
result. No threshold, target, potential, ladder, word or acceptance rule below may
move after this commit; every deviation is a `DEPARTURES.md` entry (D1..Dn).

**Information only. This lane adopts nothing, writes no gate word for the record and
changes no gate word.** `kappa = 1/2`, the share `5.41` and `L*` are FITTED, never
derived. Footings are never pooled: canonical `a0 = 9.360324825027975e-11 m/s^2`,
alt `a0 = 1.1312035414413022e-10 m/s^2`, reported separately, never averaged, never
mixed. **No a0 enters any number of this lane**: the record's `Lambda = 3 Omega_L
H0^2/c^2` is fixed by `H0` and `Omega_L` and is footing-independent. **No network.
No fabricated number**: every number is printed by a rerunnable script from a
committed input, and an honest NEGATIVE (or an honest `OPEN`) is a deliverable.

## 1 · The frozen question

For the record's static spherical vacuum form

    f(r) = 1 - 2M/r - Lambda r^2/3        (Lean: QW5B7L.fL_eq_record, pin 17265a3dda)

with `G = c = 1`, `M = 1` (so `r_h -> 2`, `Lambda -> 0`), axial (odd-parity)
Regge-Wheeler gravitational perturbations `l = 2`, answer in this order:

1. **Anchor gate (must pass FIRST).** A Leaver continued fraction, with the
   recurrence derived symbolically from the ODE, must reproduce the validated
   Schwarzschild value `M omega = 0.3736716843 - 0.0889623158 i` (`QW8_QNM_SOLVER`,
   commit `86ff683ce4`) to the frozen line C1, **and** the transcribed six-decimal
   anchor `0.373672 - 0.088962 i` to QW8's own line. **No SdS number may be quoted
   anywhere in the lane unless C1 passes.**
2. **`Lambda -> 0` gate.** The SdS instrument must have an intercept at
   `Lambda M^2 -> 0` that reproduces the anchor to the frozen line C3. An
   instrument that fails its own `Lambda -> 0` limit delivers `OPEN` and no
   coefficient (QW8's failure mode, inherited).
3. **The coefficient.** If and only if C1, C1b, C3 pass, deliver

       omega(Lambda) = omega(0) * (1 + c1 * Lambda M^2 + O((Lambda M^2)^2)),
       c1 = (1/omega(0)) * d omega / d(Lambda M^2) |_{Lambda=0},

   for the **axial** sector, from **two independent instruments** that must agree
   (C4). The polar (even-parity) coefficient is named `OPEN`: isospectrality is
   broken by `Lambda`.
4. **Grade vs the record's `Lambda`.** For M87*, Sgr A* and a `30 Msun` remnant,
   print `|d omega/omega| = |c1| Lambda r_g^2`, its ratio to the PROVISIONAL LIGO
   ringdown precision `0.10`, and the word PASS / FAIL / OPEN (C6). Print also
   whether the frozen allowance `|c1| <= 45` used by `QW8_QNM_SOLVER` §5 and
   `QW8_STRONG_LAB` tier (b) is **confirmed or refuted** by the measured `c1` (C7).

## 2 · Frozen PASS / FAIL / OPEN lines

| id | line | PASS iff | FAIL iff | OPEN otherwise |
|---|---|---|---|---|
| **C1** | anchor via Leaver CF: reproduces `0.3736716843 - 0.0889623158 i` | `max(|dRe|,|dIm|)/|omega| <= 1e-6` | `> 1e-4` | between |
| **C1b** | C1 stability under instrument parameters (CF depth, precision, radius) | spread `<= 1e-6` relative | `> 1e-3` | between |
| **C2** | Leaver CF convergence witness (depth ladder) | `|omega(N=800) - omega(N=400)|/|omega| <= 1e-10` | `> 1e-6` | between |
| **C3** | SdS `Lambda -> 0` intercept | `|omega_intercept - omega_anchor|/|omega_anchor| <= 1e-4` | `> 1e-2` | between |
| **C4** | coefficient extraction: two instruments + two fit windows | both instruments agree `<= 5 %`, and `c1` stable `<= 5 %` between the two largest-`Lambda` fits and the small-`Lambda` fits | agreement `> 50 %` or stability `> 50 %` | between |
| **C5** | eikonal algebra (control, not the coefficient) | `dOmega_c/Omega_c = -4.5 Lambda M^2` at `r_ph = 3M`, symbolic residual 0 | non-zero residual | — |
| **C6** | observation grade | `|d omega/omega| <= 1e-5 * LIGO_precision = 1e-6` on EVERY reported hole | `> LIGO_precision = 0.10` on any hole | between |
| **C7** | the frozen `|c1| <= 45` allowance | `|c1| <= 45` (allowance CONFIRMED) | `|c1| > 45` (allowance REFUTED; the grade is then recomputed with the measured `c1`, C6 re-evaluated, and `DEPARTURES.md` records the refutation) | — |

`LIGO_precision = 0.10` is the **PROVISIONAL** transcription used by
`QW8_STRONG_LAB` (`FROZEN_CRITERIA.md` §2 tier (b), pin `953892737d`) and inherited
by `QW8_QNM_SOLVER`. The grade is printed both against `0.10` and against a tighter
`1e-6`, so the word does not depend on the remembered value. Thresholds are the
same for every `Lambda` on the ladder: the instrument is the same instrument.

**The frozen words, exactly one per sub-line:** `PASS`, `FAIL`, `OPEN`. Lane words
additionally allowed: `PROVED (scope)`, `PROVED MODULO <named step>`,
`NOT EVALUATED`, `STATEMENT FALSE`. The lane's headline word is fixed by §6.

## 3 · Frozen definitions, inputs and methods (no post-hoc latitude)

**3.1 Equation.** `psi'' + (f'/f) psi' + (omega^2 - V)/f^2 psi = 0`, with
`V = f[l(l+1)/r^2 - 6M/r^3]`, `l = 2`, `M = 1`. In the tortoise variable
`w = int dr/f` this is `psi_ww + (omega^2 - V) psi = 0`. **Boundary conditions:**
ingoing at `r_h` (`psi ~ e^{-i omega w}`) and outgoing at `r_c`
(`psi ~ e^{+i omega w}`); the fundamental is the root continuously connected to the
Schwarzschild `n = 0` mode.

**3.2 The SdS axial potential is an ASSUMPTION of this lane, frozen here** (identical
to `QW8_QNM_SOLVER` §3.2): `V = f[l(l+1)/r^2 - 6M/r^3]`, `Lambda` entering only
through `f`. The "mass-function" form `V_mf = f[l(l+1)/r^2 - 6m(r)/r^3]` with
`f = 1 - 2m(r)/r` is algebraically `V_mf = V - Lambda f`; it is **NOT** the primary
form, and its coefficient is computed **only** as a printed sensitivity
(`DEPARTURES.md`), never as the lane's `c1`. No derivation of the SdS axial
potential from the linearized field equations is delivered by this lane and none is
claimed (named `OPEN`, §7).

**3.3 Anchor sources.** `0.3736716843 - 0.0889623158 i` is `QW8_QNM_SOLVER`'s
validated computation (pin `86ff683ce4`, `scripts/qw8qnm_core.py`); `0.373672 -
0.088962 i` is the Berti-Cardoso-Will (2009) `ell = 2, n = 0` tabulation transcribed
by `QW8_STRONG_LAB` control C3 (pins `953892737d`, `1e69d0ea1d`), flagged
PROVISIONAL there. Both are frozen targets; the transcription is not moved.

**3.4 The record's `Lambda`.** `Lambda = 3 Omega_L H0^2/c^2` with
`H0 = 67.40 km/s/Mpc`, `Omega_L = 0.6847`, exactly as
`closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` lines 33-36 (pin
`5d86eb3910`): `Lambda = 1.0904327318149523e-52 m^-2`,
`Lambda r_g^2(M87*) = 1.0045373880144221e-26`. `Lambda` is **footing-independent**;
the lane uses `Lambda M^2 = Lambda r_g^2`. Frozen hole values (computed by the
script from the record's `Lambda` and the masses `6.5e9`, `4.0e6`, `30 Msun`, not
transcribed): M87* `1.0045373880144221e-26`, Sgr A* `3.8041859e-33`, 30 Msun
`2.1397908e-43`. A **diagnostic** (never a result) prints the record's registered
footing identification `H_Lambda = Z a0/c`: canonical, alt, against
`H0 sqrt(Omega_L)`.

**3.5 The instruments, frozen here.**

- **L1 — Leaver continued fraction (Schwarzschild, `Lambda = 0`).** The recurrence
  is derived **symbolically** (sympy, exact rational coefficients) from the ODE for
  the ansatz `psi = e^{i omega r} (r-2)^{-2 i omega} r^{2 i omega} sum_{n>=0} a_n
  x^n`, `x = 1 - 2/r` (Leaver's `x`; the singular points map to `x = 0` (`r_h`),
  `x = 1` (infinity), `r = 0` -> `x = infinity`, so the series converges on the
  whole physical domain). The recurrence is `alpha_n a_{n+1} + beta_n a_n +
  gamma_n a_{n-1} = 0`; the QNM condition is the minimal-solution (continued
  fraction) condition
  `beta_0 - alpha_0 gamma_1/(beta_1 - alpha_1 gamma_2/(beta_2 - ...)) = 0`,
  evaluated by truncated downward recursion at depth `N` (frozen ladder
  `N = 50, 100, 200, 400, 800`), Newton in the complex plane. The derivation is
  re-checked by an independent residual test of the recurrence at random `n`
  (control K1).
- **S1 — truncated-asymptotic shooting (SdS, primary).** The QW8 `S1` construction
  (inward integration from a far start, eigenvalue condition = vanishing of the
  outgoing amplitude at the horizon) carried to `Lambda > 0` with **the far start
  placed at a finite `R_far` deep inside the static patch, not at `r_c`**:
  `R_far = min(60, 0.5 r_c)`. The outgoing local solution at `R_far` is
  `psi = 1`, `psi_w = y`, with `y = i omega + sum_{n=1..N} s_n(r)/(i omega)^n` the
  Riccati/WKB log-derivative, the `s_n` derived **symbolically** from
  `s_1 = V/2`, `s_{k+1} = -(s_k' + sum_{j=1}^{k-1} s_j s_{k-j})/2`, `' = f d/dr`
  (they are `omega`-independent). Integration in `r` from `R_far` inward to
  `r_h + delta` (`delta = 1e-10`), two-term Frobenius projection at the horizon end
  onto the exponents `a = +-i omega/f'(r_h)`; residual = coefficient of the
  outgoing branch. Newton in the complex plane, continuation upward in `Lambda`
  from the anchor. **The truncation error of this instrument is
  `O(e^{-2|Im omega|(r_c - R_far)})` by construction** (the true QNM is not purely
  outgoing at `R_far` only by that exponentially small amount) — this is the
  quantity the `R_far` convergence witness (K7) measures, and it is the reason the
  QW8 projection floor at `r_c` does not appear.
  Frozen instrument parameters: `R_far = min(60, 0.5 r_c)`, `N = 12`, `delta = 1e-10`,
  `rtol = 1e-13`, `atol = 1e-30`.
- **S2 — Chebyshev spectral collocation (SdS, independent).** On `[r_h, R_far]`,
  `x` mapped to `[-1,1]`, ansatz `psi = (r - r_h)^a Phi(x)` with
  `a = -i omega/f'(r_h)`; `N_spec + 1` Chebyshev coefficients, `N_spec` interior
  collocation rows of the ODE plus one Robin row at `R_far` imposing the same
  outgoing log-derivative (`a/(r-r_h) + (2/(R-r_h)) Phi_x/Phi`). Eigenvalue
  condition: smallest singular value of the row-equilibrated collocation matrix.
  Frozen: `N_spec = 80` with the ladder `N_spec = 40, 60, 80, 120` as its
  convergence witness. S2 never reads S1's numbers: its guess comes from the
  anchor plus a coarse `Lambda` scan on its own.
- **Fits.** Primary window `Lambda M^2 in {1e-6, 3e-6, 1e-5, 3e-5, 1e-4}` (all with
  `r_c >= 173`, so `R_far = 60 <= 0.35 r_c`), quadratic in `Lambda` with free
  intercept and free quadratic term: `c1` = linear coefficient / `omega_0`.
  Secondary windows: `{3e-5, 1e-4}` and `{1e-6, 3e-6}` (the two "largest-`Lambda`"
  and "small-`Lambda`" fits of C4), plus per-point difference quotients
  `(omega(Lambda)-omega(0))/Lambda` and a linear two-point fit. Large-`Lambda`
  stress points `Lambda M^2 in {3e-4, 1e-3}` are printed and used only as the
  **negative control** T7 (their truncation floor is `O(1e-3)` and they must fail
  C4).
- **Numerical identity of `omega`.** `M omega` is dimensionless; `Lambda M^2` is
  the only parameter. No a0, no footing enters.

**3.6 Inputs (read, never rewritten).** `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py`
and `bhs1_numbers.json` (pin `5d86eb3910`), `QW5_B7_LAMBDA/QW5B7L_Lambda.lean`
(pin `17265a3dda`), `QW5_B7_LAMBDA/REPORT.md` (pin `51ff441cfd`),
`QW8_QNM_SOLVER/FROZEN_CRITERIA.md` + `REPORT.md` + `scripts/qw8qnm_core.py` +
`QW8_QNM_SOLVER_results.json` (pins `03b96eee97`, `25d8306163`, `86ff683ce4`),
`QW8_STRONG_LAB/FROZEN_CRITERIA.md` + `REPORT.md` (pins `953892737d`,
`1e69d0ea1d`), `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (pin `393f0a9049`),
`qwen_4_push/AGENTS_2026_12_12/WAVE5.md` (pin `6dfecff195`).
Exact pins are printed in `SOURCES.md`.

## 4 · Frozen controls (each must PASS or reproduce before a word is written)

| id | control | requirement |
|---|---|---|
| K1 | Leaver recurrence correctness | the symbolically derived 3-term recurrence residual `<= 1e-12` relative at `n = 0,1,2,3,17,50` for the converged `omega`; the CF depth ladder converges (C2) |
| K2 | horizon local solutions | two-term Frobenius residual at `r_h + 1e-10` `<= 1e-8` relative; the projection exponents satisfy `a_in + a_out = 1 - 2 f'(r_h)^{-1}... ` printed |
| K3 | `Lambda r_g^2` provenance | M87* value reproduced from `Lambda = 3 Omega_L H0^2/c^2` and `r_g` to `<= 1e-10` relative, and from the committed JSON to `<= 1e-10` |
| K4 | eikonal algebra (C5) | `r f' - 2 f = 0 -> r = 3M` identically; `b_c = 3 sqrt3 M/sqrt(1-9 Lambda M^2)`; `dOmega/Omega = -4.5 Lambda M^2 + O((Lambda M^2)^2)`; sympy residual 0 |
| K5 | horizons and surface gravities | `r_h, r_c` satisfy `f = 0` to `<= 1e-14`, `2 < r_h < 3 < r_c < 3/sqrt(Lambda)`, and `kappa_i = |3M - r_i|/r_i^2` to `<= 1e-12` |
| K6 | footing provenance (diagnostic) | `Z a0/c` reproduces `55.7712` (can) / `67.4000` (alt) km/s/Mpc to `1e-4`; pooled guard rejects the mean `61.5856`; no lane number uses `a0` |
| K7 | **truncation-floor witness** | the `R_far` scan at `Lambda = 1e-5` and `1e-4` must satisfy `|omega(R) - omega(R+10)|/|omega| <= 1e-8` for `R, R+10 >= 50`, and the differences must shrink with the predicted factor `exp(-2|Im omega| * 10) = 0.168` (printed side by side, ratio within a factor 3) |
| K8 | SdS instrument reduces to Schwarzschild | at `Lambda M^2 = 1e-9` the S1 instrument reproduces the anchor to `<= 1e-9` relative (the `r_c = 5.5e4` limit) |

## 5 · Frozen twins (each must FAIL on content)

| id | mutation | must be caught by |
|---|---|---|
| T1 | axial potential mutated to `V = f l(l+1)/r^2` (drop `-6M/r^3`) | C1 fails: the anchor is not reproduced (the `Lambda = 0` L1/S1 instrument returns the vector value `0.4576 - 0.0950 i`) |
| T2 | horizon boundary condition flipped (outgoing at `r_h`) | C1 fails: no anchor root from the transcribed start |
| T3 | a claim that `c1(ell=2) = -4.5` (the eikonal value) | rejected: the measured `c1` differs by more than the C4 5 % band; the eikonal is an `l -> infinity` statement (C5 covers only that limit) |
| T4 | footings pooled (`a0` averaged) | the footing guard rejects the pooled `61.5856 km/s/Mpc`; no lane number may use it |
| T5 | an SdS coefficient quoted from an instrument that fails C3 | rejected by rule §6.2: the QW8-style `r_c`-projection instrument is run as the negative twin and its intercept must miss by `> 1e-2` (reproducing QW8's `2.02e-1` failure class) |
| T6 | `R_far` outside the static patch (`R_far > r_c`) | the instrument's guard refuses (no number), and the frozen rule `R_far = min(60, 0.5 r_c)` is re-asserted |
| T7 | the coefficient fitted on the large-`Lambda` ladder only (`3e-4, 1e-3`) | C4 stability fails (> 50 % from the primary window): the truncated-`R_far` floor contaminates them, and they may not be used for `c1` |

A twin that PASSES means these criteria were wrong: the affected sub-line is
**OPEN** and `DEPARTURES.md` says which rule was wrong.

## 6 · Failure rules and the headline word

1. A control that FAILS makes the affected sub-line **OPEN**; its numbers are
   printed.
2. A sub-line whose instrument does not pass its own gate (C1/C1b for any
   Schwarzschild number; C3 for any SdS number) is **NOT EVALUATED**, and no
   number from that instrument enters `REPORT.md`.
3. **Headline word.** `COEFFICIENT` iff C1, C1b, C2, C3, C4 and C7 pass and both
   independent instruments deliver `c1`; `FAIL` iff C1 or C6 fails; **`OPEN`**
   otherwise — the word then names the exact missing step and the lane reports the
   coefficient as NOT COMPUTED with a quantified bound instead of a fabricated
   number.
4. The lane writes **no gate word for the record**. It prints, separately, whether
   the frozen tier-(b) criterion of `QW8_STRONG_LAB` (`|d omega/omega| <= 1e-6` on
   every reported hole) is met by the **computed** coefficient as a bound; the
   parent decides the tier word.
5. No number is hand-typed into a result: the JSON is written by the scripts and
   the report reads it.
6. Nothing enters `REPORT.md` without a rerunnable script and a captured `.out`.
   Every printed number carries its source file and the exact hypothesis set.
7. The lane adopts nothing, edits no file outside its own folder, deletes nothing.

## 7 · Named OPEN steps of this lane (frozen before the run)

- **OPEN (SdS axial potential).** A derivation of the `-Lambda f` term from the
  linearized Einstein equations at the record's own `f`.
- **OPEN (polar sector).** The even-parity (Zerilli-type) SdS potential and its
  coefficient; isospectrality is broken by `Lambda`, so the polar coefficient is a
  different number.
- **OPEN (literal 3-term Leaver continued fraction in SdS).** SdS has three regular
  singular points (`0, r_h, r_c`) plus an irregular one at infinity; the frozen
  Leaver variable `x = (r-r_h)/(r-r_c)` puts `r = infinity` at `|x| = 1` and `r = 0`
  inside the unit disk, so a power series in `x` cannot converge on
  `[r_h, r_c]`. This lane therefore delivers the literal continued fraction where
  it is exact (`Lambda = 0`, instrument L1) and the **equivalent convergent method**
  with the truncation theorem and the exponential-floor witness (S1/S2) for
  `Lambda > 0`. A continued fraction in a variable that covers the whole static
  patch is a named next step.
- **OPEN (non-perturbative `Lambda M^2 >= 1e-2`).** The `O(Lambda)` coefficient is
  the record's need (`Lambda M^2 ~ 1e-26`); the ladder's large-`Lambda` points are
  stress tests only.
- **NOT IN SCOPE:** Kerr, the scalar-sector QNM (BHS1 5c OPEN), any gate word, any
  adoption, any fitted constant.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
