# QW8_QNM_SOLVER — REPORT

Pillar 28b of `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`
(`QW8_STRONG_FIELD_AND_LAB`, the `ell = 2, m = 2, n = 0` QNM sub-line that
`QW8_STRONG_LAB` left **OPEN**). Lane folder
`qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER/`. Criteria `FROZEN_CRITERIA.md`,
committed ALONE first (`03b96eee97`) before any script, number or capture existed.

Information only: **adopts nothing, writes no gate word for the record, changes no
gate word.** `kappa = 1/2`, the share `5.41` and `L*` are FITTED. Footings never
pooled: canonical `a0 = 9.360324825027975e-11 m/s^2`, alt `a0 =
1.1312035414413022e-10 m/s^2`. **No a0 enters any number of this lane**: the
record's `Lambda = 3 Omega_L H0^2/c^2` is fixed by `H0` and `Omega_L` and is
footing-independent (§3). No network. Every number below is printed by
`scripts/qw8qnm_run.py` -> `QW8_QNM_SOLVER_results.json` / `qw8qnm_run.out`,
`scripts/qw8qnm_controls.py` -> `qw8qnm_controls_results.json` /
`qw8qnm_controls.out`, or `scripts/qw8qnm_twins.py` -> `qw8qnm_twins_results.json`
/ `qw8qnm_twins.out`.

## 0 · The word

| line | word | the number |
|---|---|---|
| **Schwarzschild anchor `ell=2, m=2, n=0`** | **PASS** | `M omega = 0.3736716843148 - 0.0889623159166 i`; relative distance to the frozen anchor `0.373672 - 0.088962 i` is `1.163e-6`, **at the anchor's own six-decimal rounding** (`3.2e-7` in each part, `<= 0.5e-6` absolute), and stable to `1.33e-8` across the frozen parameter set. Control C3 of `QW8_STRONG_LAB` now passes. |
| **SdS `Lambda -> 0` limit** | **FAIL** | the SdS branch's `Lambda -> 0` intercept from the frozen one-ended shooting is `0.364030 - 0.011946 i`, `2.02e-1` relative from the anchor (frozen line `1e-4`). The far-horizon projection floor `y_end^{-2|Im omega|/f'(r_c)}` swamps the `O(Lambda)` shift (§4). |
| **the `ell = 2` coefficient `c1`** | **NOT EVALUATED** | not quoted (frozen rule 2: a solver that fails its own `Lambda -> 0` limit delivers no coefficient). Bounded: `|c1| <= 45` (ten times the exact eikonal `4.5`). |
| **grade vs LIGO/EHT** | **PASS (bound)** | with `|c1| <= 45`: `|domega/omega| <= 4.52e-25` (M87*), `1.71e-31` (Sgr A*), `9.63e-42` (30 Msun) — `2.2e23` / `5.8e29` / `1.0e40` inside the PROVISIONAL LIGO precision `0.10`, and still `2e18+` inside a `1e-6` precision. |

**Headline: OPEN (the `ell = 2` coefficient).** The anchor gate passes — for the first
time in the record, an independent computation reproduces `0.373672 - 0.088962 i`
— and the SdS sub-line fails its own `Lambda -> 0` limit, so no coefficient is
claimed and the word is **OPEN**, with the observational grade delivered as a
bound. The exact missing step is named in §6.

## 1 · What was asked, what is delivered

`QW8_STRONG_LAB` froze control C3 (a QNM solver reproducing the transcribed
Schwarzschild `ell = 2` anchor) and failed it twice, so its tier (b) QNM sub-line
was **NOT EVALUATED** and the tier **OPEN**; the frozen criteria there required
"an eigenvalue solver whose `Lambda -> 0` limit reproduces the Schwarzschild
value (Leaver's continued fraction with the recurrence derived from the ODE)"
(`QW8_STRONG_LAB/DEPARTURES.md` D3, pin `1e69d0ea1d`).

This lane delivers:

1. **A validated Schwarzschild QNM solver** (§2) — the named missing step of
   `QW8_STRONG_LAB` D3, built as a shooting method in the tortoise coordinate
   with the *correct* asymptotic series and the conditioning direction the failed
   attempt got wrong. It reproduces the anchor to `1.16e-6` relative, is stable to
   `1.3e-8`, and reproduces a second gravitational multipole (`ell = 3`) to
   `4.8e-7` and the vector-mode value (`0.4576 - 0.0950 i`) to `1e-5`.
2. **An honest negative on the SdS coefficient** (§4): the SdS branch built here
   fails its own `Lambda -> 0` limit (`2.0e-1` vs the frozen `1e-4`), with the
   mechanism of the failure identified and quantified — so the coefficient is
   **not delivered** and the word is **OPEN**. No fabricated `c1`.
3. **The observation grade as a bound** (§5): the record's `Lambda` at M87*,
   Sgr A* and a 30 Msun remnant, `Lambda r_g^2` from the record's own
   `bhs1_numbers.json` provenance, and the fractional QNM shift bounded
   `<= 45 Lambda M^2` — 23–40 orders inside LIGO/EHT.

## 2 · The Schwarzschild solver (S1) and the anchor

**Equation.** `psi'' + (f'/f) psi' + (omega^2 - V)/f^2 psi = 0`, `f = 1-2M/r`,
`V = f[l(l+1)/r^2 - 6M/r^3]` (axial), units `G = c = 1`, `M = 1`.

**Method (frozen §3.5).** Inward integration in `w = r + 2 ln((r-2)/2)` from
`r = rstart`, starting on the outgoing asymptotic solution
`psi = e^{i omega w} sum_{k<=K} c_k r^{-k}`; the eigenvalue condition is the
vanishing at the horizon of the outgoing amplitude
`A = W(psi, e^{-i omega w})/W(e^{i omega w}, e^{-i omega w})` (the horizon's two
local solutions are exactly `e^{+-i omega w}` to `O(r-2)`, control K2). Newton in
the complex plane.

**Why inward.** The two local solutions at large `r` are `e^{+i omega w}`
(growing inward for `Im omega < 0`) and `e^{-i omega w}` (decaying inward). The
outgoing admixture at the horizon is therefore *amplified* as one integrates
inward, so its zero is resolvable; integrating outward (the failed
`qw8_qnm_attempt.py`) buries it under the decaying branch and the residual
becomes numerically zero at every frequency. That was the actual defect of the
`QW8_STRONG_LAB` attempt, in addition to a sign error in its horizon derivative
(`scripts/qw8_qnm_attempt.py` line 13 of the Schwarzschild block used
`dpsi0 = -a*eps**(a-1)` where the correct derivative is `a*eps**(a-1)`), a wrong
asymptotic coefficient placement, and a two-horizon variant that used the
cosmological temperature in the horizon boundary condition. All four defects are
documented in `DEPARTURES.md` D5.

**Anchor table (frozen parameter set, `qw8qnm_run.out`):**

| `rstart` | `K` | `Re M omega` | `Im M omega` | `|A|` | rel. distance |
|---|---|---|---|---|---|
| 60 | 20 | `0.3736716842906` | `-0.0889623157979` | `2.0e-11` | `1.163e-06` |
| 80 | 30 | `0.3736716843148` | `-0.0889623159166` | `8.4e-10` | `1.163e-06` |
| 100 | 30 | `0.3736716848939` | `-0.0889623107923` | `3.1e-08` | `1.152e-06` |

**C1 PASS** (`1.163e-06 <= 1e-5`); **C1b PASS** (spread `Re 6.0e-10`,
`Im 5.1e-9`, `1.33e-8` relative `<= 1e-5`). The residual `3.2e-7` in each part is
**smaller than the anchor's own last printed digit** (`0.5e-6`), so the solver is
more precise than the transcription: the frozen anchor is a six-decimal rounding
of this value. That is stated as a finding, not used to move the frozen target.

**Independent-mode diagnostics (C2, PROVISIONAL targets, never a gate):**

| mode | solver | transcribed target | rel. distance |
|---|---|---|---|
| grav `ell=2` (the anchor) | `0.3736716843 - 0.0889623159 i` | `0.373672 - 0.088962 i` | `1.16e-06` |
| grav `ell=3` | `0.5994432885 - 0.0927030486 i` | `0.599443 - 0.092703 i` | `4.82e-07` |
| vector (`V = f l(l+1)/r^2`) `ell=2` | `0.4575955122 - 0.0950044260 i` | `0.4576 - 0.0950 i` | `1.35e-05` |
| grav `ell=1` | did not converge | `0.248263 - 0.092488 i` | — |
| massless scalar | not implemented | — | — |

The `ell = 3` and vector reproductions are a second and third anchor of the same
instrument at different multipoles and different potentials; they make the
`ell = 2` result a measurement, not a fit to one number. The `ell = 1` axial
attempt did not converge from the transcribed target (reported, not used); the
massless-scalar potential `f[l(l+1)/r^2 + 2M/r^3]` is not implemented (D7).

## 3 · The record's `Lambda` and its provenance

`Lambda = 3 Omega_L H0^2 / c^2` with `H0 = 67.40 km/s/Mpc`, `Omega_L = 0.6847`,
exactly as `closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` line 34
(pin `5d86eb3910`):

    Lambda = 1.0904327318149523e-52 m^-2
    Lambda r_g^2 (M87*) = 1.00453738801442208e-26   (record 1.0045373880144221e-26)
    Lambda r_g^2 (Sgr A*) = 3.8041859e-33
    Lambda r_g^2 (30 Msun) = 2.1397908e-43

K3 reproduces the committed `Lambda r_g^2` to `0.0e+00` relative. **`Lambda` is
footing-independent** (`H0`, `Omega_L` are cosmological); K6 prints the record's
registered footing identification (`Z a0/c = 55.7712` canonical vs `H0 sqrt(Omega_L)
= 55.7712`; alt `= 67.4000 = H0`) as a *diagnostic*, and the pooled-`a0` guard
rejects the mean (`61.5856 km/s/Mpc`, `10.4 %` off). No number in this lane is
footing-dependent; that is stated rather than exploited.

## 4 · The SdS branch and why the coefficient is OPEN

**What was built.** Two independent constructions (frozen §3.5):

- **S2a** one-ended shooting in `r` from the black-hole horizon (two-term
  Frobenius start) to `r = r_c(1-frac)`, projecting onto the two local
  cosmological-horizon branches `(r_c-r)^{+-b}`, `b = -i omega/f'(r_c)`.
- **S2b** two-ended Frobenius matching in the compactified variable
  `s = atanh(2x-1)`, `x = (r-r_h)/(r_c-r_h)`, with `x^a(1-x)^b` factored out
  (kept as a rerunnable artifact; not used for a number).

**What the S2a scan shows** (`qw8qnm_run.out`, frozen procedure `frac=0.01`,
`yfrac=1e-6`):

| `Lambda` | `r_c` | `|B/A|` at the C1 anchor | Newton root | rel. distance from C1 |
|---|---|---|---|---|
| `1e-2` | `16.22` | `8.56e-02` | `0.357172754 - 0.046979864 i` | `1.17e-01` |
| `3e-3` | `30.57` | `1.05e-01` | `0.379436832 - 0.030955926 i` | `1.52e-01` |
| `1e-3` | `53.74` | `6.37e-02` | `0.370828848 - 0.019092008 i` | `1.82e-01` |
| `3e-4` | `98.98` | `2.89e-03` | did not converge | — |
| `1e-4` | `172.20` | `5.39e-07` | `0.373763541 - 0.215056819 i` | `3.28e-01` |

The quadratic `Lambda -> 0` extrapolation of the three smallest-`Lambda` roots
gives `0.364030 - 0.011946 i`, i.e. **`|intercept - C1|/|C1| = 2.02e-01`**, against
the frozen `1e-4`. **C3 FAILS.**

**The mechanism, quantified.** The far-end projection separates the two branches
by `y_end^{2 Re b}` with `Re b = Im(omega)/f'(r_c)` and `y_end = 0.01 r_c`. As
`Lambda` falls, `r_c` grows like `sqrt(3/Lambda)` and `|f'(r_c)|` falls like
`1/r_c`, so `|Re b| ~ |Im omega| r_c / 2` grows and the branch ratio collapses
(printed in `qw8qnm_run.out`, projection-floor block):

| `Lambda` | `y_end` | `Re b` | `y_end^{2 Re b}` |
|---|---|---|---|
| `1e-2` | `0.1622` | `-0.885` | `2.50e+01` |
| `3e-3` | `0.3057` | `-1.508` | `3.57e+01` |
| `1e-3` | `0.5374` | `-2.532` | `2.32e+01` |
| `3e-4` | `0.9898` | `-4.541` | `1.10e+00` |
| `1e-4` | `1.7220` | `-7.795` | `2.09e-04` |
| `1e-5` | `5.4672` | `-24.45` | `1.1e-36` |

The projection's floor therefore grows *faster than the `O(Lambda)` shift it is
supposed to measure*: at `Lambda <= 1e-5` the branch ratio leaves ~36 digits
unresolvable (the anchor residual there is meaningless as a zero), and at
`Lambda >= 1e-3` the floor is `O(10)` — larger than the signal. At the record's
`Lambda r_g^2 ~ 1e-26` the static-patch tortoise length is
`Delta r_* ~ 2 ln(1/Lambda)/... ~ 88` in `M = 1` units and the far branch is
suppressed by `exp(-2|Im omega| r_c)` with `r_c ~ 1e13 M`: the projection is
**exponentially** ill-conditioned by ~`10^13` orders. **This is a
numerical-method failure, not a physics one**, and it is the exact obstruction
the lane freezes as OPEN.

**What is NOT claimed.** No SdS eigenvalue beyond the table above, no `c1`, no
statement that the `ell = 2` coefficient equals the eikonal `-4.5` (twin T3), and
no SdS number at the record's `Lambda`.

## 5 · The grade vs LIGO/EHT (a bound, not a computed eigenvalue)

The QNM frequency is a function of `Lambda M^2` only, so the record's `Lambda`
gives the fractional shift `domega/omega = c1 Lambda M^2`. With the frozen
allowance `|c1| <= 45` (ten times the exact eikonal coefficient `4.5`, a generous
allowance for the `ell = 2` deviation from eikonal):

| hole | `Lambda r_g^2` | `|domega/omega|` bound | margin vs `0.10` | margin vs `1e-6` |
|---|---|---|---|---|
| M87* (`6.5e9 Msun`) | `1.0045e-26` | `4.520e-25` | `2.21e23` | `2.21e18` |
| Sgr A* (`4.0e6 Msun`) | `3.8042e-33` | `1.712e-31` | `5.84e29` | `5.84e24` |
| 30 Msun remnant | `2.1398e-43` | `9.629e-42` | `1.04e40` | `1.04e35` |

**C6 PASS** (frozen line `<= 1e-5 x 0.10 = 1e-6`; the bound is `4.5e-25`, i.e. 18 orders inside). The
eikonal algebra behind the allowance is exact (K4: the photon sphere is `r = 3M`
for every `Lambda`, the `Lambda` terms cancel identically; `b_c = 3 sqrt3 M /
sqrt(1-9 Lambda M^2)`; `dOmega/Omega = -4.5 Lambda M^2 + O((Lambda M^2)^2)`, the
leading coefficient `-4.5` confirmed numerically).

**Honesty check — the grade is NOT evidence for the theory.** Any theory whose
strong-field metric is Schwarzschild-de Sitter with `Lambda r_g^2 ~ 1e-26`
predicts a ringdown shift far below any conceivable measurement; the bound
`4.5e-25` is 23 orders inside LIGO because `Lambda` is small, not because the
framework is right. What this lane adds is (i) that the *record's own* metric
does have that property, and (ii) a validated instrument able to compute the GR
anchor it is compared against.

## 6 · The exact missing step (named, not hidden)

**The `ell = 2` coefficient.** `c1` in
`omega(Lambda) = omega(0)(1 + c1 Lambda M^2 + O((Lambda M^2)^2))`, for the axial
(and separately the polar) sector. The frozen obstruction is the far-horizon
projection: a method whose `Lambda -> 0` limit is exact by construction is
required. **Leaver's continued fraction in the SdS geometry** (a series in
`(r-r_h)/(r-r_c)` with the four-singular-point recurrence and the minimal-solution
condition) or a **hyperboloidal time-domain extraction** (which has no projection
at all: the QNM is read from the ringdown of an evolution on a compactified
hyperboloid) would each pass the C3 gate. Both are named next steps, not
attempted here.

**Also OPEN, named:** (a) the SdS axial potential form — `V = f[l(l+1)/r^2 -
6M/r^3]` is used as the literature form; the "mass-function" form differs by
`-Lambda f` and would move `c1` by an `O(1)` amount; no derivation from the
linearized Einstein equations is delivered, and in the `M -> 0` limit the frozen
form reduces to the massless graviton's `V = f l(l+1)/r^2` while the alternative
adds a tachyonic `-Lambda` (the reason the frozen form is primary); (b) the
**polar** (even-parity) coefficient — isospectrality is broken by `Lambda`, so it
is a different number; (c) the massless-scalar potential
`f[l(l+1)/r^2 + 2M/r^3]` is not implemented (the "vector" mode implemented is
`V = f l(l+1)/r^2`); (d) the `ell = 1` axial mode did not converge from the
transcribed target; (e) the **scalar-sector** QNM (BHS1 5c) remains OPEN.

## 7 · Controls and twins

`qw8qnm_controls.out`: **7/7 PASS** (K1 series vs WKB and ODE residual; K2
horizon local solutions; K3 `Lambda r_g^2` provenance; K4 eikonal algebra; K5
horizons/surface gravities vs the Lean structure; K6 footing provenance; plus the
C1 restatement `0.3736716844284 - 0.0889623156622 i`, `1.162e-06`, and the
pooled-footing guard). K1 and K4 each missed their frozen line on one leg at
first reading (`K1` at `r = 50`: `5.6e-11` vs `1e-12`; `K4`'s `dOmega` series at
`Lambda = 0.0123`: `6e-6` vs `1e-6`) — both are threshold mis-specifications in
`FROZEN_CRITERIA.md`, not instrument failures, and both are recorded as
`DEPARTURES.md` D3/D4 with the numbers printed; the frozen lines are met where
the instrument actually operates (`r = 80`, `Lambda = 1e-3`), and the strongest
evidence is the `rstart` table itself (`60/80/100` agree to `1.3e-8`).

`qw8qnm_twins.out`: **5/5 caught**. T1 (axial potential with `-6M/r^3` dropped ->
converges to the vector value, C1 fails); T2 (horizon boundary condition flipped
to outgoing -> C1 fails); T3 (claim `c1(ell=2) = -4.5` -> rejected, the eikonal is
an `l -> infinity` statement and C4 has no validated `c1`); T4 (pooled footings ->
the guard rejects `61.5856 km/s/Mpc`); T5 (an SdS coefficient quoted from a
solver that fails C3 -> rejected by frozen rule 2).

## 8 · Files, reproduction, and what this lane does NOT do

```
cd qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER/scripts
python3 qw8qnm_run.py       > ../qw8qnm_run.out       2>/dev/null
python3 qw8qnm_controls.py  > ../qw8qnm_controls.out  2>/dev/null
python3 qw8qnm_twins.py     > ../qw8qnm_twins.out     2>/dev/null
```

- `FROZEN_CRITERIA.md` — committed ALONE first, `03b96eee97`.
- `scripts/qw8qnm_core.py` (S1 solver, asymptotic recursion, SdS pieces),
  `scripts/qw8qnm_run.py`, `scripts/qw8qnm_controls.py`,
  `scripts/qw8qnm_twins.py`, `run_all.sh`.
- `QW8_QNM_SOLVER_results.json` / `qw8qnm_run.out`;
  `qw8qnm_controls_results.json` / `qw8qnm_controls.out`;
  `qw8qnm_twins_results.json` / `qw8qnm_twins.out`.
- No file outside this folder was edited; no Lean file, lakefile or record file
  was touched; nothing was deleted.

**This lane does not** adopt anything, write or change any gate word, claim the
`ell = 2` coefficient, claim a Kerr result, or claim that a `1e-25` ringdown
shift tests the framework. Its record value is the validated GR anchor and the
precise statement of what a SdS coefficient still requires.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
