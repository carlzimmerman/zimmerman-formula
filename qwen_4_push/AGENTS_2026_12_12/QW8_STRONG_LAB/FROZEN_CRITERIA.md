# QW8_STRONG_LAB — FROZEN CRITERIA

Pillar 28 of `qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md`
(`QW8_STRONG_FIELD_AND_LAB`). Lane folder
`qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/`. This file is committed ALONE, first,
before any script, number, capture or result exists in the folder.

Information only: adopts nothing, changes no gate word, writes no gate word for the record.
`kappa = 1/2`, the share `5.41` and `L*` are FITTED. Footings are never pooled: canonical
`a0 = 9.360324825027975e-11 m/s^2`, alt `a0 = 1.1312035414413022e-10 m/s^2`. No network.
Every number must come from a rerunnable script reading a committed record file (pin printed)
or from the script's own computation. External observational anchors are transcribed from the
record; where the record itself flags an anchor PROVISIONAL ("stated from memory, no network"),
this lane carries the same flag and says so in REPORT.md.

## 1 · The frozen question — three tiers

**(a) Binary-pulsar scalar dipole radiation.** From the action's structure — the clock's exact
shift symmetry `theta -> theta + c` and minimal coupling of matter — compute the scalar dipole
radiation ratio `R_dip = Pdot_b^dip / Pdot_b^GR` for PSR B1913+16 and PSR J0737-3039A/B, and the
strong-field SEP/Nordtvedt violation `Delta_SEP`, then compare to the record-transcribed
observational precisions. Question: is `R_dip` below `1e-5` of the observational bound?

**(b) Strong field.** Reuse the certified BHS1 / B7_LAMBDA numbers — the Lean-certified shadow
`b_c = 3 sqrt(3) M` (`BHS1.shadow_b`, `BHS1.shadow_b2`), the Lean-certified SdS static form and
its two positive roots (`QW5B7L.exists_two_roots`) — compute the exact `Lambda` correction to the
shadow and the `ell = 2, m = 2, n = 0` QNM frequency, and compare both to the EHT shadow precision
(M87*, Sgr A*) and the LIGO ringdown precision. No fresh fit; no new metric; no new parameter.

**(c) Laboratory fifth force at 0.5535 mm.** Compute `alpha_lab` at `lambda = 0.5535 mm`
(the ARGON 03 native scale, `m_native = 2.240116040689346 meV`) inside Earth's field
`g = 9.8 m/s^2 = 1.0470e11 a0` (canonical) / `8.6639e10 a0` (alt), compare to the sub-mm
Eot-Wash torsion-balance and Casimir bounds, and print the kill / discovery window.

## 2 · Frozen PASS / FAIL / OPEN lines

Each tier gets exactly one word: **PASS**, **FAIL** or **OPEN**. A tier is PASS only if every
sub-line below passes; FAIL if any sub-line crosses its FAIL line; OPEN otherwise (including
NOT EVALUATED sub-lines).

### Tier (a)

| sub-line | PASS iff | FAIL iff | OPEN iff |
|---|---|---|---|
| dipole ratio, J0737-3039A/B | `R_dip <= 1e-5 * 6.3e-5 = 6.3e-10` | `R_dip > 6.3e-5` | between |
| dipole ratio, B1913+16 | `R_dip <= 1e-5 * 1.6e-3 = 1.6e-8` | `R_dip > 1.6e-3` | between |
| SEP / Nordtvedt | `|Delta_SEP| <= 1e-5 * 3e-4 = 3e-9` | `|Delta_SEP| > 3e-4` | between |

`6.3e-5` is the record-transcribed fractional `Pdot_b` precision of J0737-3039A/B
(`Pbdot_obs/Pbdot_GR = 0.999963(63)`, Kramer et al. 2021, transcribed in
`covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous_results.json`); `1.6e-3` is the
B1913+16 transcription (Weisberg & Huang 2016). `3e-4` is the record's LLR Nordtvedt gate
(`fable_independent_2026/L135_ppn_solar_system_gate_pincer.py`, `GATE_ETA`). Both footings are
reported separately; the theory-side `R_dip` is footing-free at the structural level and its
screening bound is reported on each footing.

### Tier (b)

| sub-line | PASS iff | FAIL iff | OPEN iff |
|---|---|---|---|
| shadow, M87* | `|db/b| <= 1e-5 * 0.17 = 1.7e-6` | `|db/b| > 0.17` | between |
| shadow, Sgr A* | `|db/b| <= 1e-5 * 0.09 = 9e-7` | `|db/b| > 0.09` | between |
| QNM, ell=2,m=2,n=0 | `|domega/omega| <= 1e-5 * 0.10 = 1.0e-6` | `|domega/omega| > 0.10` | between |

`0.17` and `0.09` are the record's EHT 1-sigma shadow-deviation widths (BHS1 `bhs1_numbers.json`,
cited there to EHT 2019 Paper VI / Psaltis et al. 2020 and EHT 2022 Paper VI; PROVISIONAL in the
record's own flag). `0.10` is the PROVISIONAL LIGO ringdown frequency precision used here
(stated from memory, no network) — the tier word must be re-evaluated if the true precision is
tighter than `1e-6`, and the report prints the ratio to whatever precision is used.

### Tier (c)

| sub-line | PASS iff | FAIL iff | OPEN iff |
|---|---|---|---|
| `alpha_lab(0.5535 mm)` vs Eot-Wash | `alpha_lab <= 1e-5 * alpha_EW` | `alpha_lab > alpha_EW` | between |
| `alpha_lab(0.5535 mm)` vs Casimir | `alpha_lab <= 1e-5 * alpha_Cas` | `alpha_lab > alpha_Cas` | between |

`alpha_EW`, `alpha_Cas` are PROVISIONAL (stated from memory, no network): `alpha_EW = 1e-2`,
`alpha_Cas = 1e-3` at `lambda ~ 0.55 mm`. **Robustness clause (frozen):** because the external
anchor is uncertain by orders, both sub-lines are also evaluated over the frozen band
`alpha_bound in [1e-4, 1]`; the tier word is the worst case over that band. With the framework's
`alpha_lab ~ 5e-12`, the PASS line `alpha_lab <= 1e-5 * alpha_bound` holds for every
`alpha_bound >= 5e-7`, i.e. across the whole band and beyond; the report prints that threshold.

## 3 · Frozen definitions, inputs and methods (no post-hoc latitude)

**3.1 Dipole ratio.** `R_dip` is derived from the scalar sector's stress tensor with one stated
normalisation: `L_theta = -(1/8 pi G)(d theta)^2`, static field `theta = G q/r`, fractional
scalar charge `alpha_i` defined by `F_scalar/F_Newton = alpha_i alpha_j` (so `q_i = alpha_i M_i`).
The coefficient of `R_dip = C * (alpha_A - alpha_B)^2 * (c/v)^2` is **computed symbolically and
printed**; it is not frozen here. The PASS/FAIL lines above do not depend on `C` because the
theory-side charge difference is structurally zero; the coefficient only fixes what `Delta_alpha`
the observations would bound, and that is reported as a derived number.

**3.2 Structural zero.** Shift symmetry (`theta` appears only through derivatives) plus minimal
coupling (`S_m[psi, g]`, `dS_m/d theta = 0`) gives zero monopole scalar charge for a baryonic
body. The only residual channel is the record's `F(Q)Theta` clock-metric mixing (L88 M4c). Its
static effect is the record's own MOND kernel, so the fractional charge is bounded by that
kernel's fractional force at the body's internal acceleration `g_int = G M/R^2`:
form-B reading `alpha_int <= sqrt(1 + a0/g_int) - 1`; exponential-kernel reading
`alpha_int <= e^{-g_int/a0}/(1 - e^{-g_int/a0})`. Neutron-star inputs are frozen:
`M = 1.4 Msun`, `R = 12 km` (both stated, not fitted); `g_int` is printed.

**3.3 `alpha_lab`.** Two readings, both computed on both footings, `g = 9.8 m/s^2`:
(i) form B `g_obs^2 - g_bar^2 = a0 g_bar` (THEORY.md; the record's law):
`alpha_lab = sqrt(1 + a0/g) - 1`;
(ii) exponential kernel `mu(y) = 1 - e^{-y}` (L89's static equation, `y = g/a0`):
`alpha_lab = e^{-y}/(1 - e^{-y})`.
The framework's extra acceleration in form B is `a0/2` — a **constant offset**, not a
`1/r^2` Yukawa; a constant offset has no `lambda = 0.5535 mm` structure. Frozen projection rule:
`alpha_lambda = 0` when the force has no `lambda`-scale structure, and the **conservative ceiling**
`alpha_lambda <= alpha_lab` is reported beside it. The PASS line is evaluated on the ceiling.

**3.4 Shadow.** Certified `b_c = 3 sqrt(3) M` at `Lambda = 0` (Lean `BHS1.shadow_b`). The SdS
photon sphere is derived exactly: `r f'(r) - 2 f(r) = 0` gives `r = 3M` identically (the
`Lambda` terms cancel), hence `b_c(Lambda) = 3 sqrt(3) M / sqrt(1 - 9 Lambda M^2)` and
`db/b = (1 - 9 Lambda M^2)^{-1/2} - 1`. `Lambda r_g^2` is read from `bhs1_numbers.json`
(`SdS: Lambda r_g^2 (M87*) = 1.0045373880144221e-26`) and scaled by `(M/M87*)^2` to Sgr A*
and to a `30 Msun` LIGO remnant.

**3.5 QNM.** `ell = 2, m = 2, n = 0` Regge-Wheeler. Schwarzschild: Chebyshev collocation in
`u = 1/r` with the boundary behaviour factored out (`e^{i omega/u} (1 - u/u_h)^{-2 i M omega}`),
root of the smallest singular value of the collocation matrix. SdS: the same construction on
`u in [u_c, u_h]` with both horizon factors; scan at `Lambda M^2 in {0.005, 0.01, 0.02, 0.04}`;
fit `domega/omega = c1 (Lambda M^2) + c2 (Lambda M^2)^2`; the `Lambda -> 0` intercept must agree
with the Schwarzschild value. If the intercept misses by more than `1e-3` relative, tier (b) is
OPEN on methodology and the report says so.

**3.6 Inputs (read, never rewritten).** `closure_2026_12_10/BHS1_black_hole_solution/`
(`RESULT.md`, `bhs1_numbers.json`, `bhs1_axioms.out`), `fable_independent_2026/lean_2026/BHS1/Horizons.lean`,
`qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/REPORT.md`,
`argon_push/ARGON03_haloscope_audit_2026-10-15/haloscope_audit_results.json`,
`qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md` and `minterm.out`,
`qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths_tables.out` (G3 line),
`covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous_results.json` (K7),
`fable_independent_2026/L88_GW_POLARIZATION.md`,
`qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md`.
Exact pins are printed in `SOURCES.md`.

## 4 · Frozen controls (each must PASS or reproduce)

| id | control | requirement |
|---|---|---|
| C1 | shadow algebra | `(3M)^3/(3M-2M) = 27 M^2` and `sqrt(27 M^2) = 3 sqrt(3) M` recomputed numerically at 3 masses, `<= 1e-15` relative |
| C2 | `Lambda r_g^2` provenance | M87* value reproduced from the JSON and from `Lambda`, `r_g` to `1e-3` relative |
| C3 | QNM solver | reproduces `M omega = 0.373672 - 0.088962 i` (`ell=2`, Schwarzschild) to `<= 1e-4` relative |
| C4 | SdS intercept | the `Lambda -> 0` intercept of the SdS scan agrees with C3 to `<= 1e-3` relative |
| C5 | form-B inversion | `g_obs^2 - g_bar^2 = a0 g_bar` to `<= 1e-15` relative at 5 `g` values, both footings |
| C6 | ARGON native scale | `m_native = (rho_DE hbar^3/c^3)^{1/4}`, `rho_DE = 4 a0^2/(G c^2)` reproduces 2.2401 meV / 0.55347 mm / 541.66 GHz from the committed JSON to `1e-3` |
| C7 | pulsar Kepler inputs | `a` and `v/c` for both pulsars reproduced from the record's transcribed `Pb`, `M` to `1e-6` relative |

## 5 · Frozen twins (each must FAIL on content)

| id | mutation | must be caught by |
|---|---|---|
| T1 | non-minimal coupling `Delta_alpha = 1e-3` | `R_dip` exceeds `6.3e-5` -> tier (a) word FAIL |
| T2 | shadow shifted by 1% (`db/b = 1e-2`) | exceeds the EHT 1-sigma -> tier (b) word FAIL |
| T3 | QNM shifted by 20% (`domega/omega = 0.2`) | exceeds `0.10` -> tier (b) word FAIL |
| T4 | `alpha_lab` evaluated at `g = a0` (deep MOND) | `alpha = 0.618` exceeds both anchors -> tier (c) word FAIL |
| T5 | footings pooled (mean `a0`) | the footing guard rejects the pooled value |
| T6 | SEP with `beta - 1 = 1e-2` | `|Delta_SEP| ~ 4e-2 > 3e-4` -> tier (a) word FAIL |

## 6 · Failure rules

1. A twin that PASSES means these criteria were wrong: the affected tier is **OPEN** and
   `DEPARTURES.md` says which rule was wrong.
2. A control that FAILS makes the affected tier **OPEN**; the control's numbers are printed.
3. A sub-line whose input cannot be reproduced from a committed file is **NOT EVALUATED**, and
   the tier cannot be PASS.
4. Nothing enters `REPORT.md` without a rerunnable script and a captured `.out`. Every printed
   number carries its source file and the exact hypothesis set it depends on.
5. No number is hand-typed into a result: the JSON is written by the scripts and the report
   reads it.
6. The lane writes no gate word for the record, adopts nothing, and does not edit any file
   outside its own folder.

## 7 · Words

Per tier: **PASS**, **FAIL**, **OPEN**. For derivations: **PROVED (scope)**,
**PROVED MODULO `<named step>`**. For anything with no experimental sensitivity:
**NOT EVALUATED**. A negative result is a deliverable.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
