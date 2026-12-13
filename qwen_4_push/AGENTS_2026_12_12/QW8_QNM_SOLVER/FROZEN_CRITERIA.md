# QW8_QNM_SOLVER · FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_QNM_SOLVER`, pillar 28b of
`qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md` (`QW8_STRONG_FIELD_AND_LAB`,
the `ell = 2, m = 2, n = 0` QNM sub-line that `QW8_STRONG_LAB` left **OPEN**).
This file is the frozen question. It is committed ALONE, pathspec-only, through a
private `GIT_INDEX_FILE`, before the lane contains any script, number, capture or
result. No threshold, target, potential, word or acceptance rule below may move
after this commit; every deviation is a `DEPARTURES.md` entry.

**Information only. This lane adopts nothing, writes no gate word for the record
and changes no gate word.** `kappa = 1/2`, the share `5.41` and `L*` are FITTED,
never derived. Footings are never pooled: canonical `a0 = 9.360324825027975e-11
m/s^2`, alt `a0 = 1.1312035414413022e-10 m/s^2`, reported separately, never
averaged, never mixed. **No network. No fabricated number: every number is
printed by a rerunnable script from a committed input, and an honest NEGATIVE
(or an honest OPEN) is a deliverable.**

## 1 · The frozen question

Build a quasinormal-mode (QNM) eigenvalue solver for the record's static
spherical vacuum form

    f(r) = 1 - 2M/r - Lambda r^2/3        (Lean: QW5B7L.fL_eq_record, pin 17265a3dda)

and answer, in this order:

1. **Anchor gate (must pass FIRST).** The solver must reproduce the transcribed
   Schwarzschild `ell = 2, m = 2, n = 0` gravitational QNM

       M omega = 0.373672 - 0.088962 i

   **to the precision stated in §2 (C1).** No SdS number may be quoted anywhere
   in the lane unless C1 passes. A solver that fails C1 delivers **OPEN** and no
   SdS number.

2. **Lambda -> 0 limit gate.** The SdS branch of the solver, run at a sequence of
   `Lambda M^2 -> 0`, must extrapolate to the C1 value (§2, C3). A SdS solver that
   does not pass its own Lambda -> 0 limit delivers **OPEN (Lambda -> 0 limit)** —
   never a coefficient.

3. **The `ell = 2` coefficient.** If and only if both gates pass, deliver the
   coefficient `c1` in

       omega(Lambda) = omega(0) * (1 + c1 * Lambda M^2 + O((Lambda M^2)^2)),

   computed for **both** the axial (odd-parity, Regge-Wheeler) and the polar
   (even-parity) gravitational sectors if the instrument reaches both; otherwise
   the axial one, with the polar one named OPEN.

4. **Grade vs LIGO/EHT.** For the record's `Lambda` at M87*, Sgr A* and a
   `30 Msun` remnant, print `|domega/omega|` and its ratio to the LIGO ringdown
   frequency precision, and the word PASS / FAIL / OPEN (§2, §5).

## 2 · Frozen PASS / FAIL / OPEN lines

| id | line | PASS iff | FAIL iff | OPEN otherwise |
|---|---|---|---|---|
| **C1** | anchor: solver reproduces `M omega = 0.373672 - 0.088962 i` | `max(|dRe|, |dIm|) / |omega_anchor| <= 1e-5` | `> 1e-3` | between |
| **C1b** | C1 stability under instrument parameters | the C1 value is stable to `<= 1e-5` relative across the frozen parameter set `(rstart, K) = (60, 20), (80, 30), (100, 30)` | `> 1e-3` | between |
| **C2** | independent-mode diagnostics (same instrument, other modes) | each PROVISIONAL target reproduced to `<= 1e-4` relative | — | diagnostic only, never a gate |
| **C3** | SdS `Lambda -> 0` intercept | `|omega_intercept - omega_C1| / |omega_C1| <= 1e-4` | `> 1e-2` | between |
| **C4** | coefficient extraction | `c1` stable to `<= 5 %` between the two largest-`Lambda` fits and the small-`Lambda` fits | `> 50 %` | between |
| **C5** | eikonal algebra | `dOmega_c/Omega_c = -4.5 Lambda M^2` reproduced exactly at `r_ph = 3M` (symbolic residual 0) | non-zero residual | — |
| **C6** | observation grade | `|domega/omega| <= 1e-5 * LIGO_precision` on EVERY reported hole | `> LIGO_precision` | between |

`LIGO_precision = 0.10` (fractional ringdown frequency precision) is the
**PROVISIONAL** transcription used by `QW8_STRONG_LAB` (stated from memory, no
network; that lane's FROZEN_CRITERIA §2 tier (b), pin `953892737d`). The grade is
printed both against `0.10` and against any tighter precision `p` supplied as a
parameter, so the word does not depend on the remembered value.

**The frozen words, exactly one per sub-line:** `PASS`, `FAIL`, `OPEN`. Lane
words additionally allowed: `PROVED (scope)`, `PROVED MODULO <named step>`,
`NOT EVALUATED`, `STATEMENT FALSE`. The lane's headline word is fixed by §6.

## 3 · Frozen definitions, inputs and methods (no post-hoc latitude)

**3.1 Regge-Wheeler equation.** `psi'' + (f'/f) psi' + (omega^2 - V)/f^2 psi = 0`
with `V = f[l(l+1)/r^2 - 6M/r^3]` for the axial (odd-parity) gravitational
sector, and `V_scalar = f l(l+1)/r^2` for the massless-scalar diagnostics. Units
`G = c = 1`, `M = 1` (so the horizon is `r = 2` at `Lambda = 0`). For
Schwarzschild the frequency is independent of `m` (spherical symmetry), so
`ell = 2, m = 2, n = 0` is the `l = 2` fundamental; the anchor is transcribed for
that multipole.

**3.2 The SdS axial potential is an ASSUMPTION of this lane, frozen here.**
`V = f[l(l+1)/r^2 - 6M/r^3]` — the form used throughout the SdS QNM literature
(`Lambda` enters only through `f`). The alternative "mass-function" form
`V = f[l(l+1)/r^2 - 6m(r)/r^3]` with `f = 1-2m(r)/r` differs by `-Lambda f`; it
is **NOT** used as the primary because in the `M -> 0` (pure de Sitter) limit it
adds a tachyonic `-Lambda` to the massless graviton's potential, while the frozen
form reduces to `V = f l(l+1)/r^2`. The difference is quantified as a sensitivity
in `DEPARTURES.md`; **no derivation of the SdS axial potential from the
linearized field equations is delivered by this lane and none is claimed**
(named OPEN, §7). A Lean/sympy derivation of the `-Lambda f` term is the named
missing step.

**3.3 Anchor source.** `M omega = 0.373672 - 0.088962 i` is the Berti-Cardoso-Will
(2009) `ell = 2, n = 0` Schwarzschild tabulation, transcribed in the record by
`QW8_STRONG_LAB/FROZEN_CRITERIA.md` control C3 (pin `953892737d`) and
`QW8_STRONG_LAB/REPORT.md` §3.3 (pin `1e69d0ea1d`). **No committed record file
contains an independent computation of it** — providing one is this lane's job.
The transcription is flagged PROVISIONAL (from memory, no network); it is the
frozen target regardless, and the diagnostic targets of C2 are flagged the same
way.

**3.4 The record's Lambda.** `Lambda = 3 Omega_L H0^2 / c^2` with
`H0 = 67.40 km/s/Mpc`, `Omega_L = 0.6847`, exactly as
`closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` lines 33-36 (pin
`5d86eb3910`), which prints `Lambda r_g^2(M87*) = 1.0045373880144221e-26`.
`Lambda` is therefore **footing-independent** (it is fixed by `H0` and
`Omega_L`, not by `a0`); the lane uses `Lambda M^2 = Lambda r_g^2` (the geometric
mass is `M = GM/c^2 = r_g`). Values: M87* `1.0045373880144221e-26`, Sgr A*
`3.804186e-33`, `30 Msun` `2.139791e-43` (computed from the record's `Lambda` and
the masses, not transcribed). A **diagnostic** (never a result) prints the
record's registered footing identification `H_Lambda = Z a0 / c`: canonical
`55.77 km/s/Mpc`, alt `67.40 km/s/Mpc`, against `H0 sqrt(Omega_L) = 55.77`.

**3.5 The solver methods frozen here.**

- **S1 (Schwarzschild, `Lambda = 0`).** Integrate `psi'' = -( (f'/f) psi' +
  (omega^2 - V) psi / f^2 )` INWARD in the tortoise variable
  `w = r + 2M ln((r-2M)/2M)` from `r = rstart` to `w0 = -60`, starting from the
  outgoing asymptotic solution
  `psi = exp(i omega w) * sum_{k<=K} c_k r^{-k}`; the coefficients `c_k` solve
  the ODE recursively (`c_0 = 1`, `c_1 = 3i/omega`, checked against the WKB
  phase below). The eigenvalue condition is the vanishing at the horizon of the
  outgoing amplitude
  `A = W(psi, e^{-i omega w}) / W(e^{i omega w}, e^{-i omega w})` (pure ingoing
  there; the two local solutions are exactly `exp(+-i omega w)` to `O(r-2)`).
  Newton in the complex plane. Inward integration is the conditioning choice:
  the outgoing admixture is AMPLIFIED toward the horizon, so its zero is
  resolvable, whereas outward integration buries it under the decaying branch
  (the failure mode of `QW8_STRONG_LAB/scripts/qw8_qnm_attempt.py`).
- **S2 (SdS, `Lambda > 0`).** Two constructions are attempted and reported:
  (a) one-ended shooting in `r` from the black-hole horizon (two-term Frobenius
  start) to `r_c(1-frac)` with a projection onto the two local cosmological-
  horizon branches `(r_c-r)^{+-b}`, `b = -i omega/f'(r_c)`; (b) two-ended
  Frobenius matching in the compactified variable `s = atanh(2x-1)`,
  `x = (r-r_h)/(r_c-r_h)`, with the prefactor `x^a (1-x)^b` factored out.
  **Both must pass C3 before any coefficient is quoted.**
- Grids, offsets, tolerances and the Newton scheme are printed by the scripts;
  the frozen acceptance values are those of §2 only.

**3.6 Inputs (read, never rewritten).**
`closure_2026_12_10/BHS1_black_hole_solution/bhs1_numbers.py` and
`bhs1_numbers.json` (pin `5d86eb3910`, `Lambda r_g^2`),
`qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/QW5B7_Lambda.lean` (pin
`17265a3dda`, the record's `f` and the two-root structure),
`qwen_4_push/AGENTS_2026_12_12/QW5_B7_LAMBDA/REPORT.md` (pin `51ff441cfd`,
`r_h`, `r_c`, `kappa_i = |3M - r_i|/r_i^2`),
`qwen_4_push/AGENTS_2026_12_12/QW8_STRONG_LAB/FROZEN_CRITERIA.md` +
`REPORT.md` + `scripts/qw8_qnm_attempt.py` (pins `953892737d`, `1e69d0ea1d`,
`9cedbe5fda`: the C3 target, the certified shadow, the failed attempt),
`qwen_4_push/AGENTS_2026_12_11/BRIEF.md` (pin `393f0a9049`, house rules),
`qwen_4_push/AGENTS_2026_12_12/WAVE5.md` (pin `6dfecff195`).
Exact pins are printed in `SOURCES.md`.

## 4 · Frozen controls (each must PASS or reproduce before a word is written)

| id | control | requirement |
|---|---|---|
| K1 | `c_1 = 3i/omega` of the outgoing series vs the WKB phase `-(1/2omega) int V dw` | symbolic/numeric agreement `<= 1e-10` relative |
| K2 | horizon local solutions at `Lambda = 0` | `exp(+-i omega w)` residual at `r = 2+1e-12` `<= 1e-10` |
| K3 | `Lambda r_g^2` provenance | M87* value reproduced from `Lambda = 3 Omega_L H0^2/c^2` and `r_g` to `<= 1e-10` relative |
| K4 | eikonal algebra (C5) | `r f' - 2f = 0 -> r = 3M` identically; `b_c = 3 sqrt3 M / sqrt(1-9 Lambda M^2)`; `dOmega/Omega = -4.5 Lambda M^2 + O((Lambda M^2)^2)`; sympy residual 0 |
| K5 | horizons and surface gravities | `r_h, r_c` reproduce the Lean-certified `2M < r_h < 3M < r_c < 3/sqrt(Lambda)` and `kappa_i = |3M-r_i|/r_i^2` to `<= 1e-12` |
| K6 | footing provenance (diagnostic) | `Z a0/c` reproduces `55.77` (can) / `67.40` (alt) km/s/Mpc to `1e-4`; nothing pooled |

## 5 · Frozen twins (each must FAIL on content)

| id | mutation | must be caught by |
|---|---|---|
| T1 | axial potential mutated to `V = f l(l+1)/r^2` (drop `-6M/r^3`) | C1 fails: the anchor is not reproduced |
| T2 | horizon boundary condition mutated to OUTGOING (`A` defined with the opposite sign) | C1 fails: the solver returns a non-anchor root or no root |
| T3 | a claim that the `ell = 2` coefficient equals the eikonal `-4.5` | rejected: `c1(ell=2) = -4.5` is not established by the eikonal algebra (C5 covers the `l -> infinity` limit only), so the claim fails the C4 criterion (no independent validation) |
| T4 | footings pooled (`a0` averaged) | the footing guard rejects the pooled value; no lane number may use it |
| T5 | an SdS coefficient quoted from a solver that fails C3 | rejected by rule §2 C3 / §6 rule 2 |

A twin that PASSES means these criteria were wrong: the affected sub-line is
**OPEN** and `DEPARTURES.md` says which rule was wrong.

## 6 · Failure rules and the headline word

1. A control that FAILS makes the affected sub-line **OPEN**; its numbers are
   printed.
2. A sub-line whose instrument does not pass its own gate (C1 for any
   Schwarzschild number; C3 for any SdS number) is **NOT EVALUATED**, and no
   number from that instrument enters `REPORT.md`.
3. **Headline word.** `PASS` iff C1, C1b and C6 pass and the coefficient is
   delivered with C3, C4 passing. `FAIL` iff C1 or C6 fails. **`OPEN`** iff C1
   passes but C3, C4 or the coefficient do not — the word then names the exact
   missing step, and the lane reports the coefficient as NOT COMPUTED with a
   quantified bound instead of a fabricated number.
4. No number is hand-typed into a result: the JSON is written by the scripts and
   the report reads it.
5. Nothing enters `REPORT.md` without a rerunnable script and a captured `.out`.
   Every printed number carries its source file and the exact hypothesis set.
6. The lane writes no gate word for the record, adopts nothing, edits no file
   outside its own folder, and deletes nothing.

## 7 · Named OPEN steps of this lane (frozen before the run)

- **OPEN (SdS axial potential).** A derivation of the `-Lambda f` term from the
  linearized Einstein equations with `Lambda`, at the record's own `f`.
- **OPEN (coefficient).** `c1` for `ell = 2` axial (and polar) — the number this
  lane is chartered to deliver.
- **OPEN (polar sector).** Even-parity (Zerilli-type) SdS potential and its
  coefficient; isospectrality is broken by `Lambda`, so the polar coefficient is
  a different number.
- **OPEN (Leaver continued fraction in SdS).** The projection/conditioning
  obstruction met by S2 (§3.5) is a numerical-method failure, not a physics one.
- **NOT IN SCOPE:** the scalar-sector QNM (BHS1 5c OPEN), any gate word, any
  adoption, any fitted constant.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
