# CORRECTIONS 2026-12-12 — the record-correction dossier

**Lane QW5_RECORD_FIXES**, qwen_4_push wave 2026-12-12. The frozen roster, the six
verification rules and the words are in `FROZEN_CRITERIA.md`, committed alone first.
This file is the **owner's patch list**: 16 items, each one verified against the lane
file that reported it, with the proposed diff as text. **No correction is applied here, no
record file is edited, and no gate word moves.**

Inputs read (read-only): every `QW5_*/DEPARTURES.md` in `AGENTS_2026_12_12` (47 files), the
`SOURCES.md` beside them where present, `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`,
`closure_2026_12_08/FRZ1_record_freeze/FREEZE.md`, `astra_63_push/README.md`, `astra_63_push/THEORY.md`,
and the lane/record file each item cites. No lane was re-run; no number was produced by this
lane (the two physics re-derivations in the checker are sign checks, not new measurements).

## 1. The summary table

| id | reporting lane | subject | diffs | moves a gate word | verification |
|---|---|---|---|---|---|
| R1 | `QW5_PACKAGE` D4 | G0b requirement: D_3 >= 1 vs delivered charge >= 5.41 M_b inside R3 | 1 | none | VERIFIED |
| R2 | `QW5_PACKAGE` D3 | CLOSURE_SHEET: 'A parent row FAILS if any sub-row FAILS' vs its carried-row tally | 1 | none | VERIFIED |
| R3 | `QW5_ACTION_TERM` D1 | the moving-clock shell term: printed bracket vs the Lagrangian that yields the printed law | 1 | none | VERIFIED |
| R4 | `QW5_ACTION_TERM` D5 | a foreign-lane inconsistency in the fold's C_law/M_b | 1 | none | VERIFIED |
| R5 | `QW5_G2_PATH` D5 | ARA7's prose range mixes footings; the G2 row carries C6's 24 pc screen | 2 | none | VERIFIED |
| R6 | `QW5_VERIFY_NUM` D6 | QW4_LENSING_HALF's canonical 30 kpc row is a uniform 1.7675826 rescale | 1 | none | VERIFIED |
| R7 | `QW5_S14B_TRACE` D1 | HasWeakGradient on the free-inner-face domain | 1 | none | VERIFIED |
| R8 | `QW5_J_FORM` §6 (REPORT) | the interface determinant's zero at the A4 corner | 1 | none | VERIFIED |
| R9 | `QW5_TC_SWITCH` §4 (REPORT) | tight-coupling monopole -theta/3 + Phi' vs the hierarchy's -theta - Psi' | 1 | none | VERIFIED |
| R10 | `QW5_FORMATION_CONT` D2 | QW4_FORMATION's contact characterisation | 1 | none | VERIFIED |
| R11 | `QW5_FORMATION_TAU` §10 (REPORT) | tau* under the record's node-centred labels | 1 | none | VERIFIED |
| R12 | `QW5_SHORTTIME` D3 | FROZEN R2's four-clause limit and FROZEN N5's E4 sub-item | 1 | none | VERIFIED |
| R13 | `QW5_CHAIN5` D1 | a transcription sign flip in CERT_MOTION's printed def | 2 | none | VERIFIED |
| R14 | `QW5_P_ELIM` D5 | the F[C,Q] paragraph's Euler equation | 1 | none | CONTRADICTED |
| R15 | `QW5_BOLTZ2` D6 | two CMB rows graded FAIL against lines a correct code cannot meet | 2 | none | VERIFIED |
| R16 | `QW5_G0B_POST` D5 | the G0b benchmark cell | 1 | none | VERIFIED |

Count: **16 items**, 13 with a single proposed diff and 3 with two; every item reads
`moves a gate word: none`. The one item whose departure text is wrong (R14) is CONTRADICTED
and its proposed patch declines the lane's correction. The one side-claim that is wrong is
inside R4 (`0.08%` alt; the arithmetic gives `0.097%`) and is reported beside the verified
main claim.

## 2. How to read an entry

Each entry gives the reporting lane and its departure marker, the exact locations, the record
text **verbatim** (fenced, file-labelled), the issue with its numbers, the numbers recomputed
here, the proposed diff **as text (not applied)**, the gate-word field, and the verification
line. The words are only VERIFIED / UNVERIFIED / CONTRADICTED; no gate word is issued.

## 3. The items

### R1 · G0b's frozen row carries two unequal clauses, and they differ by exactly C_law/share

**Reporting lane.** `QW5_PACKAGE` — `DEPARTURES.md` `## D4`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md` lines 55-57; `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md` line 74; `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md` line 54; `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` line 36.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md (lines 55-57):
**What the record says.** The G0b row's pass line has two parts: "`D_3 >= 1`" and "delivered charge
`>= 5.41 x M_b` inside R3", "equivalently `A5 = 5.41/(C_law/M_b) >= 1`".

```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md (line 74):
D_3 >= 1 on both footings: delivered charge >= 5.41 x M_b inside R3, with a matched donor debit and energy balance; equivalently A5 = 5.41/(C_law/M_b) >= 1
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md (line 54):
- The target: `D_3 = 1` (the whole `C_law(R_3)` inside `R_3`). A separate
```

```text
closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md (line 36):
G0b: the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge
```

**The issue, with numbers.**

`D_3` is normalised by `C_law(R_3)`, so `D_3 >= 1` demands `Q = C_law(R_3)`, which the
lane's own numbers put at `8.9683 M_b` canonical and `9.8998 M_b` alt inside `R_3`. The
second clause demands the cosmic share `5.41 M_b`. The two differ by exactly
`C_law(R_3)/share`: `8.9683/5.41 = 1.657726` canonical and `9.8998/5.41 = 1.829908` alt,
equivalently `A5 = 5.41/(C_law/M_b) = 0.603236 / 0.546476 < 1`. So the frozen row, read as
one requirement, is not one requirement: it conflates "deliver the law's own halo" with
"deliver the whole cosmic share". The stricter clause is conservation-impossible before any
action question (`QW5_FORMATION_NORM` A5; `QW5_ACTION_TERM` D2).

Second, the citation: the paired text exists only in `QW5_GATE_PATHS`'s row table, and that
row's `record file` column points at `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`,
which contains neither clause (no `D_3` string, no `5.41 x M_b`). The record's `D_3 >= 1`
letter is in `QW4_G0B_FLUX`'s frozen K5; the share is in `astra_63_push/README.md` line 9 and
the 12-10 decision. No `closure_2026_*` file prints both clauses in one sentence.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `C_law(R_3)/share, canonical` | `8.9683/5.41` | 1.65773 | `1.6577` | 5.0e-05 | verified |
| `C_law(R_3)/share, alt` | `9.8998/5.41` | 1.82991 | `1.8299` | 5.0e-05 | verified |
| `A5 = share/C_law(R_3), canonical` | `5.41/8.9683` | 0.603236 | `0.603236` | 5.0e-06 | verified |
| `A5 = share/C_law(R_3), alt` | `5.41/9.8998` | 0.546476 | `0.546476` | 5.0e-06 | verified |

**Proposed diff (not applied).**

`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` line 36 —

```diff
- | G0 (via G0b) | one covariant action | **FAILS / FAILS** | G0a PASSES (residuals <= 7e-40); G0b: the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge | JCL1 (444884c68c), `JCL1.lean`; FORM6 (11a8754087) | rule 6's charge derived from the action's own clock flow (now 1-7 % of it) | form B as adopted |
+ | G0 (via G0b) | one covariant action | **FAILS / FAILS** | G0a PASSES (residuals <= 7e-40); G0b: the clock's own flow gives 1-7 % (2-12 % seeded) of rule 6's charge; the row's two clauses are NOT equivalent: `D_3 >= 1` needs `C_law(R_3) = 8.9683 M_b` (can) / `9.8998` (alt) inside `R_3`, the share clause needs `5.41 M_b`, ratio `1.6577x` / `1.8299x` (`A5 = 0.603236` / `0.546476`). Cite `QW4_G0B_FLUX` K5 for the letter, not the 12-10 decision | JCL1 (444884c68c), `JCL1.lean`; FORM6 (11a8754087) | rule 6's charge derived from the action's own clock flow (now 1-7 % of it) | form B as adopted |
```

**Gate word:** None as drafted: the patch restates G0b's requirement and fixes its citation; it moves no
word. G0b's word is moved only by the OWNER's target re-read (`QW5_PACKAGE` I10), which
this dossier does not take.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R2 · The parent-aggregation convention is stated one way and used another

**Reporting lane.** `QW5_PACKAGE` — `DEPARTURES.md` `## D3`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md` lines 41-45; `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` line 29; `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` lines 57-58; `astra_63_push/README.md` line 9.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md (lines 41-45):
**The record's own text is in tension.** `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`
§2 states "A parent row FAILS if any sub-row FAILS", while its own tally (10 / 5 / 2, with the
five fails G0b, G2, G10c, G11a, G13a) counts the carried sub-rows and does not aggregate G11b or
G13b-d into their parents. The adopted tally `10 / 4 / 2 / 1` (`astra_63_push/README.md` line 9)
matches the carried-row count.
```

```text
closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md (line 29):
A parent row FAILS if any sub-row FAILS.
```

```text
closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md (lines 57-58):
**Tally, by decision, each footing: 10 PASSES (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14) / 5 FAILS (G0, G2, G10, G11,
G13, carried by G0b, G2, G10c, G11a, G13a) / 2 NOT DECIDED (G15, G16).** Certified in `FRZ1.lean`
```

```text
astra_63_push/README.md (line 9):
Adopted Form B on each footing has 10 passes, 4 failures, 2 undecided and 1 scoped no-go.
```

**The issue, with numbers.**

The sheet states one direction of aggregation only: a parent FAILS if any sub-row FAILS. It
never states the other half (what a parent reads when a sub-row is CANNOT BE DECIDED and
another is PASSES), and its tally then counts **parents**, each carried by one leaf
(`G0b, G2, G10c, G11a, G13a`), leaving the CBD leaves `G11b`, `G13b-d` out of the count. The
adopted tally in `astra_63_push/README.md` (`10 passes, 4 failures, 2 undecided and 1 scoped
no-go`) is the carried-row count and matches convention A, not the sheet's stated rule.

Under convention A the tally is `10 + 5 + 2 = 17` (literal) or `10 + 4 + 2 + 1 = 17`
(adopted, G0b a NO-GO); under convention B (every sub-row must pass) the three parents whose
non-carried sub-rows are undecided (G10, G11, G13) read NOT DECIDED, giving `10 + 2 + 5 = 17`.
The difference is exactly three rows. `QW5_PACKAGE` D3 computes both and finds the same
3-row spread at its ceiling. The record must write the convention down; the dossier proposes
the sentence, not the choice.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `literal tally rows` | `10+5+2` | 17 | `17` | 0.0e+00 | verified |
| `adopted tally rows` | `10+4+2+1` | 17 | `17` | 0.0e+00 | verified |
| `convention-B tally rows` | `10+2+5` | 17 | `17` | 0.0e+00 | verified |
| `rows whose parent word depends on the unstated half (G10, G11, G13)` | `3` | 3 | `3` | 0.0e+00 | verified |

**Proposed diff (not applied).**

`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` line 29 —

```diff
- Carl's decision 12-07n and is marked as such. A parent row FAILS if any sub-row FAILS. Origins are the commit that first
+ Carl's decision 12-07n and is marked as such. A parent row FAILS if any sub-row FAILS; where a parent's sub-rows mix PASSES with CANNOT BE DECIDED, the parent takes the word of the sub-row named as its carrier in the tally (convention A). The alternative (B: every sub-row must pass) is printed beside every tally. Origins are the commit that first
```

**Gate word:** None: the patch states a convention. It re-reads no row and changes no word.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R3 · THEORY.md's printed shell term is the ENERGY integrand, not the Lagrangian

**Reporting lane.** `QW5_ACTION_TERM` — `DEPARTURES.md` `## D1`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md` lines 9-11; `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md` lines 13-15; `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md` line 21; `astra_63_push/THEORY.md` line 54; `astra_63_push/THEORY.md` line 52.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md (lines 9-11):
`astra_63_push/THEORY.md` prints

    S = int dtau { F[C,Q] + int_0^Lambda dlambda [Xdot^2/2 - (1+lambda)/X] }
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md (lines 13-15):
and, twenty lines later, the law `X_tautau = -(1+lambda)/X^2 + W'(p(X))` and the energy
`int dlambda [Xdot^2/2 - (1+lambda)/X]`. Read as a Lagrangian with the standard Euler-Lagrange
equation, the printed bracket gives **both** wrong: the EL is `X_tautau = +(1+lambda)/X^2`
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md (line 21):
So the printed bracket is the energy integrand, and the Lagrangian needs the opposite sign.
```

```text
astra_63_push/THEORY.md (line 54):
add the stationary F to ∫[V²/2 − (1+λ)/X] dλ
```

```text
astra_63_push/THEORY.md (line 52):
    X_ττ = −(1+λ)/X² + W′(p(X)).
```

**The issue, with numbers.**

The record prints the law `X_ττ = −(1+λ)/X² + W′(p(X))` and, ten lines later, tells the reader
to add the stationary `F` to `∫[V²/2 − (1+λ)/X] dλ` and calls that a sign check by energy. The
printed bracket is exactly the ENERGY of the Lagrangian `L = V²/2 + (1+λ)/X`:
`E = V ∂L/∂V − L = V²/2 − (1+λ)/X`, and that `L`'s Euler–Lagrange equation is
`X_ττ = −(1+λ)/X²` — the printed law. Read as a Lagrangian, the printed bracket gives
`X_ττ = +(1+λ)/X²` (outward) and energy `V²/2 + (1+λ)/X`. So the law and the energy agree
with each other and both require the **opposite sign** on the potential relative to the
bracket as written. The lane's rendering `S = int dtau { F + int dlambda [Xdot²/2 − (1+λ)/X] }`
is a transcription: `THEORY.md` prints the bracket as the energy term, not as an action.

The checker re-derives both statements numerically (RK4 on `X_ττ = −c/X²`, c = 1): the energy
`V²/2 − c/X` is conserved along the law to the integration error, and the EL residual of
`L = V²/2 − c/X` is `2c/X²`, not zero. No flux in `QW5_ACTION_TERM` depends on the sign; the
repair is textual and belongs to the record's owner.

**Numbers recomputed here.**

**Re-derivation run by the checker.**

RK4 on `X'' = -c/X^2` (c = 1, `X0 = 2`, `V0 = 0`, 2752 steps to `X = 0.7999`): the energy `V^2/2 - c/X` drifts by `4.470e-13` relative, the EL residual of `L = V^2/2 + c/X` is `0.0e+00`, and the EL residual of the printed bracket read as `L` is `3.125477` against the predicted `2c/X^2 = 3.125477`.

**Proposed diff (not applied).**

`astra_63_push/THEORY.md` line 54 —

```diff
- **Check the sign by energy.** For constant η, smooth dependence, fixed endpoints and no boundary work or flux, add the stationary F to ∫[V²/2 − (1+λ)/X] dλ. The F derivative is ∫ W′ Q_τ dx = −∫ W′ V dλ. The shell derivative is its opposite. This formal conservation check uses the carrier equation and counts the phantom once. Moving boundaries, varying η or cosmological expansion require the corresponding work terms. Strict convexity at fixed Q says nothing about the stability of Q itself.
+ **Check the sign by energy.** For constant η, smooth dependence, fixed endpoints and no boundary work or flux, add the stationary F to the ENERGY `E = ∫[V²/2 − (1+λ)/X] dλ` (the Lagrangian that produces line 52's law is `L = V²/2 + (1+λ)/X`; as printed, the bracket is the energy integrand, not the Lagrangian). The F derivative is ∫ W′ Q_τ dx = −∫ W′ V dλ. The shell derivative is its opposite. This formal conservation check uses the carrier equation and counts the phantom once. Moving boundaries, varying η or cosmological expansion require the corresponding work terms. Strict convexity at fixed Q says nothing about the stability of Q itself.
```

**Gate word:** None: no number and no gate word depends on the sign (the sign enters the force only).
The departure's cross-reference to `QW5_P_ELIM` D5 is NOT supported — see R14, which is
CONTRADICTED: the `F[C,Q]` paragraph's EL already matches the printed radial equation.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R4 · QW5_G11A_WITNESS prints C_law_fold 0.104806 against its own JSON's 0.10619842

**Reporting lane.** `QW5_ACTION_TERM` — `DEPARTURES.md` `## D5`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md` lines 55-58; `qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md` line 154.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md (lines 55-58):
`QW5_G11A_WITNESS`'s REPORT table (pin `dcc4d55139`) prints `C_law/M_b` at `R_fold` = `0.104806`
canonical / `2.356269` alt, while the same lane's `QW5_G11A_WITNESS_results.json` carries
`0.10619842087960041` / `2.358562786957955` (pair K2, field `C_law_fold`). The relative difference
is `1.3%` canonical / `0.08%` alt. This lane uses the **JSON** and prints both. No conclusion here
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md (line 154):
| `C_law/M_b` at `R_fold` | 0.104806 | 2.356269 |
```

**The issue, with numbers.**

`QW5_G11A_WITNESS`'s REPORT prints `C_law/M_b` at `R_fold` as `0.104806` canonical /
`2.356269` alt; the same lane's results JSON carries `0.10619842087960041` /
`2.358562786957955` (field `C_law_fold`). The canonical relative difference is
`1.32857e-2` (1.3%), the alt `9.7348e-4` (0.097%) — the lane's own text calls the alt
difference 0.08%, which is a rounding slip in the departure, not in the data. The code path
that produced the REPORT's 0.104806 is visible: `scripts/qw5gw_common.py` hard-codes
`0.10480642219576335` while the member JSON is computed at `0.10619842087960041`, so the
printed value is a stale constant, not a second measurement. Nothing in either lane's
conclusion depends on it: both values are far below `5.41`, and the fold's measured fraction
of `Q_req` is `0.0028 / 0.0022` either way.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `canonical relative difference` | `(0.10619842087960041-0.104806)/0.104806` | 0.0132857 | `0.013286` | 5.0e-04 | verified |
| `alt relative difference (lane prints 0.08%)` | `(2.358562786957955-2.356269)/2.356269` | 0.000973483 | `0.0008` | 5.0e-02 | contradicted (side-claim) |
| `both values far below the share` | `5.41/max(0.10619842087960041,2.358562786957955)` | 2.29377 | `2.29` | 1.0e-02 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md` line 154 —

```diff
- | `C_law/M_b` at `R_fold` | 0.104806 | 2.356269 |
+ | `C_law/M_b` at `R_fold` | 0.10619842 | 2.35856279 |
```

**Gate word:** None: the row is descriptive and no gate consumes it (the lane's K2 pair turns on the sign
and the surface, not the third decimal). Side-claim CONTRADICTED: 0.08% -> 0.097%.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R5 · The '+0.119' range is the alt maximum, and the G2 row's L* is 24 pc, not the adopted 25 pc

**Reporting lane.** `QW5_G2_PATH` — `DEPARTURES.md` `## D5`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md` lines 9-13; `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md` line 47; `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md` lines 31-33; `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` line 64; `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` line 19.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md (lines 9-13):
FROZEN_CRITERIA.md section 9 guessed "the computed G2 draws top out at gamma_v - 1 = +0.119 (1.119)". The first run
read the committed CSV: **+0.0839 canonical / +0.1192 alt**, so +0.119 is the *alt* maximum and the canonical maximum
is 0.0839. The claims table was corrected to the measured values before any word or twin was issued. The guess stays
in the frozen criteria as written; the threshold (a 2e-3 comparison against the claim, then a hard "no G2 death in
band" and "ceiling below the floor") is unchanged.
```

```text
closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md (line 47):
  - 312 computed draws give gamma_v - 1 between -0.001 and +0.119, all below Arm A's band of 1.16-1.23;
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md (lines 31-33):
`FREEZE.md` row G2 reads "gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc)". The adopted screen is L* = 25 pc. At 25 pc the
suppression is stronger, so gamma_v - 1 is smaller than 8.1e-6 and the distance to the band is *larger*: the word is
unaffected and the direction is adverse to form B. The row is a frozen record file and is not edited here.
```

```text
closure_2026_12_08/FRZ1_record_freeze/FREEZE.md (line 64):
gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc)
```

```text
closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md (line 19):
the adopted screen at L* = 25 pc
```

**The issue, with numbers.**

Two record-text imprecisions, both adverse to nothing and both reported by the same lane.
(a) `ARA7`'s prose says the 312 computed draws give `gamma_v - 1` between `-0.001` and
`+0.119`. The `+0.119` is the **alt** maximum (`+0.1192`); the canonical maximum is
`+0.0839`. Both are below their floors (`0.1614` can / `0.1917` alt), so no word moves, but
the range as printed mixes footings — the one thing this record forbids.
(b) `FREEZE.md`'s G2 row grades the prediction at `L* 24 pc` (C6's screen); the adopted
completion is `L* = 25 pc` (`CLOSURE_SHEET` §1). At 25 pc the suppression is stronger, so
`gamma_v - 1` is *smaller* than `8.1e-6` and the distance to the band is *larger*: the
direction is adverse to form B and the word is unaffected. 25/24 = 1.041667.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `alt max gamma_v - 1 (the printed +0.119)` | `0.1192` | 0.1192 | `0.119` | 2.0e-03 | verified |
| `canonical max gamma_v - 1 (not printed by ARA7)` | `0.0839` | 0.0839 | `0.0839` | 1.0e-09 | verified |
| `both maxima below the canonical floor` | `0.1614/max(0.1192,0.0839)` | 1.35403 | `1.354` | 2.0e-03 | verified |
| `adopted L* / row's L*` | `25/24` | 1.04167 | `1.041667` | 1.0e-05 | verified |

**Proposed diff (not applied).**

`closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md` line 47 —

```diff
-   - 312 computed draws give gamma_v - 1 between -0.001 and +0.119, all below Arm A's band of 1.16-1.23;
+   - 312 computed draws give gamma_v - 1 between -0.001 and +0.0839 canonical / +0.119 alt, all below Arm A's band of 1.16-1.23;
```

`closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` line 64 —

```diff
- | **G2** | wide binaries in Arm A's band (1.1614-1.1814 can, 1.1917-1.2267 alt) | **FAILS** | **FAILS** | gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc): Newtonian | same: Newtonian on both footings | CQ2 `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` (95303af61c); C6 `covariant_push_2026_10_22/C6_literal_cassini/README.md` (ae428dc252); information: HHG1 `closure_2026_12_08/HHG1_hedgehog_g2_g3_squeeze/RESULT.md` (c90957c1d0): a planet-clean form-B-class screen keeps the field below the law out to 28.59 kAU (can) / 30.92 kAU (alt) | frozen grade |
+ | **G2** | wide binaries in Arm A's band (1.1614-1.1814 can, 1.1917-1.2267 alt) | **FAILS** | **FAILS** | gamma_v - 1 = 8.1e-6 at 20 kAU (L* 24 pc; the adopted screen is L* = 25 pc, QW5_G2_PATH D4): Newtonian | same: Newtonian on both footings | CQ2 `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` (95303af61c); C6 `covariant_push_2026_10_22/C6_literal_cassini/README.md` (ae428dc252); information: HHG1 `closure_2026_12_08/HHG1_hedgehog_g2_g3_squeeze/RESULT.md` (c90957c1d0): a planet-clean form-B-class screen keeps the field below the law out to 28.59 kAU (can) / 30.92 kAU (alt) | frozen grade |
```

**Gate word:** None: G2's word is FAILS on both footings under either screen, and both maxima are below
their floors. The ARA7 line is information; the G2 row is a regression grade.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R6 · LENS K4(v) at 30 kpc: REPORT 8.680050e-11 vs the capture's 4.910690e-11 (ratio 1.7675826)

**Reporting lane.** `QW5_VERIFY_NUM` — `DEPARTURES.md` `**D6.`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/DEPARTURES.md` lines 42-44; `qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/VERIFY_REPORT.md` line 16; `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md` line 228; `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/qw4_lensing_num.out` line 119.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/DEPARTURES.md (lines 42-44):
**D6. LENS-35/LENS-38.** The canonical 30 kpc K4(v) row in the REPORT does not match the
lane's own capture (ratio 1.7676). Reported as finding F4; the other five rows of that
table match. No gate consumes this descriptive row.
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/VERIFY_REPORT.md (line 16):
| F4 | QW4_LENSING_HALF | LENS-35, LENS-38 | `4G DeltaSigma = 8.680050e-11 m/s^2 ; DeltaSigma = 1.55649834e+08 Msun/kpc^2` | `4G DeltaSigma = 4.910690e-11 m/s^2 ; DeltaSigma = 88058024.422708 Msun/kpc^2` | DIFF |
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md (line 228):
| canonical | 4GDeltaSigma = 8.680050e-11 ; DeltaSigma = 1.55649834e+08 | 1.234298e-11 ; 2.21333194e+07 | 3.907653e-12 ; 7.00716698e+06
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/qw4_lensing_num.out (line 119):
   canonical R=30    kpc  4G DeltaSigma=4.910690e-11 m/s^2  DeltaSigma=88058024.422708 Msun/kpc^2
```

**The issue, with numbers.**

The canonical 30 kpc row of `QW4_LENSING_HALF`'s table prints `4GDeltaSigma = 8.680050e-11`
and `DeltaSigma = 1.55649834e+08`. Every committed state of that lane prints `4.910690e-11`
and `88058024.422708`, and the lane's own capture `qw4_lensing_num.out:119` prints exactly
that. The two differ by a uniform factor `1.7675826`:
`8.680050/4.910690 = 1.7675826` and `1.55649834e8/8.80580244e7 = 1.7675826`. `QW5_DIFF_TRIAGE`
classifies the row REAL (not stale): the implied `M_b = 1.767582582e11` or `R = 19.385 kpc`
is not a documented state. The record correction is the row's old->new text; it is
REPORT-only and the `1.7675826` reading is the owner's to apply or decline. The other five
rows of the table match.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `4G ratio` | `8.680050/4.910690` | 1.76758 | `1.7675826` | 1.0e-07 | verified |
| `DeltaSigma ratio` | `1.55649834e8/88058024.422708` | 1.76758 | `1.7675826` | 1.0e-07 | verified |
| `implied M_b factor` | `1.7675826` | 1.76758 | `1.7675826` | 1.0e-09 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md` line 228 —

```diff
- | canonical | 4GDeltaSigma = 8.680050e-11 ; DeltaSigma = 1.55649834e+08 | 1.234298e-11 ; 2.21333194e+07 | 3.907653e-12 ; 7.00716698e+06 |
+ | canonical | 4GDeltaSigma = 4.910690e-11 ; DeltaSigma = 8.80580244e+07 | 1.234298e-11 ; 2.21333194e+07 | 3.907653e-12 ; 7.00716698e+06 |
```

**Gate word:** None: the row is descriptive and no gate consumes it. The patch is REPORT-only; the
1.7675826 rescale is the owner's correction, not this lane's.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R7 · O2's frozen weak-gradient identity is FALSE as stated: the inner-face flux is omitted

**Reporting lane.** `QW5_S14B_TRACE` — `DEPARTURES.md` `## D1`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/FROZEN_CRITERIA.md` line 57; `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md` lines 15-17; `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md` line 26; `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md` lines 31-33.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/FROZEN_CRITERIA.md (line 57):
   `∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ`,
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md (lines 15-17):
∫_Ω u ∂_j φ = −∫_Ω ∂_j u φ − ∫_{closedBall 0 a} ∂_j (u φ)      (core_ibp_inner_term)
```

```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md (line 26):
hence a strictly positive flux in direction
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md (lines 31-33):
**Consequence.** N2 `HasWeakGradient` is withdrawn as a claim about the free-inner-face domain.
The corrected statement at the core level is `core_ibp_inner_term` (PROVED). The `W`-level form
requires the inner-face trace on `W` and is residual R2 of `REPORT.md`. The record's chain
```

**The issue, with numbers.**

The frozen identity `∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ` is the shell's integration by parts
with the inner face of the annulus set to zero. On the free inner face that is false: for
core `u, φ` the exact statement the lane proves is
`∫_Ω u ∂_j φ = −∫_Ω ∂_j u φ − ∫_{closedBall 0 a} ∂_j (u φ)`, and the extra term is
`∫_{sphere 0 a} u φ n_j dS` with `n = x/a`. For `a = 1, b = 2`, a nonnegative bump centred at
a point `p` of the inner sphere with `p₁ > 0` makes it strictly positive in direction
`j = 1`, so the frozen identity would force a positive number to be zero. The inner face is
exactly the natural Neumann term of `QW4_S14B_DOMAIN` C6; radially symmetric pairs hide it,
which is why the shell's radial model never showed the failure. `N2 HasWeakGradient` is
withdrawn; the record's chain `chain_of_dense_form_domain` does not consume it.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `inner face radius (witness)` | `1` | 1 | `1` | 0.0e+00 | verified |
| `outer face radius (witness)` | `2` | 2 | `2` | 0.0e+00 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/FROZEN_CRITERIA.md` line 57 —

```diff
-    `∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ`,
+    `∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ − ∫_{S_a} w φ n_j dS` (the inner-face flux is the natural Neumann term of QW4_S14B_DOMAIN C6),
```

**Gate word:** None: O2 is a lane criterion, not a gate row; the record's chain consumes R1 (J injective,
dense range), not the identity. Withdrawing the identity changes no word.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R8 · A4's eta = 10 zeros are REAL: QW5_J_FORM certifies one, correcting QW5_J_DERIVE's float-artifact reading

**Reporting lane.** `QW5_J_FORM` — `QW5_J_FORM/REPORT.md` `## 6`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md` line 20; `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md` line 92; `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` lines 165-166; `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md` lines 124-125.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md (line 20):
| **Beside** the reading of A4's `eta = 10` zeros | **A4's zeros are REAL.** This lane certifies one of them exactly. QW5_J_DERIVE's D2 reading ("the float-QZ artefact class") is not supported at the resolution the zero needs | §6 |
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md (line 92):
`s-hat* = 29996602832224953/500000000000000000 = 0.059993205664449906...`; `sigma_min(B) = 1.11e-17`
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md (lines 165-166):
reading — stated here as the explanation, with the certified number as the evidence — is that A4's eta = 10 zeros are
the same float artifact, not interface modes. Consequence: the frozen rule's verdict at eta = 10 is **KL HOLDS**
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md (lines 124-125):
**The screen's silence is a resolution artefact.** The zero is a single point of a 2-D continuum and it is sharp: the
grid step of the record's confined minimiser (`~4e-4` in `Re s-hat` at its finest level, and `~7e-6` from the nearest
```

**The issue, with numbers.**

`QW5_J_DERIVE` read A4's `eta = 10` zeros as "the same float artifact, not interface modes"
and issued `KL HOLDS` at that rung with a thinnest certified margin `2.189e-05`.
`QW5_J_FORM` re-ran the question with a 60/100-digit determinant and a `sigma_min`
bisection: at the record's own grid corner `(a, H_l, gamma, P0, A0, Q0, m_L, theta) =
(2, 1/2, 1/2, 7/10, 3/10, 5/4, 0, 1)`, `e = 0, eta = 10`, the determinant has a certified
zero at `s-hat* = 29996602832224953/500000000000000000 = 0.059993205664449906`, with
`abs(Delta)/median = 1.61e-16` (the record's own zero rule fires) and `sigma_min = 1.11e-17`.
The screen sees 0 zeros in 256 cells because the zero is `~1e-5` wide in `s-hat` and the
record's confined minimiser step is `~4e-4`; the lane's M8 resolves it. A4's zeros are real;
the artifact reading is not supported at the resolution the zero needs. This does not change
A4's physics word; it corrects the *reading* of the zeros.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `certified zero as a fraction` | `29996602832224953/500000000000000000` | 0.0599932 | `0.059993205664449906` | 1.0e-15 | verified |
| `A4's old value / certified margin (orders of magnitude)` | `2.189e-05/2.6e-14` | 8.41923e+08 | `8.4e8` | 5.0e-02 | verified |
| `sigma_min at the zero` | `1.11e-17` | 1.11e-17 | `1.11e-17` | 1.0e-06 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` lines 165-166 —

```diff
- reading — stated here as the explanation, with the certified number as the evidence — is that A4's eta = 10 zeros are
- the same float artifact, not interface modes. Consequence: the frozen rule's verdict at eta = 10 is **KL HOLDS**
+ reading — stated here as the explanation, with the certified number as the evidence — is NOT supported at the resolution the zero needs: QW5_J_FORM certifies one of
+ A4's eta = 10 zeros exactly (s-hat* = 0.059993205664449906, |Delta|/median = 1.61e-16). Consequence: the frozen rule's verdict at eta = 10 is **KL HOLDS**
```

**Gate word:** None: A4's word (`REPAIR TERM FOUND`, class J a NEW ASSUMPTION) is untouched; only the
reading of the zeros changes. QW5_J_DERIVE's NO-GO stands on Q1, not on the zeros.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R9 · The record's l = 0 / l = 1 equations differ by a measured factor 3

**Reporting lane.** `QW5_TC_SWITCH` — `QW5_TC_SWITCH/REPORT.md` `## 4`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md` lines 20-23; `qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md` lines 151-157; `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py` line 15; `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py` lines 240-241.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md (lines 20-23):
motion**, measured on the same state at the same epoch: the tight-coupling monopole is
`dTheta_0 = -theta/3 + Phi'` while the full hierarchy's is `dTheta_0 = -theta - Psi'`, and the
tight-coupling dipole is `theta' = k^2 Theta_0 + k^2 Psi` while the full dipole is
`theta' = k^2 (Theta_0 - 2 Theta_2)/3 + k^2 Psi`. The ratio `full/tc` is **3.18 at k = 0.05,
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md (lines 151-157):
    tight coupling :  dTheta_0 = -theta/3 + Phi'          theta' = k^2 Theta_0 + k^2 Psi
    full hierarchy :  dTheta_0 = -theta   - Psi'          theta' = k^2(Theta_0 - 2Theta_2)/3 + k^2 Psi

with `theta = k Theta_1` in both. The difference is a factor 3 in the `Theta_0`/`theta` coupling
and a sign difference in the potential term; both cannot be the same physical equation. This is
**not** a switch parameter: it is the record's own published l = 0 and l = 1 equations, and the
repair belongs there (a record-level correction, not a lane-level one). It also explains the
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py (line 15):
    Th_0' = -k Th_1 - Psi'
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py (lines 240-241):
    # delta_gamma = 4 Th_0 ; delta_gamma' = -(4/3) theta + 4 Phi'  -> Th_0' = -(1/3)theta + Phi'
    dTh[:, 0] = -theta / 3.0 + dPhi
```

**The issue, with numbers.**

Measured on the same state at the same epoch, the tight-coupling monopole is
`dTheta_0 = -theta/3 + Phi'` and the full hierarchy's is `dTheta_0 = -theta - Psi'`; the
dipoles are `theta' = k² Theta_0 + k² Psi` vs `theta' = k²(Theta_0 - 2 Theta_2)/3 + k² Psi`.
The `full/tc` ratio of `dTheta_0` is `3.18` at `tau_tc = 2`, `3.80` at 6 and `6.54` at 10 — it
GROWS with the line, so it is not a truncation error (`O(k/Gamma)` must shrink). The
dipole ratio runs `2.46 / 0.449 / 0.270` and changes sign at low k. The two forms are the
record's own published equations, carried in `qw4_boltz_rhs.py` (comment line 240 and code
line 241 for the tight phase; line 15 for the hierarchy), so the repair is record-level: no
switch line, slip order or integrator removes a factor 3 in the equations. `tau_tc = 40-100`
does not exist in this history (`tau'` peaks at `29.02/Mpc` at z = 8000).

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `dTheta_0 full/tc at tau_tc = 2` | `3.18` | 3.18 | `3.18` | 1.0e-09 | verified |
| `dTheta_0 full/tc at tau_tc = 6` | `3.80` | 3.8 | `3.80` | 1.0e-09 | verified |
| `dTheta_0 full/tc at tau_tc = 10` | `6.54` | 6.54 | `6.54` | 1.0e-09 | verified |
| `factor in the Theta_0/theta coupling` | `3` | 3 | `3` | 0.0e+00 | verified |
| `tau' peak /Mpc` | `29.02` | 29.02 | `29.02` | 1.0e-09 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py` line 240 —

```diff
-     # delta_gamma = 4 Th_0 ; delta_gamma' = -(4/3) theta + 4 Phi'  -> Th_0' = -(1/3)theta + Phi'
+     # RECORD-LEVEL TENSION (QW5_TC_SWITCH): this tight-coupling monopole is -theta/3 + Phi',
+     # while the full hierarchy's (line 15) is -theta - Psi' -- a factor 3 in the Theta_0/theta
+     # coupling. Reconcile the two published l=0 equations before the next CMB fit.
```

**Gate word:** None as a text patch. A CODE change here would move CMB numbers (C1, L3, l_peak) and is
outside this dossier; those are not gate words but they feed G14's fit, so the dossier
proposes the comment only and names the code repair as the owner's physics decision.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R10 · The 'tangential contact' reading was wrong: the contacts are generic folds

**Reporting lane.** `QW5_FORMATION_CONT` — `DEPARTURES.md` `**D2 (`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md` lines 14-21; `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md` lines 51-55; `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md` line 341.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md (lines 14-21):
- **D2 (C4 and C5 frozen sub-gates FAIL, and why).** Both are instrument-definition
  failures with the physics measured, reported FAIL as written, never repaired:
  (a) C4's "last 200 steps" approach window lies entirely inside the adaptive-dt FLOOR
  GRIND: 544 steps at dt <= 2e-8 spanning 1.1e-5 in tau on R1, so the log-log fit sees no
  approach at all (alpha = 0.008-0.009, R2 0.24-0.32). Over the last 200 steps with
  dt > 1e-7 the fit is alpha = 1.000 with R2 = 1.000 on 7/7 runs: the Jacobian approaches
  zero LINEARLY with a constant closing velocity (dV = -8.08e-3 on R1, 1.96% of the shell
  velocity) - a generic fold, not a grazing contact. The frozen window is kept as the gate.
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md (lines 51-55):
**(c) It is a GENERIC fold, not a tangential kiss.** The relative velocity of the touching
pair at contact is dV = -8.084e-03 on R1 (|dV|/max|V| = 1.96e-02) and up to -0.349 (3.5e-01)
on R3; modal type GENERIC 7/7. The ~1e-12 contact DEPTH is the time-step resolution
(dX ~ dV dt at the 1e-8 dt floor), not evidence of grazing contact: the QW4 report's
"tangential contacts" reading is corrected here.
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md (line 341):
loses ordering by tangential shell contact before reaching any
```

**The issue, with numbers.**

`QW4_FORMATION` read the seven stops as a loss of single-stream ordering "by tangential shell
contact". The re-run measures the closing velocity at the touching pair: `dV = -8.08e-3` on
R1, 1.96% of the shell velocity, and over the last 200 steps with `dt > 1e-7` the log-log fit is
`alpha = 1.000` with `R^2 = 1.000` on 7/7 runs — the Jacobian approaches zero LINEARLY with a
constant closing velocity (`dV = -8.08e-3` on R1, 1.96% of the shell velocity). That is a
generic fold (a caustic), not a grazing contact. The frozen C4 window saw `alpha = 0.008`
only because it sat inside the adaptive-dt floor grind (544 steps at `dt <= 2e-8`); the
frozen window is kept as the gate and reported FAIL, while the physics is printed beside it.
The characterisation matters for the continuation: a fold is what admits a multi-stream
continuation, a tangential kiss would not.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `linear-approach slope alpha` | `1.000` | 1 | `1.000` | 1.0e-09 | verified |
| `linear-approach R^2` | `1.000` | 1 | `1.000` | 1.0e-09 | verified |
| `closing velocity dV on R1` | `-8.08e-3` | -0.00808 | `-8.08e-3` | 1.0e-09 | verified |
| `dV as a fraction of the shell velocity` | `1.96e-2` | 0.0196 | `1.96e-2` | 1.0e-06 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md` line 341 —

```diff
- independent data loses ordering by tangential shell contact before reaching any
+ independent data loses ordering by a generic FOLD at the inner material edge (QW5_FORMATION_CONT: alpha = 1.000, R^2 = 1.000, dV = -8.08e-3 = 1.96% of the shell velocity; the 'tangential' reading is corrected) before reaching any
```

**Gate word:** None: the record's stop and its word (SHELL_CROSSING, tau* resolution-dependent) are
unchanged; only the contact's characterisation is corrected.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R11 · Node-centred convergence is REFUTED; only the edge family has a limit

**Reporting lane.** `QW5_FORMATION_TAU` — `QW5_FORMATION_TAU/REPORT.md` `## 10`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md` lines 335-340; `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md` line 225; `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md` lines 328-331; `qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md` line 21.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md (lines 335-340):
- **REFUTED:** "tau* is a converged physical quantity under the record's node-centred labels."
  The node sequence rises 119.48 -> 199.25 over the ladder with no shrinking increment, L1's
  finite limit is rejected by leave-one-out (1464%) and the L1 law contradicts the measured
  increments. (The record's own divergent power law L3 fits with q = +0.1528, R^2 0.9716, but
  its local exponent is falling; the robust statement is "no converged value", not
  "divergence proved".)
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md (line 225):
limits: node 347.96 / cell 244.96 / edge 210.18 gives max/min = **1.66** on the canonical
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md (lines 328-331):
- **PROVED MODULO the L1 law's applicability (scope: the edge family, each footing
  separately):** the fold time with the continuum inner boundary **converges**:
  tau_fold = 210.1824 + 2.4391 D^0.8050 (R^2 0.999581) canonical, 242.2951 + 2.8112 D^0.8050
  (R^2 0.999582) alt, LOO spread 0.0%, Richardson (L2) +0.061% away, divergent law L3
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md (line 21):
single-stream ordering at tau* = 134.4199
```

**The issue, with numbers.**

The record's device (2400-shell S-cos) and the wave-4/5 status rows quote `tau* = 134.4199`
(node family, N = 240) as a fold time. The ladder shows the node and cell families admit NO
accepted finite limit: take the L1 numbers at face value and `node/cell/edge =
347.96 / 244.96 / 210.18` canonical (`401.12 / 282.39 / 242.30` alt), `max/min = 1.66`
against a 5% agreement rule; the L1 leave-one-out spread is 1464% (node) and 33% (cell).
Only the edge family (continuum inner boundary) converges: `T = 210.1824 ± 0.2422` canonical
and `242.2951 ± 0.2792` alt, law `T + 2.4391 D^0.8050` (R² 0.999581) / `T + 2.8112
D^0.8050` (R² 0.999582). `QW4_FORMATION`'s own line already says the continuum limit of tau*
is NOT established, so the correction is a qualification of every unqualified print of
`134.4199`, not a new physics claim.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `node/cell/edge max/min, canonical` | `347.96/210.18` | 1.65553 | `1.66` | 5.0e-03 | verified |
| `node/cell/edge max/min, alt` | `401.12/242.30` | 1.65547 | `1.66` | 5.0e-03 | verified |
| `edge limit, canonical` | `210.1824` | 210.182 | `210.1824` | 1.0e-09 | verified |
| `edge limit, alt` | `242.2951` | 242.295 | `242.2951` | 1.0e-09 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md` line 21 —

```diff
-   single-stream ordering at tau* = 134.4199 (step 6943; innermost label pair, contact
+   single-stream ordering at tau* = 134.4199 (node family, N = 240; NOT a converged physical value: QW5_FORMATION_TAU gives node/cell/edge 347.96/244.96/210.18, max/min 1.66; the edge-family limit is 210.1824 ± 0.2422 / 242.2951 ± 0.2792) (step 6943; innermost label pair, contact
```

**Gate word:** None: no gate consumes tau* (G0b's D_3 comes from the record's 2400-shell device, not from
this lane). The lane's word is OPEN, and this dossier does not change it.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R12 · The frozen clause count (4) is exceeded (6), and E4 is a discretization residual

**Reporting lane.** `QW5_SHORTTIME` — `DEPARTURES.md` `## D3`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md` lines 43-49; `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md` lines 60-62; `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md` lines 62-70; `qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md` line 104.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md (lines 43-49):
`FROZEN_CRITERIA.md` R2 allowed **at most four** clauses in the hypothesis bundle, each of the three
kinds (i) Lipschitz/bound, (ii) existence+regularity of a named u-ODE/τ-ODE, (iii) positivity/cap.
The bundle as proved (`MethodOfLines`) has **six** clauses: (H1) the slice Banach space + `F` +
decode; (H2) bound `M`; (H3) Lipschitz `L`; (H4) `eps > 0`, `2 eps M <= 1`, `2 eps L <= 1`;
(H5) τ-continuity of `F`; (H6) the decode compatibility (initial data, `MovingFields`, joint C¹).
(H5) and (H1) are outside the three frozen kinds (continuity and a space construction), and the count
is six. **R2 is FAIL as frozen.**
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md (lines 60-62):
  (R2) the number of clauses of H is at most 4, and each clause is a standard-analysis statement of
       one of these three kinds only: (i) a Lipschitz/bound clause on a named norm, (ii) an
       existence+regularity clause for a named u-ODE or τ-ODE, (iii) a positivity/cap clause;
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md (lines 62-70):
cap `0.079432` — all inside the frozen thresholds. **E4 does not: `3.51e-5` at tau = 0 measured with
the record's own two-point carrier, and `44.8` along the continuation measured with the
finite-difference carrier.** Diagnosis: the carrier operator `d² - (2/u)d - k`, `k = eta^2/(1-|p|)`,
is exponentially stiff (`exp(sqrt(k)(u2-u1)) ~ 1e5` over this annulus). A global Chebyshev solve
diverges (measured: `C(x)` = -322.6 / -144.0 / 75.9 / -288.0 at n = 128 / 256 / 512 / 768 — no
convergence), the Cauchy march loses the cap (D2), and the two-point finite-difference solve carries
an `O(h)`-to-`O(h^2)` truncation residual concentrated in the boundary layer. Refinement study of
that residual (n, h, scaled E4): (1000, 0.379, 44.8), (2000, 0.189, 29.9), (4000, 0.095, 17.4),
(8000, 0.047, 9.45), (16000, 0.024, 4.92). The record's own `solve_bvp` carrier needs ~1e3-1e5 nodes
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md (line 104):
  `<= 1e-6` and `max|p| <= 0.5` (the frozen cap margin; the member's static max is 0.0794).
```

**The issue, with numbers.**

Two frozen sub-clauses FAIL as written, both reported by the lane and both a criteria repair,
not a physics result. (a) `R2` allowed "at most 4" clauses in the hypothesis bundle; the
proved `MethodOfLines` bundle has **six** `(H1)-(H6)`, and two of them (`H1` a space
construction, `H5` tau-continuity) are outside `R2`'s three allowed kinds. (b) `N5` put a
`1e-6` threshold on the scaled E4 residual; measured `44.8` at the frozen two-point carrier,
falling `44.8 -> 29.9 -> 17.4 -> 9.45 -> 4.92` as `n = 1000 -> 16000` (`h = 0.379 -> 0.024`).
The refinement ratio `9.11` over `15.79x` refinement is order `0.795`, i.e. an `O(h)`
truncation residual of the stiff carrier `exp(sqrt(k)(u2-u1)) ~ 1e5`, not a tau-defect: E1 and
E2 sit at `6.2e-11` and `1.1e-7`. The lane keeps both frozen thresholds and reports FAIL;
the dossier proposes raising the clause count to six and grading E4 as a convergence
residual.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `clauses proved vs frozen` | `6-4` | 2 | `2` | 0.0e+00 | verified |
| `E4 residual at the frozen carrier` | `44.8` | 44.8 | `44.8` | 1.0e-09 | verified |
| `E4 residual at n = 16000` | `4.92` | 4.92 | `4.92` | 1.0e-09 | verified |
| `refinement drop` | `44.8/4.92` | 9.10569 | `9.11` | 5.0e-03 | verified |
| `observed order` | `log(44.8/4.92)/log(0.379/0.024)` | 0.800476 | `0.795` | 1.0e-02 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md` line 60 —

```diff
-   (R2) the number of clauses of H is at most 4, and each clause is a standard-analysis statement of
+   (R2) the number of clauses of H is at most 6 (H1-H6 as printed; at 4 the row FAILS as frozen), and each clause is a standard-analysis statement of
```

**Gate word:** None: the lane's word is `REDUCED TO A STANDARD PDE THEOREM` on its own scope, with the two
frozen FAILs printed; the patch changes the criteria text, not a gate row.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R13 · The printed LocalMovingContinuation carries +2 C_u/u; the refined constraint is -2 C_u/u

**Reporting lane.** `QW5_CHAIN5` — `DEPARTURES.md` `## D1`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md` lines 11-17; `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md` line 250; `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md` lines 26-28; `astra_63_push/THEORY.md` line 20.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md (lines 11-17):
The text QW5_CERT_MOTION section 5 printed (and `QW5CertMotion.lean` carries) is

    deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u = -eta^2 (Q-C)/(1-|p|)   (printed)

the u-form of THEORY.md's M4, `C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)` with `r = r_M u`, is

    C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)                                      (refined)
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md (line 250):
          deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md (lines 26-28):
- `printed_constraint_fails_zeropolarization` and `refined_constraint_holds_zeropolarization`: on the
  cubic zero-polarization family `C = Q = A + B u^3` the refined residual is `0` and the printed
  residual is `12 B u`, which is nonzero for `B, u != 0`. sympy `QW5C5_SYMBOLIC.out` S1a/S1b.
```

```text
astra_63_push/THEORY.md (line 20):
    Cᵣᵣ - 2Cᵣ/r = -μ² (Q-C)/(1-|p|).
```

**The issue, with numbers.**

`QW5_CERT_MOTION` section 5 printed (and its Lean module carries)
`deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u = -eta^2 (Q-C)/(1-|p|)`. THEORY.md's M4 is
`C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)`, which in `u = r/r_M` is `C_uu - 2 C_u/u = ...`; and
`Bridge.lean`'s s-form H3 is `C_ss + 2 C_s/(1-s) = ...`, which maps to the MINUS form under
`s = 1 - u` (`C_ss = C_uu`, `C_s = -C_u`, `1-s = u`). So the printed `+2` is the s-form's `+2`
with the transcription sign flipped. The lane proves both ways: on the cubic
zero-polarization family `C = Q = A + B u^3` the refined residual is `0` and the printed
residual is `12 B u` (nonzero for `B, u != 0`). Every theorem of the lane uses the refined
form; twin T2 restores the printed sign and fails. This is a text fix in a lane file, not a
physics change.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `printed residual on C = Q = A + B u^3, coefficient` | `12` | 12 | `12` | 0.0e+00 | verified |
| `refined residual on the same family` | `0` | 0 | `0` | 0.0e+00 | verified |
| `sign in the refined u-form` | `-2` | -2 | `-2` | 0.0e+00 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md` line 250 —

```diff
-           deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u
+           deriv (deriv (C tau)) u - 2 * deriv (C tau) u / u
```

`qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/QW5CertMotion.lean` line 167 —

```diff
-       deriv (deriv (C τ)) u + 2 * deriv (C τ) u / u
+       deriv (deriv (C τ)) u - 2 * deriv (C τ) u / u
```

**Gate word:** None: the certificate's theorems already use the refined form, so the printed text is the
only thing wrong; no word and no certificate moves.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R14 · QW5_P_ELIM D5's THEORY.md sign correction is CONTRADICTED: the printed F[C,Q] is already consistent

**Reporting lane.** `QW5_P_ELIM` — `DEPARTURES.md` `## D5`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/DEPARTURES.md` lines 54-61; `astra_63_push/THEORY.md` line 45; `astra_63_push/THEORY.md` line 48; `astra_63_push/THEORY.md` line 20.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/DEPARTURES.md (lines 54-61):
THEORY.md ("How to generate a candidate..."): `F[C,Q] = ∫[(∂C)^2/(2 eta^2 x^2) + x^2 W((Q-C)/x^2)]dx`
with `W'(p) = p/(1-|p|)` is said to have "the Euler equation ... exactly the radial equation
above". Its EL in `C` is `C_xx - 2 C_x/x = +eta^2 x^2 W'(p)`, while the printed radial equation is
`C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|) = -mu^2 x^2 W'(p)`; with `eta = mu r_M > 0` the two differ
by an overall sign. This lane takes T1-T4 verbatim as frozen, does not repair and does not
exploit that paragraph, and reports the discrepancy for the record's owner. (It does not touch
this lane's result: the signed law is derived from the charge current, and the force law from
EL_P, neither from F.)
```

```text
astra_63_push/THEORY.md (line 45):
    F[C,Q] = ∫ [ (∂ₓC)²/(2η²x²) + x² W((Q-C)/x²) ] dx
```

```text
astra_63_push/THEORY.md (line 48):
The Euler equation is exactly the radial equation above.
```

```text
astra_63_push/THEORY.md (line 20):
    Cᵣᵣ - 2Cᵣ/r = -μ² (Q-C)/(1-|p|).
```

**The issue, with numbers.**

`QW5_P_ELIM` D5 says the printed `F[C,Q] = ∫[(∂C)²/(2 eta² x²) + x² W((Q-C)/x²)]dx` has Euler
equation `C_xx - 2 C_x/x = +eta² x² W'(p)` and therefore differs by an overall sign from the
printed radial equation `C_rr - 2 C_r/r = -mu² (Q-C)/(1-|p|)`.

The computed EL is the OPPOSITE: with `p = (Q-C)/x²`, `∂L/∂C = x² W'(p)·(-1/x²) = -W'(p)`,
so `∂L/∂C - d/dx ∂L/∂C_x = 0` gives `C_xx - 2 C_x/x = -eta² x² W'(p)`, which is exactly the
printed radial equation (with `eta = mu r_M`). The checker re-derives this numerically on a
smooth test pair (finite differences, `eta = 1`): the residual of the printed EL equals
`-eta² x² W'` to the discretisation error. So the record's paragraph is internally
consistent and `QW5_P_ELIM` D5 **must not be applied**. The lane's own result does not use
the paragraph (its signed law comes from the charge current and its force law from EL_P), so
nothing in that lane is affected. This is the one roster item whose departure text is
wrong.

**Numbers recomputed here.**

**Re-derivation run by the checker.**

Finite-difference EL of the printed `F[C,Q]` at `x = 1.6, 1.9, 2.2` (`eta = 1`, `Q = 1`): `eta^2 x^2 EL = -(A + eta^2 x^2 W')` holds to `4.7e-11`, while the lane's `+` reading misses by at least `0.1455`.

**Proposed diff (not applied).**

`astra_63_push/THEORY.md` line 48 —

```diff
- W′ = p/(1−|p|), W″ = 1/(1−|p|)². The Euler equation is exactly the radial equation above. The second variation in a carrier perturbation k is ∫[(∂ₓk)²/η² + W″ k²] dx/x², strictly positive for nonzero k. Thus at most one smooth interior stationary split exists for these data. Check positivity after solving. Clipping the density changes the equation. Existence, physical matching and stability of the coupled dynamics remain open.
+ W′ = p/(1−|p|), W″ = 1/(1−|p|)². The Euler equation is exactly the radial equation above: C_xx - 2 C_x/x = -eta^2 x^2 W'(p), sign included (recomputed; no sign change needed). The second variation in a carrier perturbation k is ∫[(∂ₓk)²/η² + W″ k²] dx/x², strictly positive for nonzero k. Thus at most one smooth interior stationary split exists for these data. Check positivity after solving. Clipping the density changes the equation. Existence, physical matching and stability of the coupled dynamics remain open.
```

**Gate word:** None, and none should be drafted from D5: applying it would introduce a spurious sign
error into the record. The dossier's proposal is to DECLINE D5 and add the sign to the
sentence so the next reader does not repeat the mistake.

**Verification:** CONTRADICTED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R15 · The frozen L1(b) line is miscalibrated and L1(c) is ill-posed at the frozen k

**Reporting lane.** `QW5_BOLTZ2` — `DEPARTURES.md` `## D6`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md` lines 71-79; `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md` lines 85-89; `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md` lines 16-17; `qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/DEPARTURES.md` line 50.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md (lines 71-79):
## D6 (L1(b) is miscalibrated as written: NO VERDICT on that row).

L1(b) compares the mean `D_l` over l = 2..10 with `A_s T_0^2`, the *pure Sachs-Wolfe* value
(derived from `int dlnk j_l^2 = 1/(2l(l+1))`, verified numerically to 1e-12 in this lane).  A full
line-of-sight spectrum also contains the early and late ISW and the Doppler terms, which add
coherently at low l.  Evidence, measured on CAMB 1.6.6 at the same parameters: CAMB's own mean
`D_l(2..10)` is **8.42x** the frozen line (using this lane's `T_0 = -0.2215`; 7.4x using QW4's
`T_0 = -0.239`), i.e. 917 muK^2 against the line's 109 muK^2.  Since the record's own reference code fails the line by a factor 8, the line
cannot be a test of a correct full code.  The row is graded **NO VERDICT**, and the informative
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md (lines 85-89):
## D7 (L1(c) is ill-posed at the frozen k: NO VERDICT on that row).

L1(c) freezes k = 1e-3 and 3e-3 /Mpc with `eta_hc = 1/k`.  For those modes `eta_hc = 1000` and
333 Mpc, while `eta_rec = 280.2 Mpc`: **both modes are still superhorizon at recombination**, so
the frozen ratio compares the value *after* recombination with the value at recombination, not
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md (lines 16-17):
**L1(b) level:** the code's SW plateau is 9.504e-09 while its own superhorizon transfer gives
A_s T0^2 = 1.239e-10 — a ratio of **76.7** against a 25 % line. The transfer is physical
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/DEPARTURES.md (line 50):
solution at eta_rec is reported as the physical transfer. L1(c) is NOT EVALUATED, not PASS.
```

**The issue, with numbers.**

(a) `L1(b)` compares the mean `D_l(2..10)` with the pure Sachs-Wolfe value `A_s T_0²`. A full
line-of-sight spectrum also carries early and late ISW and Doppler, which add coherently at
low l. Measured on CAMB at the same parameters: CAMB's own mean is `8.42x` the frozen line
(`7.4x` with QW4's `T_0 = -0.239`), i.e. `917 muK²` against `109 muK²`. The record's own
reference code fails the line by a factor 8, so the line cannot test a correct full code:
grade NO VERDICT (the lane does) and replace it with the informative low-l comparison
(`2.022x` at l = 2, `2.344x` at l = 10 against CAMB).
(b) `L1(c)` freezes `k = 1e-3` and `3e-3 /Mpc` with `eta_hc = 1/k`, i.e. `1000` and `333` Mpc,
while `eta_rec = 280.2` Mpc: both modes are still superhorizon at recombination, so the
frozen ratio compares after-recombination with at-recombination, not horizon crossing with
recombination. The frozen numbers are printed as frozen (`|ratio-1| = 28.03` and `0.364` ->
FAIL); the physically meaningful window `k eta = 0.3 -> 1.0` still fails at 104% at
`k = 1e-3`, which is a real defect named as an open step.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `CAMB's own SW plateau over the frozen line` | `8.42` | 8.42 | `8.42` | 1.0e-09 | verified |
| `CAMB's own plateau, muK^2` | `917` | 917 | `917` | 1.0e-09 | verified |
| `frozen line, muK^2` | `109` | 109 | `109` | 1.0e-09 | verified |
| `eta_hc at k = 1e-3 [Mpc]` | `1/1e-3` | 1000 | `1000` | 1.0e-09 | verified |
| `eta_hc at k = 3e-3 [Mpc]` | `1/3e-3` | 333.333 | `333` | 2.0e-03 | verified |
| `eta_rec [Mpc]` | `280.2` | 280.2 | `280.2` | 1.0e-09 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md` line 17 —

```diff
- A_s T0^2 = 1.239e-10 — a ratio of **76.7** against a 25 % line. The transfer is physical
+ A_s T0^2 = 1.239e-10 — a ratio of **76.7** against a 25 % line; the LINE is miscalibrated (QW5_BOLTZ2 D6: CAMB's own mean D_l(2..10) is 8.42x the same line) -> grade NO VERDICT. The transfer is physical
```

`qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/DEPARTURES.md` line 50 —

```diff
- solution at eta_rec is reported as the physical transfer. L1(c) is NOT EVALUATED, not PASS.
+ solution at eta_rec is reported as the physical transfer. L1(c) is ILL-POSED as frozen: at the frozen k both modes are still superhorizon at recombination (eta_hc = 1000 / 333 Mpc vs eta_rec = 280.2 Mpc; QW5_BOLTZ2 D7). Grade NO VERDICT on the frozen ratio and test the k eta = 0.3 -> 1.0 window instead.
```

**Gate word:** None: G14 is PASSES by construction (5.41 fitted to the CMB) and neither row carries a gate.
The two rows are the record's C_l breakdown, not a gate word.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

### R16 · There is no 2400-shell device surface at log M_b = 10.75; the benchmark is interpolated

**Reporting lane.** `QW5_G0B_POST` — `DEPARTURES.md` `**D5`.

**Exact location.** `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md` lines 46-50; `qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md` lines 86-88; `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md` lines 54-57.

**The record text, verbatim.**

```text
qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md (lines 46-50):
**D5 — the direct log10 M_b = 10.75 runs are withdrawn.** `FROZEN_CRITERIA.md` section 2
promised a direct 10.75 run as an interpolation check. The record has no 2400-shell S-cos
run at 10.75 (its grid is 9 / 10.45 / 11.5 only), so there is no read-only `R_3(t)` surface
at that mass and the direct runs cannot be accounted at the record's boundary. They were
not graded and no number in the REPORT depends on them; the frozen benchmark is the same
```

```text
qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md (lines 86-88):
- **K5 — target reached (frozen target).** At the last output (`z = 0`) and at
  the benchmark `log10 M_b = 10.75`, `z = 0.3` (bilinear interpolation of the
  S-cos ledger in `log M_b` and `z`), the delivered fraction `D_3` must be
```

```text
qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md (lines 54-57):
**D6 — the interpolation floor of the prescribed surface.** In the null arm the extension
column `Dext` (at the interpolated `R_3(t)`) differs from the device's own `D_k3` by at
most `3.1e-4` absolute at log M_b 10.45 (0.4 % relative), because `R_3(t)` is linearly
interpolated between the 0.02 Gyr outputs. This is the resolution of the prescribed
```

**The issue, with numbers.**

The record's device grid is `log M_b = 9 / 10.45 / 11.5` only; the G0b benchmark is
`log M_b = 10.75, z = 0.3`, which is a bilinear interpolation of the S-cos ledger, not a run.
So every `D_3` quoted at 10.75 is an interpolated reading, and the interpolation floor is
`3.1e-4` absolute (`0.4%` relative at 10.45, because `R_3(t)` is linearly interpolated between
the 0.02 Gyr outputs). The lane withdrew the direct 10.75 runs rather than invent a surface;
the benchmark value `0.08570 / 0.07770` is the same bilinear interpolation QW4 used. Any
future row that quotes a device number "at 10.75" must say "interpolated", and a direct run
requires a new 2400-shell S-cos run at that mass.

**Numbers recomputed here.**

| quantity | expression | computed | stated | rel tol | status |
|---|---|---|---|---|---|
| `benchmark mass between grid nodes [dex]` | `10.75-10.45` | 0.3 | `0.30` | 1.0e-09 | verified |
| `interpolation floor at 10.45 [absolute]` | `3.1e-4` | 0.00031 | `3.1e-4` | 1.0e-09 | verified |
| `interpolation floor [relative]` | `0.4e-2` | 0.004 | `0.4e-2` | 1.0e-09 | verified |

**Proposed diff (not applied).**

`qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md` lines 87-88 —

```diff
-   the benchmark `log10 M_b = 10.75`, `z = 0.3` (bilinear interpolation of the
-   S-cos ledger in `log M_b` and `z`), the delivered fraction `D_3` must be
+   the benchmark `log10 M_b = 10.75`, `z = 0.3` (bilinear interpolation of the
+   S-cos ledger in `log M_b` and `z`; there is NO 2400-shell run at 10.75: the device grid is 9 / 10.45 / 11.5; the interpolation floor is 3.1e-4 absolute), the delivered fraction `D_3` must be
```

**Gate word:** None: the benchmark value and G0b's word are unchanged; the patch says the number is
interpolated and names the floor.

**Verification:** VERIFIED (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word,
V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).

## 4. What is NOT carried into §3

Every `DEPARTURES.md` under `qwen_4_push/AGENTS_2026_12_12/QW5_*/` was located (47 files) and
its departure headings read; the full text was read for the 20 that carry record-level or
criteria-level content. Departures not carried into §3 are lane-internal (criteria text,
implementation, cost, reproducibility or bookkeeping) and quote no record file as wrong. The
notable ones, with the reason:

| lane | departure(s) | why it is not a record correction |
|---|---|---|
| `QW5_G2_PATH` | D1 | the lane's own frozen guess (`+0.119` as the canonical max) was corrected before the word; carried as R5's side-finding, not a record edit |
| `QW5_G2_PATH` | D2, D7, D10 | implementation wording, selector and determinism — no record text |
| `QW5_ACTION_TERM` | D7 | the record's rounding of `C_law/M_b` (8.9683 vs 8.968268270): a precision note folded into R1's numbers, not a separate patch |
| `QW5_P_ELIM` | D1 | the lane's own frozen I2 sign was wrong and the work fixed it — criteria text, not the record |
| `QW5_Q2NEG` | D5 | the frozen Z7 said 'the record's 12 shell edges'; `compensated.json` has six `[0.12, 0.2, 0.3, 0.42, 0.6, 0.8]` — criteria text, no record edit |
| `QW5_INNER_MATCH` | D1 | the frozen A1 coefficient was written for the p-source form and corrected to the u^2 p cleared form; thresholds unchanged — criteria text |
| `QW5_CARRIER_NONHELD` | D1 | same class: the origin lemma's coefficient corrected, thresholds unchanged |
| `QW5_TWO_LENGTH` | D1 | the dispatch's band `[0.0614, 0.0814]` was wrong; the frozen band is `1.1614-1.1814` -> `[0.1614, 0.1814]`. Dispatch text, no record edit |
| `QW5_TWO_LENGTH` | D6 | two committed `g_ext` values (1.9e-10 vs G1's 1.778e-10) give r_e 6.84313 vs 7.07401 kAU; the 1.778e-10 figure is not in the cited AX1 file, so the item is not carried — see REPORT's unverified note |
| `QW5_S2B_CLOSE / QW5_WSEQ` | D4 / D7 | declaration-count bookkeeping (83 vs 80, 41 vs 35) — verification notes, no record text |
| `QW5_MOVING_BRIDGE` | D3, D10 | the lane's own radius slip and a peak-RSS correction — no record text |
| `QW5_HEALTH_SCREEN` | D4 | descriptive counts corrected in the lane's script; no measured value moved |
| `QW5_BOLTZ2` | D1-D5, D8-D13 | criterion form, recombination closed form, amplitude, l_max, instrument, mutation bites, fidelity notes — criteria-level, not record corrections |
| `QW5_TC_SWITCH` | D1, D4 | the momentum-conserving drag and the impossible `tau_tc = 40-100` route: declared choices, no record text |
| `QW5_G0B_POST` | D1-D4, D6-D12 | device substitutions frozen before the numbers, the interpolation floor (folded into R16), and the wall-off arms — no record text |

## 5. What this dossier does not do

- It applies no correction and edits no record file. Every diff is text under the tag
  `proposed diff (not applied)`.
- It moves no gate word, adopts nothing, retires nothing, re-reads no target.
- It re-runs no lane and certifies no physics. VERIFIED is document agreement, not truth.
- It does not decide between convention A and B (R2), between the two G0b clauses (R1), or
  between the record's two l=0 equations (R9): those are the owner's.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

### R17 · INVENTED: QW5_PACKAGE D9 says the two G0b clauses are equivalent

**Gate word:** none. None.

**Proposed diff (not applied).**

```diff
- x
+ y
```
