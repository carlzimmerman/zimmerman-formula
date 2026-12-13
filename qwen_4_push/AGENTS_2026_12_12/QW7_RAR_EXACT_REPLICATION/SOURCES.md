# QW7_RAR_EXACT_REPLICATION — SOURCES

Every record file this lane read, with the commit pin that last touched it. Nothing outside
this list was used; no file outside this lane was written.

## Briefs and wave instructions

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` (2026-12-11) | house rules, deliverable list, termination line, commit discipline |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` (2026-12-12) | wave termination line (`wave 2026-12-12`), verification-lane rules |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/REPORT.md` | `2824c23764` | sibling ALGEBRAIC-law arm: 0.150128/0.155131, the estimator split D1, the QX8-convention arm |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/ADDENDUM_ARM_B.md` | `2824c23764` | sibling's reproduction of the record's law arm (0.0540879/0.0537180) and its exact-field remark |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/scripts/rar_qx8_convention.py` | `2824c23764` | the sibling's independent implementation of the same convention (read for cross-check) |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/rar_qx8_convention.json` | `2824c23764` | sibling's exact arm-B numbers: S_can 0.05408751981305634, S_alt 0.05371794936526174 |

## The record lane being replicated (QX8, read-only)

| file | pin | used for |
|---|---|---|
| `closure_2026_11_06/QX8_sparc_exact_field/FROZEN_CRITERIA.md` | `8ad4e65ea3` (2026-11-06) | the frozen convention: sample, mask, weights, U grid, U_b = 1.4 U_d, line, controls K4/K5/K7, MUTATE M1 |
| `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` | `3ba7c78ce6` (2026-11-06) | read ONLY to learn the recorded baryon-model implementation and the meaning of the stored `T`; this lane's driver/grader is its own code |
| `closure_2026_11_06/QX8_sparc_exact_field/README.md` | `3ba7c78ce6` | the record's result table (0.0560 @ 0.58 / 0.0558 @ 0.52), the disclosed NNLS condition fix, K5 0.0032/0.0033 |
| `closure_2026_11_06/QX8_sparc_exact_field/qx8.json` | `3ba7c78ce6` | committed numbers used as targets: law 0.05408747413646312 / 0.05371797229149055, exact 0.05604651300949609 / 0.05582588353469019, newton 0.25282211036962626, K4 0.03354037184183938, K5 0.0032391483281469548, K6 0.0004032362991974736, nneg 45 |
| `closure_2026_11_06/QX8_sparc_exact_field/qx8.out` | `3ba7c78ce6` | the same numbers as printed (checks the JSON is the committed capture) |
| `closure_2026_11_06/QX8_sparc_exact_field/parts/{canonical,alt}/NNN.npz` (350 files) | `3ba7c78ce6` | the committed per-galaxy solutions: `T` at the five U nodes, `k4`, solver residuals; the ONLY input to E-1 |

## Solver library (imported read-only, as the brief directs)

| file | pin | used for |
|---|---|---|
| `closure_2026_11_06/QX4_udg/aqual.py` | `beabff85b5` (2026-11-06) | `Grid`, `assemble`, `solve`, `a0_kpc`, `G`, and the plane-row gradient convention for `V_c^2` (`midplane_vc`) |

## Data

| file | pin | used for |
|---|---|---|
| `real_research/data/sparc_data/*_rotmod.dat` (175 files) | `ef2e78c73d` (2026-06-03, the data commit) | R, Vobs, eV, Vgas, Vdisk, Vbul, SBdisk |
| `real_research/data/SPARC_Lelli2016c.mrt` | `ef2e78c73d` | Rdisk (for z_d), SBeff/Vflat (reported only), and the galaxy table |

## Not used

- No network, no external data, no RC100 CSV (the record's flagship grader never used it).
- No sibling lane's numbers were used as inputs; QW7_RAR_EVIDENCE appears only as the E-4
  comparison target and as a cross-check of the law arm.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
