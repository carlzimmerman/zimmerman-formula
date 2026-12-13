# QW5_SHORTTIME · SOURCES

Lane QW5_SHORTTIME, qwen_4_push wave 2026-12-12. Every record file read, with its commit pin.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings
never pooled.

## Briefs and status (read first)

| file | commit |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | shared wave brief (2026-12-11) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `4b2a2a98d8` (the dispatch line naming this lane) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` (dispatch record, cited by WAVE5_STATUS) |
| `qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md` | `4517c75aa0` (cited by WAVE5_STATUS) |

## The frozen step and its lane (READ-ONLY; nothing here is edited)

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/FROZEN_CRITERIA.md` | `343038b039` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/REPORT.md` | `c0e4fda0f3` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md` | `9d68ac45e1` (D10 added; documentation only) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/SOURCES.md` | `c0e4fda0f3` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/QW5Chain5Core.lean` | sha256 `b0c456a35bb6bdf210721668207cde70de4af25857c9767bc72fbe818f23f97e` (compiled from source here, UNCHANGED) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/QW5Chain5Fields.lean` | sha256 in `qw5st_anchors.out` (compiled from source here, UNCHANGED) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/QW5Chain5Cert.lean`, `QW5Chain5Moving.lean` | read for the lane's theorem set (`c0e4fda0f3`); not imported |

The lane reuses, from QW5_CHAIN5: the refined `MovingFields` and `ShortTimeCoupledSolution` defs (the
frozen statement itself), the printed `LocalMovingContinuationPrinted` for the departure record, and
the constraint's first-integral lemma `constraint_green` (A4, uniqueness). Nothing in QW5_CHAIN5 is
modified; the SHA-256 anchors before = after are in `qw5st_anchors.out`.

## The record's theory and carrier data (READ-ONLY)

| file | pin / sha256 |
|---|---|
| `astra_63_push/THEORY.md` (M1-M4, the action, the F[C,Q] reduction) | `fbb4b0d5be`; sha256 in `qw5st_anchors.out` |
| `astra_63_push/Bridge.lean` (the s-form H3 consumed by the certificate) | `a1c1173e52`; sha256 in `qw5st_anchors.out` |
| `astra_63_push/Unheld.lean` (the snapshot engine) | sha256 in `qw5st_anchors.out` |
| `astra_63_push/compensated.json` | read by the member script (shell edges, donor edges, Mb edges) |
| `astra_63_push/compensated_results.json` | read by the member script (RGK1 static rows) |
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py`, `rgk1_layout.npz` | the record's node machinery (M3 profile, xta, rM) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json` | `9db154b619` (the member's published pairs 118.899446 / 0.950967 / 0.079432) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md` | `c14d29ab66` / criteria `ce8ee48cb2` (the printed frozen signature and `C_u(u1)`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/scripts/qw5cm_member.py` | `c14d29ab66` (the charge/vfrac construction copied verbatim into `scripts/qw5st_member.py`) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/REPORT.md` | `f19121a4d0` (premise typology, cited only) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/REPORT.md` | `475a76640d` (signed law + force law, cited only) |
| `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` | the build-script pattern (copied and adjusted to repo depth `LANE/../../..`) |

## Toolchain

| item | value |
|---|---|
| Lean | 4.34.0-rc2 (`leanprover/lean4:v4.34.0-rc2`, `fable_independent_2026/lean_2026/lean-toolchain`) |
| Mathlib | `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`) |
| python | numpy 1.26.4, scipy 1.14.1, sympy 1.13.1 |

## Lane files (this lane writes nothing outside it)

`FROZEN_CRITERIA.md` (`ae8b2f94ef`, committed alone), `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`QW5ShortTimeType.lean`, `QW5ShortTimeGreen.lean`, `QW5ShortTimePicard.lean`, `twins/` (4 twins +
`twins/controls/` 4 controls), `scripts/qw5st_symbolic.py`, `scripts/qw5st_member.py`,
`scripts/build_qw5st.py`, captures `QW5ST_SYMBOLIC.out`, `QW5ST_MEMBER.out`, `qw5st_lean.out`,
`qw5st_axioms.out`, `qw5st_twins.out`, `qw5st_anchors.out`, `QW5_SHORTTIME_results.json`.
`_scratch/` (iteration helpers, probe scripts, the local olean cache, the build output) is NOT
committed.

No network was used. No number in this lane is fabricated: every one is printed by a committed script
from committed or read-only record inputs.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
