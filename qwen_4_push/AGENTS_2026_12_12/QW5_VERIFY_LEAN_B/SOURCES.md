# QW5_VERIFY_LEAN_B — sources read (every record file, with commit pin)

Commit pins are `git log -1 -- <path>` at the time of the audit (worktree clean for every
path below; `git status -- qwen_4_push/AGENTS_2026_12_11/ astra_63_push/` showed no
modification in any audited file). Read-only: nothing in this list was edited.

## Dispatch and protocol

| file | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 (2026-12-11) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | 6dfecff195 (2026-12-12) |

## Audited lanes (folder pin = last commit touching the folder)

Read in each folder: `REPORT.md`, `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `SOURCES.md`,
`*_results.json`, the build script (`build_*.py`), every `*.lean` source, every
`twins/*.lean` and `twins/controls/*.lean`, and the committed captures
(`*_build.out`, `*_axioms.out`, `*_twins.out`, `*_anchors.out`, `qw4_covariant_*.out`).

| lane | folder pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_11/QW4_S12D_HELD` | 11cd3d9e4f (2026-12-11) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_ELV1_CENTER` | 56d18580ee (2026-12-12) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_B7_NOVIKRUSAL` | 100cd7b5c3 (2026-12-12) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_GAMMA_LIMIT` | 57f948d118 (2026-12-12) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST` | df14a818f8 (2026-12-11) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD` | 89f8dce588 (2026-12-11) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION` | ecb6820c07 (2026-12-11) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES` | e4cbd3dcf3 (2026-12-12) |

## Bridge scope (owner-extended, FROZEN_CRITERIA.md §10)

| file | pin |
|---|---|
| `astra_63_push/Bridge.lean` | a1c1173e52 (2026-12-12) |
| `astra_63_push/check_bridge.sh` | a1c1173e52 (2026-12-12) |
| `astra_63_push/bridge_examples.py` | a1c1173e52 (2026-12-12) |
| `astra_63_push/Unheld.lean` | fbb4b0d5be (2026-12-11) |
| `astra_63_push/Moving.lean` | d8af70267a (2026-12-11) |
| `astra_63_push/Supply.lean` (citation, CARRIER_BUILD K3) | 74fbabafbb (2026-12-11) |
| `closure_2026_12_10/FDP1_field_depletion_cost/A2/FDP1A2.lean` (citation) | 3d321cf948 (2026-12-10) |

## Toolchain (fixed by the record Lake project, not assumed)

| file | pin / value |
|---|---|
| `fable_independent_2026/lean_2026/lean-toolchain` | f5265e3daa (2026-09-09), `leanprover/lean4:v4.34.0-rc2` |
| `fable_independent_2026/lean_2026/lake-manifest.json` | 358768f02a (2026-09-13), mathlib `85e3a25e006c35636f0e53b0e9296caca2685bc0` |

## Record modules compiled from source by the lanes' own build scripts

These are read by the Lean compiler only (never edited). They are listed so the import
closure each lane claims can be checked against the rerun:

- S12D_HELD: none (Mathlib only).
- ELV1_CENTER: ELV1.{Variation3, FormB3, Nulls3, Domain3, Wave4, Hardy3, Galaxy5, Energy4,
  Morawetz4, Slice5, Slice6, IdentityG5, Smooth5, Integrate5, Window6, NoGo5, Witness6,
  Grow7}, DRV1.Law (19).
- B7_NOVIKRUSAL: BHS1.H.Covariant, BHS1.H.Bifurcation (2).
- GAMMA_LIMIT: ELV1.Variation3, ELV1.FormB3, DRV1.Law, DRV1.Lattice (4).
- HEALTH_CONST: DRV1.{Law, Field, Scale, Phantom, Lensing, Solar, Cosmo, Spine, Health, PPN,
  Disc, Perturb, PNDerive, Scalar} (14).
- MOVING_ACTION: `astra_63_push/Unheld.lean`, `astra_63_push/Moving.lean` (2).
- A1_CENTRES: BHS1.Covariant, BHS1.Variations (2).
- Bridge: `astra_63_push/Unheld.lean` (1), then `Bridge.lean`.

## This lane's own artefacts

`FROZEN_CRITERIA.md` (commits 0bd2ea515d, then the §10 addendum 0efb9beff2),
`V5_rerun.sh`, `V5_stage.py`, `V5_collect.py`, `V5_audit.py`, `verify_results.json`,
`V5_*.out` captures, `VERIFY_REPORT.md`, `DEPARTURES.md`, this file.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
