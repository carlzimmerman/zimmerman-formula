# QW8_WIRE_K12 — SOURCES

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12.
Information only: this lane adopts nothing and changes no gate word. kappa = 1/2, the share 5.41
and L* are FITTED; footings are never pooled.

Every record file this lane READ, with the commit that last touched it (pin) and the sha256 of the
bytes actually read (recorded in `qw8_anchors.out` by the build). All read-only: nothing outside
this lane is edited, and the anchors of the whole import closure are checked before = after the
build.

| record file (repo-relative) | commit pin | what this lane takes from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house rules: frozen-criteria-first, pathspec commits, Lean lanes' build discipline, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave 5 rules and the wave-5 termination line |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean` | `86b1dc83d7` | `TheoryOfGravity.certified` — the 25-conjunct conclusion copied VERBATIM, and `SymmetriserExists` / `StationaryMember`, imported not restated |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md` | `599dac6cf8` | the 9-premise count (3 fitted parameters + 6 propositions), the 25 conjuncts, the 26 axiom lines, the statement that `hSymmetriser` is consumed by no conjunct |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/build_qw6mc.py` | `86b1dc83d7` | the premise-count convention (`#check` prefix) and the conjunct register C1–C25 |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean` | `859575a2db` | `QW7D.symmetriser_record : SymmetriserExists`; `QW7D.k1Rec_value` (`1`), `QW7D.k2Rec_value` (`1/8`), `QW7D.Hrec_value` (`diag(1,8)`), `QW7D.Hrec_ne_one`, `QW7D.Hrec_posDef`, `QW7D.symmetriser_exists_of_pos` |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/REPORT.md` | `a9445dce7a` | the witnesses `k1 = 1`, `k2 = 1/8`, `H_red = diag(1, 8) != I`; "Taking only that drop at the master gives 9 -> 8"; the honest limit that `hbal` stays a premise |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12_QSLOT_results.json` | `859575a2db` | the JSON form of the same data (K12 constants and the premise-count statement) |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/FROZEN_CRITERIA.md` | `94b4657039` | Part A's frozen gates A1–A4 (the numbers this lane reuses, never moves) |
| `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/REPORT.md` | `bdad39f582` | why the V2 draft failed: (D1) vacuous at `k1 = k2 = 1`, `H = I`; the four gates; the 9 -> 13 count |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/scripts/QW5_J_Form.lean` | `84104fe09a` | `QW5JF.Hred_posDef`, `QW5JF.Hred_mul_Gred`, `kinG` — the record construction QW7D instantiates; compiled from source in this lane's closure |

## Pins of this lane's own work

| file | commit | content |
|---|---|---|
| `FROZEN_CRITERIA.md` | `61cfe5cd23` (ALONE, first) | the frozen question, gates G1–G7, twin expectations, words |
| everything else | the result commit | see REPORT §Files |

## Toolchain and build inputs (not record files, pinned for rerun)

| input | pin |
|---|---|
| Lean | `4.34.0-rc2`, commit `6a10ac8c22beadecabdbb0919c2b50214762f91d` |
| Mathlib | `85e3a25e006c` (`fable_independent_2026/lean_2026/lake-manifest.json`) |
| record lake build folder | `fable_independent_2026/lean_2026/.lake/build` — **OFF** `LEAN_PATH` |

No network was used. No file outside this lane was written; no record file was deleted; no
`index.lock` was touched (commits used a private `GIT_INDEX_FILE` and a CAS `update-ref`).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
