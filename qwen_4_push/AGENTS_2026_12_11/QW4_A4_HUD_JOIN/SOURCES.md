# QW4_A4_HUD_JOIN SOURCES

Every record file read for this lane, with its commit pin and the sha256 the run checks where the file is a frozen
input. Read-only: nothing in this list was edited. "untracked" means the file exists in the working tree but has no
commit; its sha256 is then the only pin, and it is the value SEAL.md itself publishes.

## Pinned inputs (sha256 checked at run start; a mismatch stops the run)

| file | commit | sha256 (16) | what was read |
|---|---|---|---|
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv | cbee4e17e7 | 6bc28f77ac26598d | `galaxy`, `footing`, `graded` only |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/PREDICTION.md | cbee4e17e7 | 9ca24e1f453c1de8 | grading rule, input provenance, the frozen V_flat definition |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/leisman2017_table1_mrt.txt | untracked | a5a1926664b5330d | fixed-width `AGCID`, `RAdeg`, `DEdeg` only |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/janowiecki2019_tableA_rows.tex | untracked | afde37c4cfa2863e | the two `HUDs-` rows: AGC, RA, Dec (sexagesimal) |
| closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv | cbee4e17e7 | 7bcd6853fd230221 | `name`, `set` only |
| closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv | ee951d7590 | 21ecdaebf28a2435 | `name` only |
| closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md | 49ccb0a895 | c48dd9b848c43a31 | the frozen estimator, line, corner rule, words |
| closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md | ee951d7590 | b97c2f7a8e81351d | the 105-HUD and FRIDA-leg numbers cited (not recomputed) |
| real_research/data/alfalfa_huds_leisman2017.tsv | f33d4e86a9 | b07be422ab7df813 | `AGC`, `RAJ2000`, `DEJ2000` only (VizieR J/ApJ/842/133 Table 1) |
| closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv | a9074ec9ac | d6e8009349d3b686 | `name`, `kind` only (cross-check) |

Two of the ten are untracked in the working tree: the whole `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/inputs/`
directory has no commit. Both sha256 values above match SEAL.md's own table byte for byte
(`closure_2026_11_19/FRD1_frida_udg_sealed_prediction/SEAL.md`, commit cbee4e17e7), so the positions used here are the
sealed ones even though they carry no commit pin. This is recorded rather than repaired: committing another lane's
untracked inputs is not this lane's business.

## Read for context (no number of this lane depends on them; all read-only)

| file | commit | what it supplied |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 | the wave rules |
| qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md | 2e87fa3096 | question A4 |
| closure_2026_11_19/FRD1_frida_udg_sealed_prediction/SEAL.md | cbee4e17e7 | the sealed sha256 of the FRD1 inputs |
| closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py | cbee4e17e7 | `S_INC_HUD = 0.27` (line 27) for the power floor |
| closure_2026_12_09/RAW10_g10c_raw_hi/RESULT.md | a9074ec9ac | RAW10's 91-row HUD rebuild, the current G10c row set |
| closure_2026_12_09/ORI1_orientation_free_g10c/RESULT.md | 0442c7522e | the orientation arm of G10c |
| closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/FROZEN_CRITERIA.md | 834b1aa056 | the radius convention (3 r_h vs R_HI) behind the estimator |
| closure_2026_12_10/FXG10_g10c_fix/RESULT.md | f1d3dfecb3 | the G10c verdict file: NO ROUTE, the tally, the arm table |
| closure_2026_12_10/GPB1_g10c_pair_b/RESULT.md | 288c50638c | gap pair B (data-side arm) |
| closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md | e2ea58155d | the frozen G10c row wording |
| closure_2026_12_07/CLX1_closure_ledger/SCORECARD_RECONCILIATION_DRAFT.md | 1bd95db7f7 | the G-5 / G10c line |
| closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md | 8986a04b75 | G10c as the carrier of G10 after 12-08a |
| astra_63_push/AUDIT.md | 24b957ae51 | section G10c: the zero-ID-overlap finding and the remedy this lane executes |
| astra_63_push/CLOSURE.md | 6d19b7f2a9 | the G10c row of the closure plan |
| astra_63_push/README.md | 1046e82969 | the same, in one line |
| closure_2026_12_11/GCW1_gravity_certificate_witness/TRUSTED_BASE.md | c8f37bcc82 | the current tally line |

## Files this lane created (all under qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/)

- `FROZEN_CRITERIA.md` (committed alone, d7b4da9e38)
- `join_qw4_a4.py`, `DEPARTURES.md`, `SOURCES.md` (second commit, before the final run)
- `join_qw4_a4.out`, `join_qw4_a4_mutate.out`, `QW4_A4_HUD_JOIN_results.json`, `QW4_A4_HUD_JOIN_mutate.json`,
  `REPORT.md` (result commit)
- `_scratch/` holds the run logs and the hash scratch file; it is not committed.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
