# DR4LED1: the Gaia DR4 results ledger

Written 2026-12-02, release day, before any Gaia DR4 data row was received by this record. Built and tested only on the
DR3 dry-run outputs, the DR3 Milky Way rehearsals and synthetic captures. It registers nothing, scores nothing and
changes no frozen file. kappa = 1/2 FITTED; footings never pooled; a Newton-side result is "survives", never
"confirmed"; DR3 numbers are code-path tests, never results.

## What it is

When the release outputs exist, every one of the 75 registered rows of `closure_2026_12_02/DR4TL1_master_task_list/TASKS.md`
must be reported, in its ranked order, with its frozen wording, and none skipped. The ledger does that mechanically:

- `ledger_spec.json`: one entry per row (all 75, TASKS.md order). For each: where its value comes from (a file pattern
  with `{rel}` and the token per mode, plus the key path or the line pattern; or a captured stdout passed by argument;
  or "by hand"; or a status sentence); the label vocabulary the row may print, copied verbatim from the scorer, with file
  and line; the fixed sentences the record requires beside it, each cited and tagged `verbatim` or `condensed from the
  cited lines (read them)`; the by-hand items; and, where two files disagree, a `needs_lead` block with both readings.
- `ledger_fill.py`: reads the spec and a results folder (plus optional captures) and writes `LEDGER_<tag>.md` and
  `LEDGER_<tag>.json`. For every row: the value(s) per footing exactly as the source gives them (JSON numbers kept as
  their source text), the label exactly as printed, the required sentences, and a state: FILLED, WAITING (a source
  file absent), BY HAND (no script produces it), STATUS ONLY (nothing to compute), PARSE FAILED (a source present but
  its key or line missing), VOCAB FAIL (a printed label not in the spec's verbatim list). It computes no statistic,
  derives no label, never pools the footings. The one rule it applies is Amendment 20's quoting gate: the `[aniso]` line
  is shown only where the same footing's `[A20]` line reads MEASURABLE, else the word `NOT QUOTED` (amdt14_distances.py
  line 90). Exit 1 if any row is PARSE FAILED or VOCAB FAIL. Standard library only, no module of the record imported,
  sockets disabled, run with `python3 -I -B`. It refuses to write into the results folder or into
  `release_2026_12_02/`, and shows no absolute path (repo-relative, `<results>/...` or `<--arg>/name`).
- `test_ledger_dr3.py` and its outputs (below), and the DR3 ledger `LEDGER_DR3_DRY_RUN_NON_SCORING.md / .json`, headed
  as a code-path rehearsal, evidence for nothing.

## The command on release outputs (read-only on the release folder; the ledger is written here)

```
python3 -I -B closure_2026_12_02/DR4LED1_result_ledger/ledger_fill.py \
  --results dr4_push_2026_11_05/DP3_release_day/release_2026_12_02 --rel dr4 \
  --tag DR4_<YYYYMMDD>_<HHMM>UTC --out-dir closure_2026_12_02/DR4LED1_result_ledger \
  --spm1-report closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/spm1_dr4_report.out \
  --smf1-json <OUT>/sb1_dr4_mwb1.json \
  --mwb1-out <capture of mwb1_score.py --score <OUT>/sb1_dr4_mwb1.json> \
  --lfl1-out <capture of lfl1_score.py --score <OUT>/sb1_dr4_mwb1.json> \
  [--mwb1-random-out F] [--lfl1-random-out F] [--sb1-single-out <work copy>/sb1_dr4.out] \
  [--branch-out F] [--stopped-out F] [--vet1-out F]
```

Defaults when not given: `--r-json` = `campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr4_results.json`
(G14 writes it there, not in the release folder); `--g14-out` = `<results>/G14_cfg816_r_dr4.out`; `--sb1-json` /
`--sb1-out` = `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr4.json / .out`. Every other source is read from the
results folder under the names the wrapper writes (`dr4_release_day.sh` lines 223-293; note
`nss_off_fallback_counts.out` carries no `dr4` token). The ledger can be rerun at any time as outputs arrive: absent
files read WAITING. `mwb1_score.py` and `lfl1_score.py` write no file under `--score`, so their stdout must be captured
to a file (for example with `tee`) by whoever runs them; the same holds for `dr4br1_name.py`, `dr4lp1_name_stopped.py`
and `vet1_rows.py`.

## Rehearsal on DR3 (NON-SCORING)

`python3 -I -B closure_2026_12_02/DR4LED1_result_ledger/test_ledger_dr3.py` copies 11 dry-run files and 10 rehearsal
files to a temporary folder and runs the filler there with tag `DR3_DRY_RUN_NON_SCORING`.

- Row states: FILLED 30, WAITING 3 (W7 VET1 on DR4, MW17 the A2.7 variant, MW18 the random-only scoring: no DR3 output
  of those forms exists), BY HAND 5, STATUS ONLY 37, PARSE FAILED 0, VOCAB FAIL 0.
- `test_ledger_dr3.out`: ALL PASS. 75 ids once each, in order (JSON and markdown); every fillable row FILLED; 259 values
  re-read from the copies by the test's own code and equal; spot checks by a second method (S1 label, W1 Delta-bar,
  P9 CFG816's label, MW21 LFL1 labels); every label in the verbatim vocabulary; no label holds "confirmed"; each footing
  on its own field and table line, every canonical field with its alt twin; header says NON-SCORING; no home path.
  C10 runs the filler in `dr4` mode on synthetic captures written in the DR4-only print formats (zero numbers, id
  "SYNTHETIC FORMAT TEST, NOT DATA"; nothing of it is kept): the `mwb1_score.py --score` JSON lines, the
  `lfl1_score.py --score` "COMMON:" line, the `dr4br1_name.py` normal-mode line, and the Amendment 20 gate both ways.
- Twin (a) `test_ledger_dr3_MUTATE1.out`: `canonical.delta_bar` deleted from the copied sigma_sys JSON: W1 reads
  PARSE FAILED, the filler exits 1, the test FAILS. Bites.
- Twin (b) `test_ledger_dr3_MUTATE2.out`: the canonical `LABEL: UNDECIDED` of the copied outcome map changed to
  `LABEL: confirmed`: S1 and S2 read VOCAB FAIL, the filler exits 1, the test's own vocabulary check fails. Bites.

DR3 mapping (spec `rel_token`, stated because it is a choice): the wide-binary O9 rows read the extract-builder build
and the outcome map D8c (`outcome_map_dr3_dryrun_seedmean.out`, the release path with the seed-mean entry, which scored
the extract-builder log); the DR4 primary build is cones-literal (D7 N9). The Milky Way rows read the
`--dr3-rehearsal` outputs of MWB1 and LFL1, whose format differs from `--score` for MWB1 (spec `by_rel`).

## Rows that stay BY HAND, and what each needs

Rows with no script output at all (state BY HAND):
- S7, S8, S10: the Q7 sentence each (runbook lines 104-107); supported by the catalog fit lines; needs the O9 gamma-hat.
- W9: the A17(c) cut-12 report and the SELECT DISTINCT check of resolved-pair type strings; needs the G5 id files and
  the G6 / G8 A17 reports.
- W10: the reported sample variants (A15(c), A16(a), A16(b) and its three counts, the four cut-12 readings); run after
  G8 by hand or recorded as not run.

By-hand items inside rows the ledger fills: S1 (the section 1.5 stability sentence; the R sentence from P9); P5 / P8
(stability requirements from the pipeline log, G10 ladder shifts and the rung); S5 (optional FN6 test, information);
W4 (dp8_sepbins.py on the NSS-off rung, then dr4br1_name.py); W8 (A18(c) confirmation sweep not in the wrapper); W7
(owner GOs and V1's reading); MW15 (A2.6 counts in SB1's own DR4 bins, DR4MWA R8; finite check of `sb1_dr4.json`;
information lines of DR4MWA R1 / R4); MW19 (archive retries as transport); MW1-MW5 (on DR4 the data values: `--score`
prints labels only; LFL1's label beside); MW21 / MW22 ("self-built only" added by hand, DR4MWA R5; the parameter
counts; 30-60 kpc rows need a published analysis).

## Rows marked NEEDS LEAD (both readings are in the spec, with citations; the ledger does not choose)

- MW1-MW5: the qualifier a P2 label carries while the window is open (decision 11-25 section 2 "self-built only; not
  independent of the theory's author" at window close; LFL1 criteria line 67 "self-built only"; DR4MWA R6: no frozen
  word; owner decision 7); and the runbook's template line "No Milky Way row is scored for the adopted theory (Q9)"
  (lines 108-109, 131-132), which decision 11-24b line 7 reverses for these rows. MW1 also: the P2 radial range (11-24b
  section 2, 5-27 kpc, against mwb1_score.py's 5-60 kpc).
- MW21, MW22: what LFL1 can read inside 27 kpc (LFL1 RESULT section 3 and decision 11-28b as deposited, against the
  DR4LFC1 correction; the deposit correction is the owner's act).
- W9: GO G5 (`OWNER_APPROVAL_DR4.md` line 17) names the six Amendment 17 tables; decision 12-02b counts sixteen
  (owner decision 1).

## What could not be wired

- MWB1 under `--score` prints only the labels (per analysis as JSON, then COMMON); no chi-squared, slope or V value
  reaches stdout (mwb1_score.py lines 363-371), so the DR4 ledger carries the P2 labels but not the numbers.
- The `[aniso]` lines live only in `pipeline_dr4.log`, which is git-ignored; `pipeline_dr4_fitlines.out` (the
  committed copy, wrapper line 224) does not contain them. The ledger reads the local log.
- `G14_cfg816_r_dr4.out`, `sigma_sys_dr4.out` and `sepbins_dr4.out` are read under the names the wrapper and the
  scripts write; only the DR3 analogues were seen.
- VET1 has no DR4-form output and its RESULT says no VET1 row is printed on DR4 yet; its parser was not exercised on
  a DR4 capture. The stopped-chain tool and the branch tool were exercised on their committed self-test DR3 code-path
  lines; the branch tool's normal-mode line only synthetically (C10).
- No DR3 output exists for the A2.7 variant (MW17) or the random-only scoring (MW18); those rows are untested beyond
  WAITING.
- The ledger does not compare CFG816's own R label with the outcome map's word; both are shown and the Q3 sentence is
  carried.
