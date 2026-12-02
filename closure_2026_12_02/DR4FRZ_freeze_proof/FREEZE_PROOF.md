# DR4FRZ: freeze proof for the Gaia DR4 registrations

Written 2026-12-02, after ESA's Gaia DR4 release (2026-12-02 11:00 UTC). This is a provenance check only. It
makes no statement about any theory. Every number below comes from `freeze_proof.py` (run with
`python3 -I -B closure_2026_12_02/DR4FRZ_freeze_proof/freeze_proof.py --zenodo`), whose full log is
`freeze_proof.out` and whose per-file record is `freeze_proof.json`. The Zenodo fields used (no creator names) are
in `zenodo_records.json`. The script imports no module of the record and ran no script of the record.

State checked: local HEAD 04d686d58b, origin/main 6f4b6cf510 (after one `git fetch origin`).

## Part 1: the frozen set (137 files)

Inventory: the 30 files pinned in the `HASHES` block of `dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh`;
`PREREGISTRATION_DR4.md` and `AMENDMENT1_HASH.txt` to `AMENDMENT22_HASH.txt`; every `OWNER_DECISION_*.md` and
`NOTE_*.md` in `prep_2026/gaia_dr4_prep/` and the 2026-10-21 kill-line decision; every `FROZEN_CRITERIA*.md`,
`AMENDMENT_A*.md`, `GATE_SEAL.md`, `SEALED_*`, `SEAL_CRITERIA.md`, `PREDICTIONS*`, `TEMPLATES_SHA256.txt` and
`DRAFT_NOT_FILED.md` in the 24 DR4 lanes named in the task; 27 scorers and release-path files; and every file
that one of those texts pins by a stated sha256.

| class | files |
|---|---|
| FROZEN BEFORE RELEASE (last origin commit before 11:00 UTC, origin blob = local blob = working copy) | 131 |
| CHANGED AFTER RELEASE | 6 |
| NOT ON ORIGIN | 0 |
| HASH MISMATCH | 0 |
| working copy differs from commit | 0 |

Stated-hash pins: 54 pins found in the record's own text (the 30 `HASHES` lines, the three `SEALED_*.sha256`
files, the two `PREDICTIONS_HASH.txt`, `TEMPLATES_SHA256.txt`, the seven `GATE_SEAL.md` lines, the
`lfl1_score.py` pin table, and eight prose pins: MWB1 criteria lines 12-13 and `mwb1_score.py` lines 28-29, SMF1
criteria line 36 (`mwb1_score.py` = 661cc415...), SB1 `AMENDMENT_A2.md` line 137 (`sb1_curve_a2.py` =
4b431be2...) and line 16 (`sb1_curve.py`), CFG816's ID notes (`FROZEN_CRITERIA.md` = 558e03f0...),
`vet1_rows.py` `PIPE_SHA`, and Amendment 22's "after" digest). All 54 match the files today; none is
unresolved.

### The six files changed after the release

All six are new files or a recorded departure, committed on release day between 12:24 and 13:14 UTC. None is a
frozen criterion, prediction, seal or pinned file.

| file | origin commit (UTC-5) | what |
|---|---|---|
| `dr4_push_2026_11_05/DP5_dr4_fetchers/fetch_nss_dr4.py` | dff91090ff 07:24 | **existing file edited** (15 lines added, 4 removed): DP5 departure D1, the fetcher no longer selects `solution_type` for three diagnostic tables. It now differs from the copy deposited in DR4REC1 v1.0 (Zenodo 2026-11-15). It is not in the `HASHES` block. Recorded in `DP5_dr4_fetchers/DEPARTURES.md`. |
| `closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py` | 4161fa4e66 07:43 | new file (358 lines), VET1 code written after the release (its criteria were frozen 2026-12-01) |
| `closure_2026_12_01/VET1_dr4_information_vetoes/vet1_fetch.py` | 4161fa4e66 07:43 | new file (175 lines) |
| `closure_2026_12_01/VET1_dr4_information_vetoes/vet1_spec_dr4.json` | 4161fa4e66 07:43 | new file (52 lines) |
| `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02_DR4_CUT12_RELEASE_TABLES.md` | 3acb8e590d 08:13 | new owner decision (64 lines), placement of release-time NSS tables |
| `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02b_DR4_CUT12_ADDENDUM.md` | 6f4b6cf510 08:14 | new owner decision (39 lines), addendum to the above |

### Amendment chain of `PREREGISTRATION_DR4.md`

- Amendments 11 to 22 record before and after digests; all eleven links hold (each "after" equals the next
  "before").
- Amendments 1 to 3 and 5 to 10 record only an "after" digest. Each of those digests was found as an actual
  version of the file in origin/main history, in order (first appearances 2026-07-27 to 2026-08-13).
- Amendment 22's "after" digest (20677265...) equals the file today, and its first appearance on origin is
  a553a4a663 (2026-10-15). The file has not changed since.
- **Amendment 4 gap (recorded by the record itself):** no post-Amendment-4 digest was stamped. The history
  shows two versions between Amendment 3 and Amendments 5/6, both committed 2026-07-31 and both on origin:
  545d42c5... (d0a0023a61, 08:24 UTC-4, the Amendment 4 filing) and 5edcd04e... (0ef07cd1ce, 08:38 UTC-4, 14
  minutes later, which rewrote Amendment 4's paragraph (g): 27 lines added, 1 removed). No amendment file
  records either digest. Both are recoverable from public git history and both predate the release by four
  months, but the second edit has no hash stamp of its own.
- The original pre-Amendment-1 version (f617640aeb, 2026-07-16) is likewise not stamped by any amendment file.

## Part 2: the Zenodo deposits

All 16 records were read from the public Zenodo API (anonymous GET, status 200 each). "Created" is Zenodo's own
`created` timestamp (UTC).

| deposit | DOI | Zenodo created (UTC) | before release | files: publish-time md5 = Zenodo md5 = local copy |
|---|---|---|---|---|
| DR4REC1 v1.0 (pre-data record) | 10.5281/zenodo.24248715 | 2026-11-15 15:02:49 | yes | 2 of 2 |
| DR4REC1 v1.1 (seed-mean fallback) | 10.5281/zenodo.24517096 | 2026-11-24 22:39:09 | yes | 4 of 4 |
| DR4OC1 v1.0 (outcome-complete registration) | 10.5281/zenodo.24540577 | 2026-11-25 18:21:39 | yes | 2 of 2 |
| DR4OC1 v1.1 (SB1 A2, last pre-data items) | 10.5281/zenodo.24640777 | 2026-11-29 02:23:26 | yes | 11 of 11 |
| DR4OC1 v1.2 (LFL1 like-for-like) | 10.5281/zenodo.24641587 | 2026-11-29 03:26:40 | yes | 14 of 14 |
| SBP1 v1.0 (Milky Way seal) | 10.5281/zenodo.24547878 | 2026-11-26 02:51:03 | yes | 2 of 2 |
| SBP1 v1.1 | 10.5281/zenodo.24548133 | 2026-11-26 03:11:05 | yes | 4 of 4 (2 inherited, checked against Zenodo only) |
| SBP1 v1.2 | 10.5281/zenodo.24548465 | 2026-11-26 03:33:12 | yes | 6 of 6 (4 inherited, checked against Zenodo only) |

Archive contents (each zip read in memory, every member against its manifest sha256, then every manifest entry
against the repository file today):

| archive | entries | members = manifest | repository today = archived copy |
|---|---|---|---|
| DR4REC1 v1.0 zip | 1002 | all | 997; differ 5: `STANDING.md` (a living file), three DR4DS1 audit files (edited 2026-11-15 15:18 UTC, about 15 minutes after the deposit, pre-release), and `fetch_nss_dr4.py` (departure D1, after release) |
| DR4OC1 v1.0 zip | 53 | all | 52; differs 1: `DR4OC1.zenodo.json` (its "deposited" block was written after publishing) |
| DR4OC1 v1.2 `LFL1_lane_2026.zip` | 12 | all | 12 |
| SBP1 v1.0 / v1.1 / v1.2 zips | 31 / 49 / 61 | all | all but the version's own `.zenodo.json` (same reason) |

Of the 137 inventory files, 117 sit inside at least one deposited archive and 116 equal their latest archived
copy today; the exception is `fetch_nss_dr4.py`. Six more inventory files were deposited as loose files and
match Zenodo's md5: `SB1 AMENDMENT_A2.md`, `sb1_curve_a2.py`, `sb1_a2_check.py`, `dr4lp1_name_stopped.py` and
the owner decisions of 2026-11-28 and 2026-11-28b.

Earlier deposits that README.md or STANDING.md mention on a DR4 or Gaia line (all created before the release):
21702746 (2026-07-30, cubic wide-binary gate law v4), 21937976 (2026-08-14, DR4 target under a local a0),
21966646 (2026-08-16, Oort cloud and DR4), 22559892 and 22563139 (2026-09-07), 22699828 (2026-09-11),
23142564 (2026-10-04, PAPER35, the Newtonian wide-binary prediction) and 24249046 (2026-11-15, PAPER72 v1.7).
These do not hold the DR4 scoring files. Several of their files have no identical copy in the repository
today: `WB_CUBIC_GATE_LAW.pdf` and `.md` and `mi_dcac_branch_settled_2026.py` (21702746), `PAPER6...tex`,
`PAPER7...pdf` and `.tex`, and the PAPER72 v1.7 pdf and supplement zip. For those, the Zenodo copy is the
registered version; the local files were edited or superseded later.

## Part 3: what this shows and what it does not

**Covered by a pre-release Zenodo timestamp, with identical bytes:** the 30 `HASHES`-pinned files, the
preregistration (at Amendment 22), the amendment files, the owner decisions up to 2026-11-25, the CFG553 / CFG740
/ CQ2 / CW1 / FN6 / S3 / D2 seals and criteria, the DP1-DP8 criteria, MWB1 (criteria, A1, `mwb1_score.py`), SB1
(criteria, A1, A2, gate seal, `sb1_curve.py`, `sb1_curve_a2.py`), DR4BR1 (criteria, A1-A3, templates),
`dr4_outcome_map.py` and the release-day wrapper, LFL1 (criteria, `lfl1_score.py`), the SBP1 LCDM inputs, and
the owner decisions of 2026-11-28 and 2026-11-28b: 122 inventory files in all (116 inside archives, 6 as loose files).

**Covered only by git history on the public repository (pushed with commit dates before the release, no
deposit):** SPM1 `FROZEN_CRITERIA.md`, `spm1_fetch_pm.py` and `spm1_t2_curve_check.py` (2026-12-01);
SMF1 `FROZEN_CRITERIA.md` and `smf1_build.py` (2026-12-01); VET1 `FROZEN_CRITERIA.md` (2026-12-01 18:46 UTC);
`DP3_release_day/OWNER_APPROVAL_DR4.md` (the GO lines, last change 2026-12-01 17:48 UTC);
`OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md` (2026-12-02 03:09 UTC); and DR4LP1's
`DRAFT_NOT_FILED.md`. Git commit dates are set by whoever makes the commit, and origin/main is built by
replaying local commits, so git alone is not third-party proof of when these existed. The GitHub push time was
not checked (it would need a call this run was not allowed to make).

**Covered only locally:** none. Every inventory file is on origin/main with a blob identical to the local copy.

**Gaps and mismatches found:**
1. `fetch_nss_dr4.py` was edited after the release (departure D1) and no longer matches its DR4REC1 deposit. It
   is outside the 30-file `HASHES` pin, and the departure is recorded, but the release-day run of that fetcher
   uses code that was not frozen.
2. The Amendment 4 digest gap: two unstamped versions of the preregistration on 2026-07-31, the second a
   rewrite of Amendment 4(g) fourteen minutes after filing. Public history holds both.
3. The pre-Amendment-1 original has no stamped digest.
4. Scorers and release-path files with no stated hash anywhere: `OWNER_APPROVAL_DR4.md`, `spm1_fetch_pm.py`,
   `spm1_t2_curve_check.py`, `smf1_build.py`, and the three post-release VET1 files. The SMF1 and SPM1 scripts
   are fixed only by git.
5. The DR4DS1 audit files changed about 15 minutes after DR4REC1 v1.0 was deposited (pre-release, not in the frozen
   set); the archive holds the earlier copy.

**Decided or written on or after release day, not pre-data registrations:** the six files in the table in Part
1; `DP5_dr4_fetchers/DEPARTURES.md` (D1) and the D1 test files; VET1's
`NOTE_2026-12-02_RV_PVALUE_COLUMN.md` (12:12 UTC, before any VET1 data, by its own account), `DEPARTURES.md`,
`RESULT.md`, `NEEDS_GO.md`, tests and docs manifest; the DR4G1A audit and the DR4LIT1 scan in
`closure_2026_12_02/`; and the two owner decisions of 2026-12-02 on cut 12. The last line added to
`OWNER_APPROVAL_DR4.md` (GO G14) is dated 2026-12-01 17:48 UTC, before the release.
`OWNER_DECISION_2026-12-01_DR4_NSS_OFF_RUNG_NOT_BUILT.md` was committed at 03:09 UTC on 2026-12-02, eight hours
before the release, and has no Zenodo deposit.

## Network requests made

One `git fetch origin`, and 16 anonymous `GET https://zenodo.org/api/records/<id>` requests, 3 seconds apart,
2026-12-02 13:31:40 to 13:32:34 UTC, all status 200, no retries, no Authorization header, User-Agent
`provenance-check/1.0`. The ids were 24248715, 24517096, 24540577, 24640777, 24641587, 24547878, 24548133,
24548465, 21702746, 21937976, 21966646, 22559892, 22563139, 22699828, 23142564 and 24249046.
