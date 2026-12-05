# WBN1: "Gaia DR4 wide binaries, day three" (kit README; not in the deposited archive)

**DRAFT, NOT PUBLISHED.** Nothing in this kit has been uploaded, and Zenodo has never been contacted. The kit publishes
only on the owner's recorded decision (below). This file is the kit's own README and is not archived; the archive carries
`README_FOR_READERS.md`, which says nothing about deposit status.

**What it is.** A short results note for working astronomers (`WBN1_dr4_wide_binaries_day_three_2026.pdf`, 10 pages, 4
charts) on what the 2026-12-05 lanes found that is useful to anyone working on Gaia DR4 wide binaries: the blind
injection audit through the registered pipeline (DR4TIA1), the companion-fingerprint splits (DR4TS1), the escape-speed
edge (DR4TS2, DR4TS3), what a missing RUWE means in DR4 (DR4RW1), two per-pair companion models that did not calibrate
(DR4FM1, DR4PG3), and the pre-registered epoch-RV stability veto (DR4RVV1), whose six frozen files the archive carries
verbatim with their git blob hashes. No breakthrough and no new registered measurement: **the registered Gaia DR4
wide-binary label stays UNDECIDED on both footings**, said in the abstract and the conclusion. Every section header carries
its status (REGISTERED, POST HOC (information only), PRE-REGISTERED (no data read)); both readings (a gravity boost at low
acceleration; unrecognised companions and measurement effects) are given at equal strength in every section.

**Pinned commit.** Every number is read by `wbn1_sources.py` from committed files at `9813359093ece68c7cbdbdd72751b6684942fdd6`
(`git rev-parse origin/main` when the kit was started, 2026-12-05 15:43:34 -05:00), with `path:line` in `data/facts.json`.
The TeX takes each number from a macro that `wbn1_build.py` generates from `facts.json` (`WBN1_facts_macros.tex`, with
the fact key and source beside each); no number is typed into the text. Commit hashes and times quoted for DR4RVV1 are
read with git and checked to be ancestors of the pin.

## Files and how to run (from this folder)

Machine note, stated plainly: two early light runs (one `wbn1_sources.py` run, git reads only, at 29 % free memory, and
one `wbn1_charts.py` run at 27 %) started below the 30 % line; every later run waited for 30 % or more. Free disk stayed
at 160 GB or more.

| command | what it does |
|---|---|
| `nice -n 17 python3 -B wbn1_sources.py` | needs the repository: writes `data/facts.json`, `data/c*.csv`, `prereg/*` (verbatim) and `data/prereg_manifest.json` |
| `nice -n 17 python3 -B wbn1_charts.py` | `charts/chart1..chart4` (PDF without creation date, PNG) from `data/*.csv` only |
| `nice -n 17 python3 -B wbn1_build.py` | the macros, the TeX and the PDF (tectonic `--only-cached` under a sandbox that denies network, SOURCE_DATE_EPOCH 2026-12-05 00:00 UTC), `WBN1_zenodo_metadata.json`, `WBN1_archive_2026.zip`, `WBN1_archive_manifest.json`; `WBN1_build.out` ends `BUILD: FINAL`. A second run gives the same PDF and archive bytes. |
| `nice -n 17 python3 -B wbn1_audit.py` / `--twin` | `wbn1_audit.out` (10 checks, and the Zenodo description printed in full) / `wbn1_audit_twins.out` (12 planted errors, each must bite) |
| `nice -n 17 python3 -I -B closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_publish_refusal_test.py` (from the repository root) | `WBN1_publish_refusal_test.out` |

Charts: chart1 = injection audit (section 2), chart2 = fingerprints (section 3), chart3 = blend response (section 5),
chart4 = the veto's forecast (section 7).

The archive holds `README_FOR_READERS.md`, the four `wbn1_*.py` scripts, `WBN1_facts_macros.tex`, `data/`, `charts/` and
`prereg/` (DR4RVV1's `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `rvv1_score.py`, `rvv1_lib.py`,
`rvv1_forecast.out`, byte for byte from the pin). The deposit tooling (`WBN1_publish.py`, `WBN1_publish_refusal_test.py`)
and this README stay out of it.

## The deposit part (DRAFT, NOT PUBLISHED)

`WBN1_zenodo_metadata.json`: title "Gaia DR4 wide binaries, day three: an injection audit, companion fingerprints, the
missing-RUWE population, and a pre-registered epoch-RV veto", creators, upload type, publication type and licence
cc-by-4.0 as GEX1 sets them (read from GEX1's committed metadata at the pin), version 1.0, a NEW standalone record, related
identifiers with GEX1's relation type: GEX1 (10.5281/zenodo.24863666), DR4FIRST1 (10.5281/zenodo.24808043), DR4XA1
(10.5281/zenodo.24798824), WBD1 (10.5281/zenodo.24848142). Two files to deposit: the PDF and the archive.
`WBN1_publish.py` is GEX1's publish script with its gates unchanged in logic (names, decision line, deposit files and
related DOIs changed); it finds the token only where GEX1's does, by the same code, and only inside its publish step.

## What the owner would write to publish

1. Read the note and the checks (`wbn1_audit.out`, `wbn1_audit_twins.out`, `WBN1_publish_refusal_test.out`).
2. Create `closure_2026_12_05/OWNER_DECISION_YYYY-MM-DD_WBN1_ZENODO.md` (in that folder; dated on or after the kit's last
   commit) holding exactly this line once, starting at the left margin with no spaces before it, and nothing that negates
   publishing (no "do not", "not yet", "hold off", "wait", "withdraw", "cancel", "revoke", "rescind"):

```
DECISION: publish the note WBN1 on Zenodo
```

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity, so an
agent could write a file that passes. The owner must write the decision file himself, or approve its exact text, before it
is committed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
