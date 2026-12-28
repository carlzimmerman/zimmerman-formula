# TTG1N: version 1.0 is PUBLISHED = 10.5281/zenodo.25718485 (2026-12-28)

Paper: `written_theory_2026.pdf` (8 pages), new record, not a new version of anything. Carl's decision: `CARLS_DECISION_TTG1N_ZENODO.md`; receipt: `TTG1N_record.json`, both files read back equal. The first run stopped because Zenodo dropped the upload of the archive; the same draft was finished with `--publish --draft`.

- `python3 -B TTG1N_publish.py --prepare`: every gate but the decision; no network; token not read.
- `--check`: all gates. `--publish`: all gates, then the record; run once.
- `build_archive.py` makes `TTG1N_archive_2026.zip` from committed files (their folder path replaced by REPO); `archive_files/check.py` checks it unpacked.
- Since draft 7 only the date line and the version of one reference changed. Section 6 was read by a referee on 23 December; the programs of the lanes were not run again for this version.

Information only; adopts nothing; kappa = 1/2 and 5.41 are fitted; the two values of a0 are never pooled.
