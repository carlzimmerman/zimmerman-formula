# GFL2N: the paper on GFL2 + GFL2B + GFL2C (a lone galaxy grown out of lumps)

2026-12-27. **Version 1.0, to Zenodo on Carl's decision of 27 December.** The word "Crispy" in the title is Carl's choice. Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 are FITTED; footings never pooled. A blind writer of any test of this kind must not open this folder.

- `galaxy_from_lumps_2026.tex` / `.pdf`: the paper, six pages. Built with `tectonic galaxy_from_lumps_2026.tex`.
- `gfl2n_readings.py` -> `gfl2n_readings.json`: the last 1 Gyr of readings of every run in the tables, taken from the stored runs.
- `gfl2n_check.py` / `.out`: works tables 1 to 3 out again from these readings with its own law, and the numbers in the text that rest on them. Exit 0 only if all hold; 144 numbers changed one at a time are all caught. The other numbers of the text were compared with the result pages by a reader, not by a program.
- `build_archive.py`, `archive_files/`: the data archive, from committed files alone, checked unpacked.

## What the fresh reader changed

A reader that had not written it went through the text against all the result pages; its points were checked at the source and are in. The main ones, all left out before:

- **The first attempt, GFL1,** with 20 times the ordinary mass, could not be graded, and ordinary halos are on the law there by themselves. The supply of 60 was chosen so that they fail.
- **Our own reading of lone galaxies' light asks for less than 60** (14 to 34 / 14 to 42).
- **The ordinary matter is put in by hand;** only the cold part grows out of lumps.
- The blind writer had read the older pages, GFL1's outcome among them. "From the frozen page alone" was wrong.
- What the second program takes off by hand is 1 to 9 per cent of the push in its voting runs.
- By the strict letter the word is NOT EVALUABLE: now on the first page.
- Three of the alt rows that count as on are outside at the last reading.
- That the push has one answer was tested, not proved; the theorem cited for it is about something else.

## The deposit

Carl decided on 27 December 2026 that version 1.0 goes to Zenodo as a new standalone record ([decision](CARLS_DECISION_GFL2N_ZENODO.md)); the session that watched GFL2C sends it, the one that finished the text does not. Draft line taken off, Lean paragraph added, PDF built again (`SOURCE_DATE_EPOCH=1798329600 tectonic --only-cached`).

- `lean/`: `GFL2N.lean`, 18 statements (the law's one positive answer; the words of tables 1 and 2, all 20 rows, and of GFL2C from the grade outputs' misses by the rules), `GFL2N_MUTATE.lean` (made by `make_mutate.py`, all 18 refused), `build.py` -> `build.out` ACCEPTED. In the archive.
- `lean_formulas/` (written by the session that finished version 1.0): the formulas of sections 1 and 2, 23 statements, 6 false versions proved false, 8 altered ones refused, `build.out` ACCEPTED (20:09). In the archive.
- Before the deposit two other sessions read the paper, the record text and the proofs; their corrections are in (one answer of the push proved in LCC1; 4.1 per cent; the Proofs paragraph; the record text on the failed known answer, fragile by which rows, the state of the theory, what a rerun takes).
- `make_zenodo_text.py` -> `GFL2N.zenodo.json`; `GFL2N_publish.py`: sends the record once, gated on the decision, the build, the check, the archive and the Lean build.
