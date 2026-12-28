# GFL2N: the paper on GFL2 + GFL2B + GFL2C (a lone galaxy grown out of lumps)

**Version 1.1, published on Zenodo on 27 December 2026 (EST), on Carl's decision: [10.5281/zenodo.25704055](https://doi.org/10.5281/zenodo.25704055).** New title, "A Lone Galaxy Grown out of Lumps Settles on the Law of Galaxies, in the Slow Limit"; otherwise version 1.0. Files read back equal (`GFL2N_record_v1_1.json`). What follows was written for version 1.0.

2026-12-27. **Version 1.0, published on Zenodo on 27 December 2026, on Carl's decision: [10.5281/zenodo.25702260](https://doi.org/10.5281/zenodo.25702260).** What is up cannot be changed; an error found from here on goes into a new version. The word "Crispy" in the title is Carl's choice. Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 are FITTED; footings never pooled. A blind writer of any test of this kind must not open this folder.

- `galaxy_from_lumps_2026.tex` / `.pdf`: the paper, six pages. Built with `tectonic galaxy_from_lumps_2026.tex`.
- `gfl2n_readings.py` -> `gfl2n_readings.json`: the last 1 Gyr of readings of every run in the tables, taken from the stored runs.
- `gfl2n_check.py` / `.out`: works tables 1 to 3 out again from these readings with its own law, and the numbers in the text that rest on them. Exit 0 only if all hold; 144 numbers changed one at a time are all caught. The other numbers of the text were compared with the result pages by a reader, not by a program.
- `build_archive.py`, `archive_files/`: the data archive, from committed files alone, checked unpacked.

## What the fresh reader changed

A reader that had not written it went through the text against all the result pages; its points were checked at the source and are in. The main ones, all left out before:

- **The first attempt, GFL1,** with 20 times the ordinary mass, could not be graded, and ordinary halos are on the law there by themselves. The supply of 60 was chosen so that they fail.
- **Our own reading of lone galaxies' light asks for less than 60** (14 to 34 / 14 to 42), and refuses 60 by 3.9 / 3.1 errors ([GWP16](../../closure_2026_12_23/GWP16_light_of_lone_galaxies/RESULT.md)). The refusal was put in on the evening of 27 December, after a second fresh reader had found it left out.
- **The ordinary matter is put in by hand;** only the cold part grows out of lumps.
- The blind writer had read the older pages, GFL1's outcome among them. "From the frozen page alone" was wrong.
- What the second program takes off by hand is 1 to 9 per cent of the push in its voting runs.
- By the strict letter the word is NOT EVALUABLE: now on the first page.
- Three of the alt rows that count as on are outside at the last reading.
- That the push has one answer was tested, not proved; the theorem cited for it is about something else.

## The deposit

Carl decided on 27 December 2026 that version 1.0 goes to Zenodo as a new standalone record ([decision](CARLS_DECISION_GFL2N_ZENODO.md)). Sent once, on 27 December at 20:33 EST: deposition 25702260, all versions 10.5281/zenodo.25702259, two files, read back equal ([receipt](GFL2N_record.json)). PDF built with `SOURCE_DATE_EPOCH=1798329600 tectonic --only-cached galaxy_from_lumps_2026.tex`.

- `lean/`: `GFL2N.lean`, 22 statements: the law's one positive answer (3), and that each start, control and row of tables 1 and 2 is on or off the law as printed, the verdict in each program and on each footing, and GFL2C's word follow by the rules from the misses in the grade outputs (19). `GFL2N_MUTATE.lean` (made by `make_mutate.py`): all 22 altered and refused. `build.py` -> `build.out` ACCEPTED. The failed known answer is left aside there: by the strict letter the word is NOT EVALUABLE all the same.
- `lean_formulas/` (by the session that finished version 1.0): the formulas of sections 1 and 2, 23 statements, six of them proofs that an altered version is false; 8 altered ones refused. `build.out` ACCEPTED.
- Three sessions and one more fresh reader read the paper, the record text and the proofs before the deposit. What they changed: the refusal of 60, first of all; that the push has one answer is proved in [LCC1](../../closure_2026_12_24/LCC1_calm_charge_in_lean/RESULT.md) for a flat box whose opposite faces are one, at one moment (the last point of the list above is out of date there); "4.1 per cent" in section 1; the paragraph on proofs, which had claimed more than was proved; in the record text, that the rules were fixed after the first attempt had been read, that the failed known answer still fails at the weight of the voting points, through which rows the word is fragile, the state of the theory, and what a rerun takes.
- The archive holds LCC1, the whole of GFL1 and both Lean folders too.
- `make_zenodo_text.py` -> `GFL2N.zenodo.json`; `GFL2N_publish.py` sends the record once: gated on the decision, the builds, the check and the archive, and only if no deposition of ours has this title.
