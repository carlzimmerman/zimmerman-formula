# DR4RES1 version 2.1: the Gaia DR4 results note says which parallaxes it used

**Published on 22 December 2026: [10.5281/zenodo.25536872](https://doi.org/10.5281/zenodo.25536872)**, a new version of "Gaia DR4 Scored as Registered" (version 2.0, 10.5281/zenodo.24763220). Read back from the public side: files, version, title, description, author, licence and related records are as prepared; the permanent DOI 10.5281/zenodo.24760340 opens the new version. Receipt: `zenodo_record.json`.

**Read this:** [the note](DR4RES1_gaia_dr4_results_2026.pdf). Only the box on page one is new.

| wide binaries, statistical errors | canonical | alt |
|---|---|---|
| as registered (stands) | 1.1375 +- 0.0475 | 1.1575 +- 0.0487 |
| with Gaia's correction for each star's parallax | 1.1100 +- 0.0462 | 1.1450 +- 0.0450 |

What changes against version 2.0:

1. A box on page one. The registered pipeline uses Gaia's parallaxes as published, and version 2.0 did not say so. The box gives both sets of values, says that the registered values and labels stand (UNDECIDED on both footings), and lists what was not redone.
2. The comparison of the two neighbour files, "still owed" in version 2.0, finished on 3 December: same rows, same values.
3. Quotations of private messages are left out (page one and section 8). The names of the decision files stay.
4. The archive and the two early notes stay with version 2.0. The new archive holds the lanes PZA1 and DR4PZ1 and the finished comparison.

Checks: `dr4res1_v2_1_audit.py` reads all 15 numbers again from their source files and compares the note with version 2.0 line by line (14 more checks); with `--mutate` all 15 numbers fail, as they must.

Build: `python3 -B dr4res1_v2_1_make.py`, `python3 -B zenodo_make.py`. Dry check of the deposit: `python3 -B ../../closure_2026_12_21/WIN2_corrected_records/win2_publish.py DR4RES1 --prepare`.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
