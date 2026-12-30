# Version 2 (errata only) of "Testing Modified Inertia in Galaxy Clusters: An Anisotropy-Dependent Mass Normalization"

Record: version 1 of 2026-07-01, 10.5281/zenodo.21104820 (concept 10.5281/zenodo.21104819). Written 2026-12-30,
AI-assisted, not peer reviewed. If `CAE1_record.json` is in this folder, version 2 is published and its DOI is there.

| File | What it is |
|---|---|
| `real_research/papers/CLUSTER_ANISOTROPY_MI_TEST_2026.md`, `.pdf`, `.zenodo.json` | version 2: the errata block on pages 1 and 2, then the text of version 1; the metadata of the record |
| `CAE1_BLOCK.md` | the errata block, the only copy of its text |
| `cae1_check.py`, `cae1_check.out`, `cae1_planted_fault.out` | the arithmetic of the block and a check that the block prints it; the run with one input changed on purpose, which is caught. The script goes into the record |
| `cae1_build.py`, `cae1_build.out` | puts the block into version 1 and builds the PDF; checks that nothing else changed |
| `CAE1_publish.py` | the deposit: a new version of the same record, then a comparison of the files as Zenodo serves them |

## 1. What is corrected, in short

The note said that in modified inertia radial orbits always need more mass, and that circular orbits are a floor. A
calculation by H. Lee (10.5281/zenodo.24962904) of Milgrom's frequency-domain equations finds that the sign depends on
the kernel: more mass for one kernel of four, less for the other three. Both statements are withdrawn as general
statements. The note's size of the effect (+30% to +40%) is also withdrawn: this work's own evaluation of July 2026 gave
+10%, and Lee's numbers are smaller still. That anisotropy cannot close the cluster residual still holds, by size.

## 2. Limits

- **No second reader has checked the block.** The earlier errata of this repository were read by an agent that had not
  written them. This one was not.
- **Nothing was recomputed.** The block rests on Lee's published tables and on two earlier pages of this repository.
  `cae1_check.py` checks arithmetic and wording, not physics.
- **Lee's paper is itself unrefereed**, uses test particles in a fixed potential, and fills the range between circular
  and radial orbits by a two-part mixture. The block says so.
- **The scripts behind this note's own numbers are not in the repository**: neither the one behind 2.8 to 3.0 nor the
  one of July 2026 behind 2.37 and the CLASH-VLT comparison (`eta_beta_powered_maraboli.py`, named in
  `real_research/RUN_NEXT_DOORS_RESULTS_2026-07.md` as kept in a scratch folder).
- **The equation numbers of Milgrom (2022)** quoted in the note were not checked again.

## 3. A fault found while building: the version 1 PDF shows one symbol as an empty box

The script letter for the acceleration amplitude in Section 2 had no glyph in the font of the version 1 PDF, and the
words of that line run together when the PDF is read as text. The new PDF names fonts that hold it. Every letter after
the block is that of version 1, in order (`cae1_build.out`).

## 4. What else is touched (not part of this deposit)

- `real_research/PREREGISTERED_EMPIRICAL_FLEET_2026-07.md`, Test 4, still states the prediction with a fixed sign and
  the slope +0.75. `real_research/KERNEL_BUREAU_REPORTS_2026-07.md` (iii) and lane C1 of
  `real_research/RUN_NEXT_DOORS_RESULTS_2026-07.md` say the sign and the floor hold in every variant. None of the three
  pages was changed.
- The description of the Zenodo record keeps the text of version 1 below one new paragraph.
- The notes field of the published record begins with one new sentence: "VERSION 2 IS ERRATA ONLY: the fixed sign and
  the 'floor' of version 1 are withdrawn (see the first paragraph of the description and the block at the top of the
  paper)." The repository's copy of the metadata keeps the notes line of version 1 as it was; every other field is as
  deposited.

Information only; adopts nothing; no gate word moves; kappa = 1/2 is FITTED.
