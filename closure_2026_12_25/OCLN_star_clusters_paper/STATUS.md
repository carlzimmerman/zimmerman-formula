# OCLN: the paper on the star-cluster results (OCL1 + OCL2 + OCL3)

**VERSION 1.0, PUBLISHED on Zenodo by Carl's decision, 25 December 2026: doi:10.5281/zenodo.25644424, a new standalone record, CC BY 4.0.** Receipt: `OCLN_record.json`; both files fetched back from the public page are the same bytes as ours. A correction would be a new version of this record and needs its own yes. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any star-cluster test must not open this folder: it holds OCL1's, OCL2's and OCL3's numbers.

- `star_clusters_2026.tex` / `.pdf`: the paper.
- `OCLN.zenodo.json`: title, summary, licence and links for Zenodo, written by `make_zenodo_text.py`. Only a text; `OCLN_publish.py` sent it, once.
- `ocln_check.py`: the paper's numbers against the stored outputs (exit 0 only if all hold).
- `ocln_own_formula.py`, `ocln_shuffle.py`: two looks made for the paper, after the readings; no word hangs on them.
- `ocln_totals.py`, `ocln_mass_trend.py`: the report's plot with its own total masses and radii, and how the listed speeds go with mass (after the last review).
- `ocln_figures.py`: the two figures, from stored outputs.
- `lean/`: the paper's formulas proved in Lean 4 (27 statements, ten altered versions proved false; `lean/build.py` compiles all from source, `lean/build.out` its last word). The mathematics only: no measurement, no fit, no verdict.
- `ocln_floor.py`: the least speed the relation can ask for, for the 264 clusters.

- `ocln_after_review.py`, `ocln_fast_stars.py`: the points of a hostile review of draft 1, worked out again with our own code. They changed the paper's main sentence.

## What the review changed (draft 2)
Draft 1 said that measuring errors and double stars make the report's agreement, and rested on our model of doubles. Measuring errors alone do not do it. Four things together do: a minority of fast stars, stars outside the cluster's own hold, measuring errors, perspective. The middle star of each cluster shows the same slow speed with no model of doubles. The choice of 401 out of 731 near clusters (50 members or more) is now stated.

## Draft 3: OCL3 is in
OCL3 (709 and 723 small clusters not read before, Gaia DR4, two programs) came out **CANNOT TELL** by its own rules: speeds 5 to 6 errors below the relation, but one of two safeguards fails. The paper says so in a section of its own and in the plain words, with what speaks the other way (the weak fall of speed with size) and with the trend with age. Title and main verdict rest on OCL1 and are unchanged.
`ocln_check.py` covers the new section. Changing its 52 numbers one at a time, 44 changes are caught; the other 8 are the two scales in the table's head, the line 0.95, the two textbook powers and the distance 1.5 kpc, checked by eye.

## Draft 4: a wrong sentence taken back
Drafts 2 and 3 said the rules had been recorded in a *public* repository before the readings. They had been committed before (OCL1 07:19, read 07:20; OCL2 09:54, read 09:56), but went public with the results (07:37 and 10:02). The paper now says so.

## Draft 5: the formulas proved
Writing them out exactly showed one sentence that said too much: the part of the motion we use is not wholly free of a star's depth, only the cluster's own motion drops out of it. Mended. New: the relation's speed has a floor set by the mass alone, for any round layout with the mass laid out like the stars (0.58 / 0.61 km/s in the middle, where we use 0.60 / 0.62), so another layout could ask for more speed but hardly for less. The test leans on the masses.

## Version 1.0: what the last review changed
A second hostile reader went through draft 5. Each point was checked in our own files or in the sources. The verdict stands. Changed:
- **The report's plot is now drawn with the report's own masses.** It used the catalogue's totals (its printed middle mass, 314.76 suns, and radius, 3.83 pc, are theirs); we had used those inside the Jacobi radius. The listed speeds of our 264 then lie 0.07 dex below the relation instead of on it, and every later step lies lower.
- **Taken back: "near us there is no trend to explain".** With the total masses the listed speeds do rise with mass, as M^0.19 (264 clusters) and M^0.15 (539), against the relation's 0.25; in our own readings most of that rise goes. Only with the mass inside the Jacobi radius do they not. Found by us in the repeat, not by the reader. It speaks for the report and is not explained.
- **A condition of our own rules is now told:** speeds along the line of sight could have turned the verdict into "cannot tell". The 24 clusters counted there passed; one of the second writer's four samples would not have.
- At a quarter of the mass the middle star reads 0.90 and 0.91: that would side with the report. Said now.
- Sizes measured anew from the new member lists make the weak fall with size weaker still (0.00 +- 0.04). Said now. OCL3's rules say wrongly that the new catalogue lists no sizes.
- The report's arguments on strays and tidal tails, heavier stars as a second way to lose speed, the MOND white paper of December 2026 (arXiv 2612.15663), which calls the claim not yet confirmed, and the two Gaia papers that ESA asks to cite.

## What was published
1. The paper `star_clusters_2026.pdf`.
2. The archive `OCLN_archive_2026.zip`, built by `build_archive.py` from committed files alone. No star lists inside: Gaia's data are CC BY-NC and the catalogues belong to others; fetch programs and checksums are there instead. Unpacked elsewhere with the source data alone, the eight main readings and the eight programs of this folder gave the stored outputs again byte for byte, and the proofs were accepted. Do not rebuild it over the published one: a changed paper is a new version.
