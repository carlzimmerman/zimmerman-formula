# OCLN: paper draft on the star-cluster result (OCL1 + OCL2 + OCL3)

**DRAFT, in the public repository since 25 December 2026 with Carl's yes. Not on Zenodo, not final.** INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. A blind writer of any star-cluster test must not open this folder: it holds OCL1's, OCL2's and OCL3's numbers.

- `star_clusters_2026.tex` / `.pdf`: the draft.
- `ocln_check.py`: every number of the draft against the stored outputs (exit 0 only if all hold).
- `ocln_own_formula.py`, `ocln_shuffle.py`: two looks made for the paper, after the readings; no word hangs on them.
- `ocln_figures.py`: the two figures, from stored outputs.

- `ocln_after_review.py`, `ocln_fast_stars.py`: the points of a hostile review of draft 1, worked out again with our own code. They changed the paper's main sentence.

## What the review changed (draft 2)
Draft 1 said that measuring errors and double stars make the report's agreement, and rested on our model of doubles. Measuring errors alone do not do it. Four things together do: a minority of fast stars, stars outside the cluster's own hold, measuring errors, perspective. The middle star of each cluster shows the same slow speed with no model of doubles. The choice of 401 out of 731 near clusters (50 members or more) is now stated.

## Draft 3: OCL3 is in
OCL3 (709 and 723 small clusters not read before, Gaia DR4, two programs) came out **CANNOT TELL** by its own rules: speeds 5 to 6 errors below the relation, but one of two safeguards fails. The paper says so in a section of its own and in the plain words, with what speaks the other way (the weak fall of speed with size) and with the trend with age. Title and main verdict rest on OCL1 and are unchanged.
`ocln_check.py` covers the new section. Changing its 52 numbers one at a time, 44 changes are caught; the other 8 are the two scales in the table's head, the line 0.95, the two textbook powers and the distance 1.5 kpc, checked by eye.

## Draft 4: a wrong sentence taken back
Drafts 2 and 3 said the rules had been recorded in a *public* repository before the readings. They had been committed before (OCL1 07:19, read 07:20; OCL2 09:54, read 09:56), but went public with the results (07:37 and 10:02). The paper now says so.

## Before it could be published
1. Lean files for the algebra used (Newton's and the deep law's width of a Plummer ball, the strength A), as in earlier records.
2. A clean archive with rules, programs, outputs and the second writers' reports.
3. Carl's yes.
