# KIL1 response to the independent review (DRAFT, NOT PUBLISHED)

Review: `REVIEW_INDEPENDENT.md` (commit 6eb48b4c8b), not edited. Departure D7 (committed alone before the rebuild)
records which statements of the frozen criteria changed. Section numbers below are the revised note's (1 selections,
2 KSI1, 3 KSY1, 4 KSI2, 5 three readings, 6 reference model, 7 limits).

**Tally: 30 findings. Applied 27 in full; 2 in part (17, 23); 1 not applied (30). All 8 MUST FIX and all 14 SHOULD FIX
are applied (17 in part, with the reason given).**

| # | class | what changed | where |
|---|---|---|---|
| 1 | MUST | HF is a separate selection, not a rung; the nested set is W10 -> f20 -> f30. Overlap counted for this note (not an analysis number): 16,526 of 40,667 HF lenses (40.6 %) lie in f30, 24,141 do not (`KIL1_count_overlap.py` / `.json`, from the analyses' masks). "Step by step" / "nested" dropped for HF in the note and metadata; Lean `ladder_monotone_*` renamed `nested_selections_fall_*` and `hf_not_nested_in_f30` added (bin 4: HF 24,554 > f30 20,021). | summary (ii); s.1; s.3 table (HF below a rule, "separate selection"); metadata; `KIL1_build.py` |
| 2 | MUST | HF defined in plain words; per-bin counts of W10, f30 and HF in a table, with HF's kept fraction per bin (5.5 / 9.2 / 21.7 / 54.4 %); "a +-230 Mpc depth is far beyond any bound system, so most vetoing hosts are expected to be chance projections"; ISO1's -2.14e11 against +2.78e10 Msun per lens; the 77.6 % "has a photometric host" sentence removed and nothing set beside KSI1's 81 %. | s.1 "Host-free (HF), a separate selection" |
| 3 | MUST | Third reading added: selection on projected environment, expected in any gravity model, with the mechanism (offset mass at projected distance d adds to the ESD at R > d; underdense lines of sight). | summary; s.5 table row 3 and "In words" |
| 4 | MUST | The KSI1 veto described by its geometry (cylinder, 3 Mpc physical, +-1000 km/s, "at least" a tenth); "fail a spectroscopic cylinder veto modelled on B21's rule, a larger volume"; the review's 2.0x / 6.6x quoted as the review's estimate with its assumptions (z = 0.15, flat Omega_m 0.3, h 0.7), read from the review file by `KIL1_sources.py`, not certified in Lean (D7). | summary (i); s.1 "DESI spectroscopic veto"; s.2 Sets; s.5 row 1; metadata |
| 5 | MUST | W10 defined in one paragraph: its rule (typeset), window 10 Mpc comoving, calibrated to B21's isolated fraction, LePhare + 0.15 dex masses, cuts, 181,477 against 259,383, B21's 80 % accuracy statement. "Tighten the window" replaced by "widen the window ... a stricter isolation". | s.1 "Rebuilt sample (W10)"; summary (ii) |
| 6 | MUST | HF fall split: "about 0.05 dex is the model's own rise" (KSY1 RESULT's figure, stated as one figure without error or file value), data's fall about 0.13 / 0.13 dex; ISO1's file-valued counts-only shift 0.043 / 0.042 dex given per footing; the mechanism dropped because KSY1 and ISO1 disagree; "lowers log A" for Delta_C. Heading "The change is in the data" removed. | summary (ii); s.3 "Model and data in the HF fall"; s.2 Lead 2 |
| 7 | MUST | KSY1's frozen T2 word RANDOM SIGNAL MATTERS stated first (banner, s.3 status, T2 row with f_rand 0.853 / 0.860), then D6 (found by the analysis after its run) and RANDOM SIGNAL NEGLIGIBLE. | banner; s.3; check table |
| 8 | MUST | Three readings in a table, each with readings for and against in parallel: data side (for: 81 %, bite, Delta_C; against: M shows no excess with 81 % failing the veto and 14.1 % satellites; I reads above C); model side (for: absent around HF, model rises 0.05 dex, only two model changes tested; against/open: none tested for hosted lenses, M shows no excess); environment (for: kept fractions, underdense HF, 59.4 % of HF outside f30; open: HF model carries some of the deficit). KSI2 and the f30 fall under "fits any of the three". | s.5 |
| 9 | SHOULD | "Shared measurement" paragraph: one staging, one data form, B21's covariance, ISO1's build, W10 normalisation; "not independent lines of evidence"; no known answer for the re-measured profile code (KSI1 D4, KSI2 D5). | s.1 |
| 10 | SHOULD | Errors exclude the model (stated in s.1); HF's pass and the 6.8 sigma "are conditional on an error-free model (KSY1 D2, D4)". | s.1, s.3 |
| 11 | SHOULD | KSI2's word glossed as consistency, not equality; smallest visible differences 2 sigma_Delta = 0.10 / 0.09 / 0.11 dex (Lean); "evenly" removed. | s.4; s.5 |
| 12 | SHOULD | The unweighted 0.593 mean and its random-subtracted twin dropped; the per-bin ratios with errors kept. The review's 0.82 is not used (not in the analyses). | s.3 "Data alone" |
| 13 | SHOULD | Reason corrected: the three inner groups pass for M, C and I on both footings (Lean `ksi1_inner_groups_pass`); only the 1.3-2.7 Mpc group and chi^2 are not readings of the sky (KSI1 D9). | s.2 |
| 14 | SHOULD | KSI1's correction commit (adbf3541ed / local f05d4c3348) added to the table, read by git; "Not blind" says KSI1's D1 and D9 and the withdrawn 1.3-2.7 Mpc reading came after KSY1's result. | s.7 |
| 15 | SHOULD | CFG519's 0.223 dropped from the evidence (second-hand). | s.5 |
| 16 | SHOULD | Matched fractions given (17.9 % of W10 matched, M 15.2 %; Lean); the low-density mechanism named as an untested possibility. The eligible pool is not in the analyses (README). | s.2 Sets |
| 17 | SHOULD, in part | Datasets named as the analyses name them; the note says full citations are to be added after a checked look-up. Not applied in full: this lane has no network, and citations typed from memory could be wrong (a group-finder paper in particular). | s.7 |
| 18 | SHOULD | KSI2 alt sigmas printed; the model shift now has a per-footing file value (ISO1) beside KSY1's single figure. | s.4; s.3 |
| 19 | SHOULD | Audit A11 placement: the generated TeX must equal the body re-filled by the audit's own formatting, and placement rules on the body (alt keys need their canonical twin first; +- pairs; (A-1)/sigma brackets; "(bin N)" anchors; table-row labels). A12: 125 json values re-read through the audit's own key map. A13: every decimal and every 3+ digit integer in the PDF text must be a printed needle, fact text, or on a short typed list with reasons (the source-file fallback removed). Twins T-g (value from a wrong json key, facts and fresh re-read agreeing), T-h (two values swapped in the TeX), T-i (alt value in a canonical slot), T-j (stray integer). | `KIL1_audit.py` |
| 20 | SHOULD | Gate: dated owner decision, dated not before the kit commit, committed by itself, a line `DECISION: publish KIL1 on Zenodo`, no negation of publishing anywhere, KIL1 as a whole word. Fixtures in the refusal test: "do not publish", dated before the kit, KIL10, committed with another file, affirmative plus negation; a positive control passes the decision gate alone. | `KIL1_publish.py`; `KIL1_publish_refusal_test.py` |
| 21 | SHOULD | Audit hook on "open" (covers io.open_code) and a guard on importlib's spec_from_file_location; a guard self-test shows both catch the helper. | `KIL1_publish_refusal_test.py` |
| 22 | SHOULD | Files quoting the owner's chat words are left out of the archive and cited by path and commit (7 files, including the review itself); the archive carries CITED_NOT_ARCHIVED.txt; the README says this is a default the owner can reverse. | `KIL1_build.py`; audit A10; README |
| 23 | OPTIONAL, in part | A "Terms" paragraph (analysis, frozen word, departure, footing, log A, G11a); analysis ids introduced once with a plain description; rule 6 / harness detail kept to s.6; the catalogue rule typeset (no raw underscores). Not applied: the repository URL, because it carries a username, which the kit's rules keep out of files. | page 1; s.1; s.6 |
| 24 | OPTIONAL | Thresholds stated per rule: B21 and W10 "more than", KSI1 "at least". | s.1 |
| 25 | OPTIONAL | "as the record transcribes it" at every 0.3 Mpc. | summary; s.7; metadata |
| 26 | OPTIONAL | Null-twin row "random subset of M, on M's model". | s.2 table |
| 27 | OPTIONAL | Lean now covers the largest split (1.2 sigma), the half range (2.5-7.1 sigma), the kept fractions, overlap, matched fractions, model / data split, 2 sigma_Delta; 49 theorems. Uncovered statements listed in the README. | `KIL1_build.py`; README |
| 28 | OPTIONAL | README lists KSI2 BRIGHT -0.048 (RESULT) against -0.04748 (json), and that commit 4f1eda82b5's message says "292 printed needles" while its own KIL1_audit.out said 309 (the message was written from an earlier run; history is not rewritten). | README |
| 29 | OPTIONAL | In each summary item the frozen word comes first. | summary |
| 30 | OPTIONAL | **Not applied.** The size estimate is not in the analyses (it would need a lane before it could enter the note), and giving it to one reading only would re-create the imbalance of finding 8. | - |

No finding was judged wrong. One nuance: finding 1 inferred "at least 4,533" HF lenses outside f30 from bin 4 alone; the
count shows 24,141 (59.4 % of HF), so the point is stronger than the review could show.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Update under D8 (after the analyses' own corrections, HFG1 and the citation look-up)

- Finding 4: the volume ratios are now cited to KSI1 DEPARTURES D10 (the lane states them), not to the review.
- Finding 6: the model / data split is now HFG1's measured one (model -0.034, data -0.145 on both footings), replacing
  KSY1's unsourced "about 0.05" and ISO1's counts-only shift; the neighbour term's share is carried for HF and W10.
- Finding 1: the overlap and per-bin counts are now cited to KSY1's addendum; this kit's count is kept as a second route.
- Finding 17: a reference list is now printed, from the PROVISIONAL look-up's READ ON THE PAGE entries only (12
  references, Hahn et al. 2023 with seen fields only); still to be checked by a person (README).
- Finding 25: "as the record transcribes it" is replaced by B21's own sentence from the arXiv version, Appendix A.
