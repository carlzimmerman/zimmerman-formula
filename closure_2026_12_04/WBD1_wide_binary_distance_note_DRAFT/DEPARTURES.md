# WBD1 departures (append-only; DRAFT, NOT PUBLISHED)

## D1 (2026-12-04, while building the kit, before its first commit; criteria 6a7e27413c)

Clarifications of what FROZEN_CRITERIA.md left open; no statement of the note's content changed.

1. **Archive scope.** Section 6 lists the archive without saying which source files go in it. The archive holds the three
   lanes' files that were read and PRIOR_ART.md, as their blobs at the pin, plus the kit. The context files (DR4PZ1 and
   DR4SX1 criteria, DR4XA1's note body, the two earlier records' jsons, KIL1's metadata and note body) are cited by path and
   public commit in `CITED_NOT_ARCHIVED.txt`, not archived: KIL1 is an unpublished draft, and the others are context, not
   sources of any measured number. Any file quoting the owner's chat words would also be cited, not archived (none of the
   archived files does).
2. **Lean statements.** Section 5 is covered with 28 theorems. Not covered: the counts of Q3 words by template (string
   counting, checked by the build and by audit A5) and the reference numbering.
3. **Rounding of two DR4FA1 rows.** The note prints DR4FA1's V rows AmA and G_m with four decimals from `fa1_results.json`
   (+0.0445, +0.0475), because DR4FA1 RESULT.md prints them as +0.045 and +0.048 after rounding twice; three decimals from
   the json would read +0.044 and +0.047.
4. **Prior-art labels.** Entries whose status is "READ ON THE PAGE (HTML partly)" are labelled "read on the page; full text
   partly read"; statements from the partly read full text are marked "part of the page read" / "from the parts of pages
   read" in the note.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (2026-12-04, revision after the independent review; committed alone, before any revised kit file)

**Why.** The independent review (`REVIEW_INDEPENDENT.md`, 29 findings: 6 MUST FIX, 13 SHOULD FIX, 10 OPTIONAL) found that
the note presented each slice's own-mix level and DR4TD1's zero-distance limit as if they were at fixed acceleration and
magnitude, stated "no step at 250 pc" more strongly than DR4FA2 allows, quoted companion variants without saying they
break the wide-level match, printed a wrong sky count (42 for 32) in Table 1's caption, archived no analysis code, and
lacked the Gaia acknowledgement and DR4 citation. A second reference check (`closure_2026_12_04/WBD1C_reference_check/REFCHECK.md`)
and a new analysis written because of the review's finding 3 (`closure_2026_12_04/DR4TD2_matched_distance_profile/`, the
distance profile on one common star mix) are now on the public branch. The coordinating session asked for a revision.

**Statements of FROZEN_CRITERIA.md that change:**
1. Section 1 (sources). The pin moves from f0d7a2c8d1 to origin/main **12098d9b15** (every earlier source blob is checked
   unchanged there by the revised sources script). Added sources: DR4TD2's `td2_results.json`, `td2_results.out`,
   `td2_twins.json`, `td2_twins.out`, `RESULT.md`, `DEPARTURES.md`, `FROZEN_CRITERIA.md`; `REFCHECK.md`; this kit's
   `REVIEW_INDEPENDENT.md` (only for numbers labelled "the independent review's recomputation, not an analysis number");
   DR4SX1's criteria (the cut list). DR4TD2 is a **fourth analysis**; its words are quoted exactly as its json / out print
   them.
2. Section 2 (what the note says). The note is reframed around what is matched: D_UV and its checks, the slice
   differences, D_UV per acceleration bin, and DR4TD2's matched profile over 100-500 pc. The nine-slice own-mix profile and
   DR4TD1's zero-distance limit become secondary and are labelled "each slice's own star mix, not matched", with the
   stellar-mix change stated. The title claims only what is matched. The page limit rises from 5 to **6**. Section 2 item
   8: references come from PRIOR_ART.md plus REFCHECK.md, with titles and full fields as REFCHECK.md records them, each
   labelled by how many pages it was read on; REFCHECK.md section D adds the wide-binary catalogue paper and two
   radial-velocity follow-ups; the Gaia mission and DR4 release papers are cited as ESA's page asks; an Acknowledgements
   paragraph prints the Gaia text exactly as REFCHECK.md quotes it.
3. Section 3 (numbers): families `td2.*` (DR4TD2), `rc.*` (REFCHECK.md), `rev.*` (review recomputations, labelled), and
   the per-population wide-level match computed from DR4TD1's MOD levels with the data's levels and sigmas (kit
   arithmetic, recomputed by the audit). The Table 1 sky count is read from `td1_results.json` (MOD C R), not from the
   criteria table.
4. Section 4 (audit): A14 now checks every reference field against PRIOR_ART.md or REFCHECK.md and the page-count labels
   against REFCHECK.md; new A16 (every sky count printed equals a count in the lanes' files); new A17 (archive scan: no home
   path, username or owner chat quote in any archived file; every hash inside an archived file is public or mapped to a
   public twin in COMMIT_MAP.txt); new A18 (the Gaia acknowledgement equals REFCHECK.md's quotation character for
   character). New twins: a wrong sky count in a caption, an acknowledgement character changed, an unmapped local hash in
   the commit map.
5. Section 5 (Lean): theorems added for DR4TD2's slope, step interval, Q4 low-high and per-bin values, matched limit
   orderings, and the per-population wide-level match counts.
6. Section 6 (archive): the analysis code of the four lanes and the companion-model files they import (DR4TR1's
   `tr1_core.py`, DR4CS1's `cs1_h4.py`) are archived after a scan; the deeper sky machinery is cited by path and public
   commit. The repository's address is not printed (it contains an account name); naming it is the owner's choice.
7. Section 7 (gate): the decision file must also lie in `closure_2026_12_04/`; the refusal test is re-run after the audit
   output is committed, so that the archive and metadata gates are exercised.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
