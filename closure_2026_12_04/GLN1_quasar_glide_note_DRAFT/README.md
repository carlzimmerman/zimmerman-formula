# GLN1 deposit kit: the Gaia DR4 quasar glide against the circular-orbit acceleration at the Sun (DRAFT, NOT PUBLISHED)

**DRAFT, NOT PUBLISHED.** Nothing is deposited. Zenodo has never been contacted from this kit, and no token has been read.
Drafted 2026-12-04 at the coordinating session's request. That request is not permission to publish. Publishing is the
owner's act and needs his separate word, recorded as below.

**Revised** after the independent review (`REVIEW_INDEPENDENT.md`; response in `REVIEW_RESPONSE.md`) and the second
reference check (`closure_2026_12_04/GLN1C_reference_check/REFCHECK.md`), under departure D1 (`DEPARTURES.md`, committed
alone first). The coordinating session corrected its brief: the note now discloses the authors' stake (section 1).
The Zenodo metadata description was corrected afterwards under D2 (metadata only; the note's text is unchanged).

**The note.** `GLN1_quasar_glide_2026.pdf` (6 pages): "The Gaia DR4 Quasar Glide and the Circular-Orbit Acceleration at
the Sun: a Quantified Excess". It re-states numbers from QAC1 (the record's DR4 glide and its frozen labels), QAC2 (where
the excess lives), QAC3 (the Gaia Collaboration's paper, PROVISIONAL), QAC4 and GLN1C (prior art and the second reference
check, PROVISIONAL), MWD1 and DR4MWV1 (the record's own DR4 V_c(R0), a self-built curve, with two errors), DR4MJ1 and MWR1
(where the record uses the glide). It makes no new measurement; every number is read by `GLN1_sources.py` at the public
commit b7e1302c13 (origin/main), each blob equal to the disk bytes and to its blob at the first pin 38e43279fa. Frozen word
first: QAC2 NO WORD. A NEW standalone record if published, related to DR4FIRST1 (10.5281/zenodo.24808043) and DR4XA1
(10.5281/zenodo.24798824), as WBD1 is.

Headline (summary, first sentence): 20.6 to 28.2 % above V_c^2/R0, 2.7 to 6.9 sigma under treatments M and F and the
record's two errors for its circular speed; on the same sources DR4 sits +0.286 +- 0.148e-10 m/s^2 above DR3, 50 % of the
first difference, and no treatment contains a large-scale astrometric systematic of that kind.

## Rebuild and check

From the repository root (Python, tectonic with its cache, and the Lean project `fable_independent_2026/lean_2026`, which
is used unchanged):

    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_build.py            # -> BUILD: FINAL
    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_audit.py            # -> AUDIT: PASS (after commit)
    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_audit.py --twin     # every twin bites
    caffeinate -i nice -n 15 python3 -I -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish_refusal_test.py

## What the owner would write to publish

1. Read the note and the checks below.
2. Create `closure_2026_12_04/OWNER_DECISION_YYYY-MM-DD_GLN1_ZENODO.md` (in that folder; dated on or after the kit's last
   commit) holding exactly this line and nothing that negates publishing (no "do not", "not yet", "hold off", "wait",
   "withdraw"):

       DECISION: publish the quasar glide note GLN1 on Zenodo

3. Commit that file by itself, after the kit's last commit.
4. `python3 -B closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/GLN1_publish.py --owner-permission-recorded <file> --check`,
   then the same with `--publish`.

**The gate cannot tell who wrote a decision file**: every commit in this repository carries the same git identity, so an
agent could write a file that passes. The owner must write the decision file himself, or approve its exact text, before it
is committed.

## What a person must check before any publication

1. **References.** Two PROVISIONAL web look-ups (QAC4, then GLN1C's REFCHECK.md); 116 of 122 printed fields matched a
   second read (28 on arxiv.org only), 0 differ. **Six fields were NOT READ a second time and are left for a person:** the
   arXiv id of [5] Titov & Lambert 2013 (1310.2723); the authors and year of MacMillan 2014 and of Titov & Lambert 2016 in
   [6] (four fields; values known only from other papers' tables); the "2021" of Bovy "2020/2021" in [13]. Also NOT READ:
   the Collaboration's bootstrap-error statement and the "towards the Galactic centre" label of a_X ([1]), and the LMC term's
   direction in the EDR3 paper ([3]). REFCHECK.md section D lists titles and DOIs seen on one page for a person to add.
2. **"Sect. 4 of" (review finding 9).** The DR4 paper says its glide is higher than expected from "Sect. 4 of" the EDR3
   paper; QAC4 read the expected value in that paper's HTML Sects. 3.1-3.5 and REFCHECK.md in Sect. 3.1. The note's
   identification of that expectation with 6.98 km/s/Myr rests on this; check the numbering in the source.
3. **The owner's own read** of the DR4 glide paper (arXiv 2612.06165), of the EDR3 expected value, of Bovy's V0 and of each
   quoted sentence; and of the Y / Z sign conventions (the note uses QAC3's axis names).
4. **The record's V_c(R0)** is from a curve self-built by this project, moves one-for-one with the frame's v_y, and has two
   record errors (3.44 and 9.80 km/s); which is the better estimate is for the MWD1 / MWB1 owners (review, "Not checked").
5. **The Gaia acknowledgement** is printed as WBD1 prints it; no DR4 data DOI is printed. **The repository's address is
   not printed** (it contains an account name). **Author block and licence** are copied from WBD1 (cc-by-4.0); confirm.
6. **Fetch before the pre-publication audit.** The audit compares with the local origin/main and prints which commit on its standard output; run
   `git fetch origin` first (review O25; not done inside the audit, because the publish gate and the refusal test run it).
7. **The refusal test's guards watch its own process only**: git and the audit subprocess are not watched, and a token read
   from an environment variable would not be seen by the file-name guard.

## Where the source files read differently (report only)

1. QAC1 RED_TEAM.md rounds the earlier self-built V_c(R0) to 229.2 +- 9.8; BLIND_RERUN.md prints 229.15 +- 9.80, which the
   note uses (the earlier README called it "from memory"; that was wrong: `qac1_redteam_vc.py` reads it from DR4MWV1).
2. QAC4 labels arXiv 2612.03167 "NOT FOUND on the page (search excerpt only)"; QAC3 read it in parts; REFCHECK.md matched
   its title on ESA's list. The note prints both labels and says what QAC4's refers to.
3. QAC3: the paper's CRF4 has 2,827,696 sources against QAC1's 2,827,692 rows read; cause not known.
4. QAC4's "maser proper motions and parallaxes" for MacMillan et al. against the Crossref abstract's "astrometric
   measurements" (REFCHECK.md B.27); the note prints only the numbers.
5. The review's 63 % share against the printed expectation; this kit computes 59 % (0.286 / (2.701 - 2.212)).

## Files

`FROZEN_CRITERIA.md` (committed alone first), `DEPARTURES.md` (D1, D2, each committed alone), `REVIEW_INDEPENDENT.md`, `REVIEW_RESPONSE.md`, `GLN1_sources.py`, `GLN1_note_body.tex`, `GLN1_build.py` (-> facts, TeX /
PDF, Lean and mutant, compile outputs, metadata, archive, manifest, `GLN1_commit_map.json`), `GLN1_audit.py`,
`GLN1_publish.py` (gates copied from WBD1_publish.py), `GLN1_publish_refusal_test.py`, and their outputs.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
