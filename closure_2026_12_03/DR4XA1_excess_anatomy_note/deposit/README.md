# DR4XA1 deposit kit: one new standalone Zenodo record (NOT PUBLISHED)

Drafted 2026-12-03 on the owner's "Yes, draft it", in answer to the question "Want me to draft that DR4
excess-diagnostic note as a deposit kit for you to look over?". The draft is not permission to publish: publishing needs
a separate owner decision, committed by itself, that names DR4XA1 and Zenodo.

What it is: a POST HOC synthesis, information only, of the Gaia DR4 wide-binary follow-up lanes of 2-3 December 2026
(DR4SX1, DR4OF1, DR4EC1, DR4CT1, DR4FR1, DR4BF1, DR4BT1, DR4PMA1, DR4NZ1, DR4UX1, DR4CP1, DR4SR1, DR4JM1, ASX1, with the
registered 250 pc result and DR4CS1 for context). It computes no new number: every number is read from those lanes'
committed outputs by `DR4XA1_sources.py`. No registered word changes. A NEW record, related to DR4RES1 v2.0
(10.5281/zenodo.24763220), CLS1 (10.5281/zenodo.24764103) and DR5PRE1 (10.5281/zenodo.24764094); never a new version of them.

Files: `DR4XA1_note_body.tex` (the text, with `<<...>>` placeholders filled from the facts), `DR4XA1_sources.py`
(fact extraction), `DR4XA1_build.py`, `DR4XA1_audit.py`, `DR4XA1_publish.py`, `DR4XA1_publish_refusal_test.py`,
`DR4XA1.zenodo.json`. The build writes the PDF, `DR4XA1_facts.json`, the Lean certificate and its mutant, and the
archive (every source file read plus each cited lane's FROZEN_CRITERIA / RESULT / DEPARTURES, sha256 manifest).

From the repository root, in order (build && verify && publish):

    python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_build.py          # ends "BUILD: FINAL"
    python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_audit.py          # ends "AUDIT: PASS (9 of 9 checks pass)"
    python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_audit.py --twin   # ends "6 of 6 twins bite"
    python3 -I -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_publish_refusal_test.py   # REFUSAL TEST: PASS
    python3 -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_publish.py --owner-permission-recorded <decision file> --check
    python3 -B closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_publish.py --owner-permission-recorded <decision file> --publish

POST HOC, information only. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
