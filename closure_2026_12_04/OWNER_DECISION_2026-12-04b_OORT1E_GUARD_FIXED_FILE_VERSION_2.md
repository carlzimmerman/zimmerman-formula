# Owner decision 2026-12-04b: the Oort erratum (OORT1E), with its guard corrected, goes to Zenodo as version 2 of the August record

Recorded by the coordinating session and committed by itself, after the revised kit. A change is a new dated file.

**What the owner was told** (coordinating chat, 2026-12-04, about 22:30 UTC). The first attempt, made on his decision of
the same day (`closure_2026_12_04/OWNER_DECISION_2026-12-04_OORT1E_ZENODO_VERSION_2.md`), stopped at a guard inside the
kit's own script before the new-version call, so the August record was left exactly as it was. The guard was a false
alarm: the public record lists version 1 as the only version. Correcting it means changing the script, rebuilding the
archive that contains it, re-running the audit and the refusal test, and recording his word again; the erratum's text and
numbers stay as reviewed.

**The question put to him:** "Do you want me to fix that guard and file the Oort erratum as version 2?"

**The owner's answer, verbatim, about 22:35 UTC: "Yes, fix and file"**

**What was done before this file was written.**

- Departure D14, committed alone first: `closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/DEPARTURES.md` (local c3237b23c2).
- The revised kit (local a7f098365e): the guard resolves Zenodo's pointer address and compares the record it returns with
  version 1; seven offline fixtures for it in the refusal test. BUILD: FINAL; AUDIT: PASS (15 of 15); 15 of 15 twins bite;
  REFUSAL TEST: PASS with 0 network calls and 0 token or helper opens.
- The erratum's TeX is byte-identical to the reviewed one and the PDF's text is identical on all 5 pages; the archive
  differs in four kit files only (DEPARTURES.md, OORT1E_publish.py, OORT1E_publish_refusal_test.py, README.md).

DECISION: file the Oort erratum as version 2 of 10.5281/zenodo.21966645

**What this covers.** One record: the revised kit `closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/`, as version 2
under the concept DOI above (version 1 is 10.5281/zenodo.21966646), keeping version 1's four files and adding the erratum
PDF and its archive, through `OORT1E_publish.py` and every one of its gates. The session reads no token; the script reads
it where the owner keeps it.

kappa = 1/2 and 5.41 FITTED. Footings stay separate. Rule 6 and P9 stay ADOPTED. Adopts nothing.
