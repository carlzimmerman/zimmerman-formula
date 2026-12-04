# OORT1E: erratum to the August Oort-cloud note (DRAFT, NOT FILED)

> **DRAFT, NOT FILED.** Nothing is deposited. Filing is the owner's act and needs his separate, recorded decision
> (below). Revised after the independent review (`REVIEW_INDEPENDENT.md`; response in `REVIEW_RESPONSE.md`; departure
> D12) and after a second reference check (departure D13). One filing attempt was made on 2026-12-04 on the owner's
> recorded decision: the script read version 1's record on Zenodo and stopped at its own "latest version" guard before
> the new-version call, so nothing was created, changed or uploaded. That guard was faulty and is corrected in departure
> D14; the erratum's text and numbers are unchanged by it.

The erratum corrects "The Oort Cloud as an External-Field-Effect Instrument: a Conditional Joint Signature with Gaia DR4",
version 1 (2026-08-16), DOI 10.5281/zenodo.21966646, concept DOI 10.5281/zenodo.21966645 (source
`opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md`). Its text began as `ERRATUM_DRAFT.md` (kept as it is) and
is built into `OORT1E_oort_erratum_2026.pdf` (5 pages) from the lanes' files at the **public commit f7df5862b4
(origin/main)**: OORT1 (with amendments A1, A2, A3), OORT3D (transfer only) and OORT4. Every commit the erratum, archive or
metadata names is on origin/main. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts
nothing.

## Files

| file | what |
|---|---|
| `FROZEN_CRITERIA.md`, `DEPARTURES.md` | the frozen criteria (committed alone first) and the append-only departures (D12: this revision) |
| `OORT1E_sources.py` | reads every number, word and short text from the lanes' files at f7df5862b4 (sha256 of each; checks each blob equals the one at the earlier local pin) |
| `OORT1E_lane_routine_values.py` / `.json` / `.out` | values **computed for this erratum from the lane's routine, not lane numbers** (alt geography, alt tangential force, alt 1/a shift); it imports OORT1's `oort1_common.py` read-only and first reproduces each canonical lane figure |
| `OORT1E_note_body.tex`, `OORT1E_build.py` | the erratum's body with placeholders, filled by key; builds TeX/PDF, Lean, metadata, plan, archive |
| `OORT1E_oort_erratum_2026.pdf` / `.tex`, `OORT1E_facts.json` | the erratum; every value, word, derived number, footing tag, reference field and printed needle |
| `OORT1E.lean`, `OORT1E_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt` | the arithmetic certificate and its mutant; each compile output starts with the sha256 of the Lean file compiled |
| `OORT1E_audit.py`, `OORT1E_audit.out`, `OORT1E_audit_MUTATE.out` | checks A1-A15 and the planted-error twins |
| `OORT1E.zenodo_v2.json`, `OORT1E.zenodo_standalone.json`, `OORT1E_version2_plan.json` | metadata for the two filing modes; exactly what version 2 would contain |
| `OORT1E_archive_2026.zip`, `OORT1E_archive_manifest.json` | the archive and its manifest (see below for what it does not hold) |
| `OORT1E_publish.py`, `OORT1E_publish_refusal_test.py`, `.out` | the gated publish script and its refusal test |
| `REVIEW_INDEPENDENT.md`, `REVIEW_RESPONSE.md` | the independent review (not edited) and the response table |

Run (Python as `caffeinate -i nice -n 17 python3 -I -B ...`, from the repository root): `OORT1E_lane_routine_values.py`,
`OORT1E_build.py`, then `OORT1E_audit.py` and `OORT1E_audit.py --twin`, then `OORT1E_publish_refusal_test.py`.

## The two filing modes, and what the owner would write

The publish script runs only on a dated owner decision file, `OWNER_DECISION_YYYY-MM-DD_<anything>.md`, dated not before
the kit's commit, **committed by itself in every commit that touches it**, **added after the kit's last commit in
history**, with no negation of filing or publishing anywhere in it, carrying **exactly one** of these two lines, as a line
of its own:

```
DECISION: file the Oort erratum as version 2 of 10.5281/zenodo.21966645
```

or

```
DECISION: publish the Oort erratum as a standalone record
```

Keep the file to the decision line and a heading: the negation guard refuses words such as "withdraw", "do not file",
"hold off", and a decision line quoted inside a code fence counts as a decision line. Then:
`python3 -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_publish.py --owner-permission-recorded <that file> --check`
(gates only, no network), and, if it passes, the same with `--publish`. `--resume <id>` needs an id, and before any upload
the deposition must be an unpublished draft of this record (version 2: concept 21966645, holding only the inherited and new
files; standalone: not the August concept, holding only the two new files).

- **Version 2 (the natural choice).** The repository's new-version flow (as in
  `closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py`): a new version of deposition 21966646 under the same
  concept DOI. The August files are inherited unchanged; the script checks their md5 and size on Zenodo before and after
  and has no delete call. Metadata `OORT1E.zenodo_v2.json`: title unchanged; version "v2 (erratum added)"; **creators:
  version 1's block unchanged** (name, affiliation and ORCID, exactly as `OORT_CLOUD_EFE_INSTRUMENT.zenodo.json` holds it),
  so a new version does not silently alter the record's creator metadata; the description opens with the erratum and keeps
  the version 1 description with each withdrawn statement marked in square brackets; the notes replace version 1's
  "stated, not derived" sentence with a pointer to W1. The owner can choose another creators block.
- **Standalone.** A new record (`OORT1E.zenodo_standalone.json`, title "Erratum to ..."), related to
  10.5281/zenodo.21966646 (isSupplementTo) and to the concept DOI (references), with the newer notes' creators block (KIL1's:
  name and affiliation). The August record is not touched; its description would not mention the erratum unless the owner
  also edits it, which this kit does not do.

## What version 2 of the record would contain

The four version-1 files, unchanged (names, md5 and sizes from Zenodo's own listing read anonymously on 2026-12-02,
`closure_2026_12_02/DR4FRZ_freeze_proof/zenodo_records.json`; each equals its local copy):

| file on the record | md5 | bytes | local copy |
|---|---|---|---|
| OORT_CLOUD_EFE_INSTRUMENT.pdf | 640493543f30f381a0d48af32d7fbee1 | 58,719 | `opus_48_extended_research/papers/pdf/OORT_CLOUD_EFE_INSTRUMENT.pdf` |
| tabby_exo_oort_a0_2026.py | 25368ef036fcfeedf4dd59ec8178abca | 12,586 | `real_research/tabby_exo_oort_a0_2026.py` |
| OORT_CLOUD_EFE_INSTRUMENT.md | 07d7d04fdf3279e872a72d8809ed8908 | 9,277 | `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md` |
| stage61_drain_reading_fork_2026.py | 8c500ece6aab0f76cc828f4852e31d33 | 14,956 | `nbody_2026/stage61_drain_reading_fork_2026.py` |

plus two added files: `OORT1E_oort_erratum_2026.pdf` and `OORT1E_archive_2026.zip`.

**What the archive holds, precisely.** The lanes' files read (as at f7df5862b4) and their criteria, results and
departures; the kit (scripts, body, facts, Lean files, metadata, plan, README, departures, review and response; the
draft text excepted). **Not in the archive**, each cited by path at a public commit in `CITED_NOT_ARCHIVED.txt` and the
manifest: amendments A1, A2 and A3 of OORT1 (A2 holds the rule that sets CODE's word), OORT1's `FETCH_LOG.md`, OORT4's
`FROZEN_CRITERIA.md` and `RESULT.md`, and `ERRATUM_DRAFT.md`, because they quote the author's private instructions; the
record-wide `STANDING.md` and `RETRACTIONS.md`, the Zenodo listing, KIL1's metadata and note body; and version 1's note
(already in the record). The owner can reverse the first group (or archive copies with the quoted words redacted).

## What a person must check before filing

References: two PROVISIONAL web look-ups by summarisers, `closure_2026_12_04/OORT1EC_citation_lookup/CITATIONS.md` (first)
and `closure_2026_12_04/REFCHK1_second_reference_check/REFCHECK.md` (second, departure D13). Each printed reference says
"read on two pages" (every printed field matched on a second page: entries 2, 4, 5, 7, 8, 9, 10, 11) or "read on one page"
(1, 3, 6). No field was filled or resolved by this kit. Still open:

1. **Entry 6, Heisler and Tremaine (1986): the author list differs between two records** (two authors on the university
   portal both look-ups read; one author, "Heisler, J.", in the DOI record). The erratum prints the two-author form with
   "author list differs between two records; to be checked at the publisher". Check it at the publisher (ScienceDirect) or
   ADS, which neither look-up could read.
2. **Entries read on one page only:** 1 (the JPL web citation: the SSD About page's form; the retrieval date 2026-12-03 is
   from the lane's fetch log and cannot be checked on a page) and 3 (the CODE web catalogue: only its own page exists;
   "fetched from apollo.astro.amu.edu.pl" is from the fetch log).
3. **Entries 12 and 13 (Matese and Whitman 1989; Matese and Lissauer 2004): bibliographic record only; content not read.**
   They are cited only as the papers usually cited for the latitude pattern. Whether they say what that implies needs a
   reading of the papers. The third classical paper (section D of REFCHECK.md) was not found on any record page and is not
   listed.
4. **"From one page" summaries in Prior work:** the 2024 paper's binding-energy sentence (the second page gave a fragment),
   the "with the external field" clause of the 2010 paper, and the 1986 tide mechanism; a person should read those
   abstracts. Neither look-up read a full text.
5. **The alt values computed from the lane's routine** (D12): x_ext, y_extN, r_M, r_eq, the alt tangential force and the
   alt 1/a shift are not lane numbers; the routine reproduces every canonical lane figure first. A person may prefer a lane
   to print them.
6. **"About 30 times"** the vertical tide is the lane's canonical figure; the lane does not state its averaging and gives
   no alt figure (the review's own estimate at peak angles is about 43 / 51).
7. **The creators block** in each mode (above): version 2 carries version 1's block unchanged; standalone carries KIL1's.
8. **The publication date** is left to Zenodo (neither metadata file sets one, as version 1's did not).
9. That version 1 is still the latest version of the concept (the script checks it at publish time and stops if not).

## Not in the lanes, therefore not in the erratum

- The registered Gaia DR4 wide-binary labels themselves (the lanes say only that no registered word changes).
- A test of the predicted shift of original 1/a against the catalogues (stated as untested; it would need its own frozen
  criteria).
- Any re-derivation of the correlated pair as version 1 computed it, of the silence bounds of its section 5, or of the
  KIC 8462852 verdict.
- An alt figure for the "about 30 times" torque ratio and for A2's selection shift (canonical template only).

## Status of the checks

See `OORT1E_build.out`, `OORT1E_audit.out`, `OORT1E_audit_MUTATE.out`, `compile.txt`, `compile_MUTATE.txt` and
`OORT1E_publish_refusal_test.out`.
