# OORT1E: erratum to the August Oort-cloud note (DRAFT, NOT FILED)

> **DRAFT, NOT FILED.** Nothing is deposited. Zenodo has never been contacted by this kit and no token has been read.
> Filing is the owner's act and needs his separate, recorded decision (below).

The erratum corrects "The Oort Cloud as an External-Field-Effect Instrument: a Conditional Joint Signature with Gaia DR4",
version v1 (2026-08-16), DOI 10.5281/zenodo.21966646, concept DOI 10.5281/zenodo.21966645 (source
`opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md`). Its text is `ERRATUM_DRAFT.md` (kept as it is), built
into `OORT1E_oort_erratum_2026.pdf` (4 pages) from the lanes' files: OORT1 (with amendments A1, A2, A3), OORT3D (transfer
only) and OORT4. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Files

| file | what |
|---|---|
| `FROZEN_CRITERIA.md` | committed alone first: content, rules, numbers and files, checks, twins, Lean statements, filing modes |
| `OORT1E_sources.py` | reads every number, word and short text from the lanes' files at the pinned commit 90e9f2b914 (sha256 of each) |
| `OORT1E_note_body.tex`, `OORT1E_build.py` | the erratum's body with placeholders, filled by key; builds TeX/PDF, Lean, metadata, plan, archive |
| `OORT1E_oort_erratum_2026.pdf` / `.tex` | the erratum |
| `OORT1E_facts.json` | every value, word, derived number and printed needle |
| `OORT1E.lean`, `OORT1E_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt` | the arithmetic certificate and its every-theorem-negated mutant |
| `OORT1E_audit.py`, `OORT1E_audit.out`, `OORT1E_audit_MUTATE.out` | checks A1-A15 and the 12 planted-error twins |
| `OORT1E.zenodo_v2.json`, `OORT1E.zenodo_standalone.json` | metadata for the two filing modes |
| `OORT1E_version2_plan.json` | exactly what version 2 of the record would contain |
| `OORT1E_archive_2026.zip`, `OORT1E_archive_manifest.json` | the analysis files read and the kit, with sha256 |
| `OORT1E_publish.py`, `OORT1E_publish_refusal_test.py`, `.out` | the gated publish script and its refusal test |
| `DEPARTURES.md` | where the draft and the lanes disagreed (the lanes govern), and the kit's departures |

Run (Python as `caffeinate -i nice -n 17 python3 -I -B ...`, from the repository root): `OORT1E_build.py`, then
`OORT1E_audit.py` and `OORT1E_audit.py --twin`, then `OORT1E_publish_refusal_test.py`.

## The two filing modes, and what the owner would write

The publish script runs only on a dated owner decision file, `OWNER_DECISION_YYYY-MM-DD_<anything>.md`, dated not before
the kit's commit, **committed by itself**, with no negation of filing or publishing anywhere in it, carrying **exactly one**
of these two lines, as a line of its own:

```
DECISION: file the Oort erratum as version 2 of 10.5281/zenodo.21966645
```

or

```
DECISION: publish the Oort erratum as a standalone record
```

Then: `python3 -B closure_2026_12_03/OORT1E_oort_note_erratum_DRAFT/OORT1E_publish.py --owner-permission-recorded <that file> --check`
(gates only, no network), and, if it passes, the same with `--publish`.

- **Version 2 (the natural choice).** The repository's new-version flow (as in
  `closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py`): a new version of deposition 21966646 under the same
  concept DOI. The August files are inherited unchanged; the script checks their md5 and size on Zenodo before and after
  and has no delete call. Metadata: `OORT1E.zenodo_v2.json` (title unchanged; version "v2 (erratum added)"; the description
  opens with the erratum and keeps the version 1 description, marked as withdrawn where the erratum withdraws it).
- **Standalone.** A new record (`OORT1E.zenodo_standalone.json`, title "Erratum to ..."), related to
  10.5281/zenodo.21966646 (isSupplementTo) and to the concept DOI (references). The August record is not touched; its
  description would then not mention the erratum unless the owner also edits it, which this kit does not do.

## What version 2 of the record would contain

The four version-1 files, unchanged (names, md5 and sizes from Zenodo's own listing read anonymously on 2026-12-02,
`closure_2026_12_02/DR4FRZ_freeze_proof/zenodo_records.json`; each equals its local copy in this repository):

| file on the record | md5 | bytes | local copy |
|---|---|---|---|
| OORT_CLOUD_EFE_INSTRUMENT.pdf | 640493543f30f381a0d48af32d7fbee1 | 58,719 | `opus_48_extended_research/papers/pdf/OORT_CLOUD_EFE_INSTRUMENT.pdf` |
| tabby_exo_oort_a0_2026.py | 25368ef036fcfeedf4dd59ec8178abca | 12,586 | `real_research/tabby_exo_oort_a0_2026.py` |
| OORT_CLOUD_EFE_INSTRUMENT.md | 07d7d04fdf3279e872a72d8809ed8908 | 9,277 | `opus_48_extended_research/papers/OORT_CLOUD_EFE_INSTRUMENT.md` |
| stage61_drain_reading_fork_2026.py | 8c500ece6aab0f76cc828f4852e31d33 | 14,956 | `nbody_2026/stage61_drain_reading_fork_2026.py` |

plus two added files: `OORT1E_oort_erratum_2026.pdf` (the erratum) and `OORT1E_archive_2026.zip` (the lanes' files read,
at the pinned commit; their criteria, amendments, results and departures; the kit). The version-1 metadata and deposit
script are in the repository (`OORT_CLOUD_EFE_INSTRUMENT.zenodo.json`, `zenodo_newdeposit_oort.py`); the deposit script
reads a token and is not used or copied here.

## What a person must check before filing

1. **The references.** The erratum's three catalogue entries are copied verbatim from OORT1's `FETCH_LOG.md` (what the
   lanes recorded at download); no field was filled from memory and none was looked up. Each needs a check against its
   source (authors, year, paper, URL), and the catalogue publications themselves are not cited.
2. **The unselected-sky values** (DEPARTURES D10): `RESULT.md` prints Newton +0.103 and form B +0.100 (the erratum quotes
   these); `oort1_forecast.json` holds 0.1043 and 0.1005. Which estimator the table used is not stated in the lane.
3. **The ORCID.** The version-1 record's creators carried an ORCID; both metadata files here copy KIL1's creators exactly
   (name and affiliation, no ORCID), as instructed. In version-2 mode that would drop the ORCID from the record's metadata;
   the owner may want it back (one field).
4. **Files quoting the owner's chat words are cited, not archived** (`OORT1E_archive_manifest.json`, `CITED_NOT_ARCHIVED.txt`
   in the archive): the draft text, amendments A1-A3, OORT1's fetch log, OORT4's criteria and result. Record-wide files
   (`STANDING.md`, `RETRACTIONS.md`), the Zenodo listing and KIL1's metadata are cited too. The owner can reverse this.
5. **The publication date** is left to Zenodo (neither metadata file sets one, as version 1's did not).
6. That version 1 is still the latest version of the concept (the script checks it at publish time and stops if not).

## Not in the lanes, therefore not in the erratum

- An alt-footing value of the -9.6e-5 AU^-1 shift of original 1/a (the lane gives the canonical one only).
- A footing split of the torque figures (0.20-0.21 of the Newtonian pull; about 30 times the vertical tide).
- The registered Gaia DR4 wide-binary labels themselves (the lanes say only that no registered word changes).
- Any re-derivation of the correlated pair as version 1 computed it, or of the silence bounds of its section 5.

## Status of the checks

See `OORT1E_build.out`, `OORT1E_audit.out`, `OORT1E_audit_MUTATE.out`, `compile.txt`, `compile_MUTATE.txt` and
`OORT1E_publish_refusal_test.out`. The kit has not been independently reviewed; the coordinating session arranges that.
