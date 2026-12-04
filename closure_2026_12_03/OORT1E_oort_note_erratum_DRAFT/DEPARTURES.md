# OORT1E departures (append-only; DRAFT, NOT FILED)

Each entry records a place where `ERRATUM_DRAFT.md` (this folder, left as it is) and a lane file disagree, or where the
kit departs from `FROZEN_CRITERIA.md`. Where the draft and a lane file disagree, the lane file governs.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Draft against the lane files (found while writing the criteria and the kit, before the facts file was built)

- **D1. The interval's upper end.** Draft (and OORT1 `RESULT.md` prose): "[-0.079, +0.062]". `oort1_data_code_result.json`:
  V = 0.06145, which rounds to +0.061 at three decimals. The kit prints both ends to four decimals from the json:
  [-0.0792, +0.0615]. The json governs.
- **D2. OORT4's distance from the unscreened value.** Draft: "1.9 sigma above the unscreened value" (one figure). `oort4_result.json`:
  +1.91 (canonical) / +1.97 (alt). The kit prints both footings.
- **D3. OORT4's deficit.** Draft: "5.3 sigma from none". `oort4_result.json` / `RESULT.md`: -5.33 sigma from the no-deficit
  prediction E_b = -0.0043 (not from zero), and +1.17 / +1.22 sigma from the largest modelled deficit E_a. The kit prints
  both distances, per footing, and puts OORT4's frozen word first (the draft did not quote it).
- **D4. The kappa input.** Draft: only the H0-consistent value 0.58 +- 0.18. `STANDING.md` (correction of 2026-10-19) also
  gives the record's current combined value, 0.417 +- 0.095 (CFG493). The kit adds it.
- **D5. The correlated pair.** Draft (item 3): the idea "has not been re-derived and is not tested by anything here". OORT1
  (criteria section 2, `RESULT.md`) tested one reading of it, a slight boost scaled by gamma_WB = 1.08 (a reading, not the
  note's computation), which erases the pattern too (+0.009 / +0.012). The kit says so, and says that the pair as version 1
  computed it was not re-derived.
- **D6. Form B's departure.** Draft: "its departure is 6e-9 of the unscreened one". OORT1 criteria: form B's solar
  quadrupole Q2 is 6e-9 of the unscreened value (screen L* 24 pc). The kit uses the lane's wording.
- **D7. The DR4 labels.** Draft (limits): "The registered Gaia DR4 wide-binary labels are unchanged (UNDECIDED on both
  footings)". The OORT lanes say only "No registered Gaia DR4 word changes" and do not state the labels; the kit uses that
  sentence and leaves the label out.
- **D8. Powers.** Draft: "0.09 / 0.10", "0.12 / 0.12", "0.62 / 0.62". Json: 0.091 / 0.102, 0.121 / 0.120, 0.620 / 0.618. The
  kit prints the json values; the second reading's 180 comets get their powers too (0.380 / 0.361).
- **D9. The control against the new comets.** Draft: "as high as the new comets"; OORT1 `RESULT.md` plain words: "almost as
  high". Numbers: V_ctrl = +0.0726 > V = +0.0615. The kit says "higher than the new comets' V" (certified in Lean).
- **D10. Unselected-sky values (two lane files differ; no draft error).** OORT1 `FROZEN_CRITERIA.md` section 2 and `RESULT.md`
  print Newton +0.103, form B +0.100, unscreened +0.006 / +0.005, slight +0.009 / +0.012; `oort1_forecast.json`
  (`templates.*.V_nosel`) holds 0.1043, 0.1005, 0.0057 / 0.0046, 0.0091 / 0.0115, which round to +0.104, +0.101, +0.006 /
  +0.005, +0.009 / +0.011. The kit quotes `RESULT.md`'s table (the lane's stated predictions) and lists the difference in
  the README for a person to settle; it computes nothing from either.
- **D11. Figures the lanes do not split by footing.** The tangential-force fraction (0.20-0.21) and "about 30 times" the
  vertical tide are given by the lane without a footing; the 1/a shift -9.6e-5 AU^-1 is given for the canonical footing
  only. The kit prints them as the lane does and says so; no alt figure is computed.

## Departures from FROZEN_CRITERIA.md

- **K1 (build).** The archive holds the lanes' files as their bytes at the pinned commit (90e9f2b914), not their copies at
  HEAD; the kit's own files are archived from disk and the publish gate checks them against HEAD. A3 checks that the lane
  files have not changed at HEAD since the pin. Stated here because section 3 names the pin for the sources only.
- **K2 (build).** The Lean list of section 5 gained four statements that the erratum also makes: the reproduced canonical
  ratio rounds like version 1's (item 1 of section 5 already), the overlap counts (81 of 87; 261 - 81 = 180; 261 + 51 <= 369),
  OORT3D's transfer maxima below the measured values, and B_T equal on both footings. Item 8's "about +0.04" is certified as
  stated; the erratum prints the two values to four decimals (+0.0057, +0.0385).
- **K3 (build).** A15 also checks the page count (3 to 4), which the criteria state in section 1.

## D12. Revision after the independent review (committed alone, before the rebuild)

Review: `REVIEW_INDEPENDENT.md` (3 MUST FIX, 15 SHOULD FIX, 9 OPTIONAL; not edited). Checked reference list:
`closure_2026_12_04/OORT1EC_citation_lookup/CITATIONS.md` (PROVISIONAL web look-ups). Decisions M1, M2, M3, S10, S11, S7 and
S4 were taken by the coordinating session. These statements of `FROZEN_CRITERIA.md` change, and why:

- **Section 1, author block.** Version-2 mode carries version 1's creators block unchanged, exactly as
  `OORT_CLOUD_EFE_INSTRUMENT.zenodo.json` holds it (a new version must not silently alter the record's creator metadata;
  S10). Standalone mode and the PDF's author line keep KIL1's block. Licence unchanged (cc-by-4.0 in both).
- **Section 1, length.** At most 5 pages (was 3 to 4), to carry the definitions, the prior-work paragraph and the
  energy-channel sentence the review asks for.
- **Section 2, content.** (a) "What stands" no longer keeps version 1's section 3 margin: the slack product is unchanged
  arithmetic, but "6.7 orders" and "the ~0.17 signal" were priced against the figure withdrawn in item 1 and are withdrawn
  with it; the qualitative verdict was not re-examined (M1). (b) The geography bullet is restricted to the canonical
  footing; version 1's alt-footing zone figures were canonical values carried over (M2). (c) The prior-art flag is
  replaced by a "Prior work" paragraph built only from CITATIONS.md entries READ ON THE PAGE (PARTLY READ entries: only the
  fields marked seen, labelled "partly checked"), limited to what that file records from each abstract (S7). (d) New
  statements: the lanes did not test the predicted shift of original 1/a against the catalogues' values, with the 2024
  paper's reported result beside it, ungraded (S4); OORT4's frozen framing of reading (b) before its post-result reading
  (S5); sample definitions and the complete list of unmodelled effects (S6); the status of the correlated pair under form B
  (S8); plain-word definitions of every record term (S15). (e) The withdrawn items are numbered W1-W3 (S9).
- **Section 2, references.** No longer only FETCH_LOG.md: the catalogue papers and the database's web citation come from
  CITATIONS.md (READ ON THE PAGE, or PARTLY READ with seen fields only); FETCH_LOG.md still gives the versions and hosts
  fetched.
- **Section 3, pin.** Sources are read at **origin/main f7df5862b4** (was the local commit 90e9f2b914, which is not on the
  public branch; M3). The build verifies that every source blob at f7df5862b4 equals the blob read at 90e9f2b914. Every
  commit the erratum, archive or metadata names is on origin/main; the local-hash column is dropped.
- **Section 3, numbers.** (a) Unselected-sky V: the values of `oort1_forecast.json` with their effective template sizes;
  the criteria table's +0.103 / +0.100 are named as what it printed (S11; replaces D10's choice). (b) Footing labels on every
  figure the lanes give for one footing only (S1). (c) **Computed for this erratum from the lane's routine, not lane
  numbers:** x_ext, y_extN, the equality radius r_eq and r_eq / r_M per footing; the tangential-force fraction at 45 deg
  per footing; the shift of original 1/a per footing; by `OORT1E_lane_routine_values.py`, which imports OORT1's
  `oort1_common.py` read-only (its blob checked equal to origin/main's) and reproduces each canonical lane figure before
  printing an alt one (M2; S1, S4 by the same route). (d) Every fact carries a footing tag (canonical / alt / both / none).
- **Section 4, audit.** A3 against the origin pin; A7 ties `compile.txt` to the sha256 of the Lean file it compiled; A9's
  home-path check covers any platform and the username; A10 checks the creators per mode; A11 applies footing rules to
  text facts through the footing tags; A14 checks references against CITATIONS.md. Twins gain: a `compile.txt` for another
  Lean file; a canonical-only figure printed without its footing label.
- **Section 5, Lean.** The A2 rounding statement is dropped (the erratum prints the values; O6). Added: the alt geography
  arithmetic (r_eq / r_M), the loss-cone ratio of S2, form B's quadrupole ratio on both footings, the overlap bound of O3.
- **Section 6, gate.** Every commit that touched the decision file must touch only that file; its adding commit must
  descend from the kit's last commit (not only a later file-name date); `--resume` needs an id and the deposition must be
  shown to belong to this record (v2: unpublished draft of concept 21966645; standalone: unpublished, holding no files but
  the two) before any upload. The refusal test covers each.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D13. Second reference check (committed alone, before the rebuild)

Input: `closure_2026_12_04/REFCHK1_second_reference_check/REFCHECK.md` (origin 87d265a414; PROVISIONAL web look-ups), its
kit 2 table and sections B, C and D. It is read at 87d265a414 (a descendant of the lane pin f7df5862b4, on origin/main);
the lane sources stay pinned at f7df5862b4. What changes, and why:

- **Reference labels.** Each entry carries how often it was read: "read on two pages" where REFCHECK.md's kit 2 table
  matches every printed field on a second page (its entries 2, 4, 5, 7, 8, 9, 10, 11); "read on one page" for the
  others (1, the JPL web citation; 3, the CODE web page). Entry 6 (the 1986 tide paper) keeps what the erratum prints and
  adds "author list differs between two records; to be checked at the publisher" (REFCHECK.md: two authors on the
  university portal, one in the DOI record); the README lists it. No field is filled or resolved here.
- **Prior work.** The 2017 preprint's summary gains REFCHECK.md's qualifier (candidate outer-cloud comets that migrated
  inward, to 10,000 au) and "no journal version seen" (its section C5). Summaries that REFCHECK.md says rest on a single
  page or a fragment are labelled "from one page": the 2024 binding-energy sentence (a fragment on the second page), the
  "with the external field" clause of the 2010 paper (first page only) and the 1986 mechanism (one page only).
- **Latitude-pattern papers.** Matese and Whitman (1989) and Matese and Lissauer (2004) are added to the reference list
  with the fields REFCHECK.md section D gives from DOI records, labelled "bibliographic record only; content not read",
  and cited as "the papers usually cited for it, not read here"; the third (section D: no record page) is still stated
  as not found and is not listed.
- **Audit.** A14 checks the reference list against both look-up files: every printed field in CITATIONS.md or
  REFCHECK.md (section D fields in REFCHECK.md), each label consistent with REFCHECK.md's kit 2 verdicts, the DIFFERS
  note on entry 6, and the "bibliographic record only" label on the section D entries. A3 also checks REFCHECK.md's
  blob at 87d265a414 and that commit on origin/main.
- **Length.** Still at most 5 pages.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D14. The publish script's "latest version" guard corrected after the first filing attempt (committed alone, before the rebuild)

What happened on 2026-12-04. With the owner's dated decision for version 2 committed and every gate passing in `--check`,
`OORT1E_publish.py --publish` stopped at its own guard with the message that version 1 is not the latest version of the
concept. It stopped before the new-version call: nothing was created, changed or uploaded on Zenodo. The public record,
read without credentials the same hour, lists one version only for concept 10.5281/zenodo.21966645, and that version is
version 1 (record 21966646, the four August files).

The fault. Zenodo's `links.latest` on a deposition is a pointer address of the form `.../records/<id>/versions/latest`.
The guard compared the end of that address with the deposition number, so it could never be satisfied, whatever the state
of the record. The refusal test had no case for it, because the test never reaches the server.

The correction, and nothing else:

- `OORT1E_publish.py`: the guard now resolves the pointer (one GET with the same helper) and compares the record it
  returns with version 1: status 200, record id 21966646, and concept 21966645 by `conceptrecid` or `conceptdoi`. The
  comparison is a pure function, `latest_is_version_1(status, record)`. If the pointer resolves to anything else the
  script stops with the same message as before, now naming what it resolved to. The guard still runs before the
  new-version call; no other line of the publish path changes.
- `OORT1E_publish_refusal_test.py`: a new part exercises `latest_is_version_1` offline on fixture records (version 1
  itself; a later version of the same concept; a record of another concept; a non-200 answer; an empty answer), with the
  same counters showing no network call and no token or helper open.
- The archive and its manifest are rebuilt, because the two files above are kit files inside the archive. The build's md5
  lines for the archive change with it.

What does not change: the erratum's text and every number in it, the facts file, the Lean certificate, the metadata, the
version-2 plan (the four version 1 files inherited, two files added, none removed), the lane pin and the reference pins.

The first decision file for version 2 was committed before this revision, so by the script's own history rule it no longer
opens the gate. The owner's word on this correction is recorded in a new dated decision file committed by itself after the
revised kit; this file is cited there by path and commit.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
