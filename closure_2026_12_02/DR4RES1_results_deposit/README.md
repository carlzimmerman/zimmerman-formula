# DR4RES1: deposit kit for the final Gaia DR4 results

Prepared 2026-12-02 (Gaia DR4 release day), before the wide-binary result exists. The kit builds, audits and (on a
person's command only) publishes one new Zenodo record of the record's final Gaia DR4 results, citing the pre-data
registrations (DR4REC1, DR4OC1 and its versions, SBP1). Permission and its scope:
`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md`. Nothing has been published; the publish
script has never been run except for its refusal paths, with the network disabled.

kappa = 1/2 FITTED; footings never pooled; a Newton-side result is "survives", never "confirmed"; NOT DIAGNOSTIC and
LEVEL are neither wins nor losses; "self-built only" beside every like-for-like label. Nothing here says the data favour
the framework. The kit adds no verdict word: every label in the note is a frozen scorer's printed word.

## EARLY NOTE (version 1 of the results record; decision 2026-12-02j) -- used first

As soon as the registered primary fit exists (step O9 on the G8 catalogue), from the repository root:

```
# 1. build (refuses unless both footings' fit lines are present once each and parse; must end "EARLY NOTE BUILD: EARLY NOTE BUILT")
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py --early-note [--neighbours-manifest <path>]
# 2. audit and twins (must end "EARLY AUDIT: PASS" and "3 of 3 twins bite"); then commit the fit lines and early_note/ (explicit paths)
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.py --early-note | tee closure_2026_12_02/DR4RES1_results_deposit/early_note/DR4RES1_early_audit.out
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.py --early-note --twin
# 3. publish (a person runs it; --check first)
python3 -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py --early-note \
  --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md \
  --final-confirmed-by-release-session "<the release session's words that the primary fit is final>" \
  --fit-lines-reproduced-sha256 <sha256 of the independent re-run's fit lines> --publish | tee closure_2026_12_02/DR4RES1_results_deposit/early_note/publish_early_<date>.out
```

- Inputs (read-only): `pipeline_dr4_fitlines.out` (fit line and `[7(e)]` lines per footing), `pipeline_dr4.log` (pair count as
  printed), `wide_binaries_dr4.csv` (rows, sha256), `G3_chunk_sha256.txt`, `G8_primary_build.json` (cut flow; lines beginning
  `DP9:` skipped), the neighbours manifest (sha256 and transport line). `amdt14_dr4.out` and `arm_c_dr4.out` are not read.
- The note: two pages; the fit line and `[7(e)]` lines verbatim per footing; counts and hashes; cut flow; the fixed paragraph
  of item 2; the decision files of 2026-12-02 (globbed, the two deposit permissions apart), the release-folder notes and the
  departure files with their item ids, all read from disk. `DR4RES1_early.lean` certifies only that each printed `[7(e)]`
  distance equals (gamma-hat minus the reference) over sigma_fit to the printed precision; its twin negates every theorem.
- Publish writes `early_note/DR4RES1_record_v1.json` (deposition id, DOI, concept, file md5). The full results then publish as
  a NEW VERSION of that record (`actions/newversion`, early-note PDF kept and its md5 checked), as DR4OC1 v1.1 / v1.2 did.
- `--rehearsal-dr3` builds the same note from the DR3 dry-run files into `early_note_REHEARSAL_DR3_NOT_A_RESULT/`, watermarked
  "FORMAT REHEARSAL ON DR3, NOT A RESULT, NOT FOR DEPOSIT" on every page and in the metadata title; that folder is excluded
  from the full archive and the publish script never reads it.

## EARLY NOTE WITH FIGURES (version 1.1 of the results record; decision 2026-12-02k)

The same note plus four figures, built into `early_note_v1_1/` (`early_note/` is never touched by this mode):

```
# 1. build (must end "EARLY NOTE BUILD: EARLY NOTE WITH FIGURES BUILT")
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py --early-note --figures --neighbours-manifest dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/neighbours_manifest_dr4.json
# 2. audit (must end "EARLY AUDIT: PASS (11 of 11 checks pass)") and twins (must end "4 of 4 twins bite"); commit early_note_v1_1/ (explicit paths)
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.py --early-note --figures | tee closure_2026_12_02/DR4RES1_results_deposit/early_note_v1_1/DR4RES1_early_audit.out
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.py --early-note --figures --twin
# 3. publish as a NEW VERSION of the version-1.0 record (a person runs it; --check first)
python3 -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py --early-note --figures \
  --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02j_DR4_EARLY_NOTE_DEPOSIT.md \
  --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02k_DR4_NOTE_WITH_FIGURES.md \
  --final-confirmed-by-release-session "<the release session's words that the primary fit is final>" \
  --fit-lines-reproduced-sha256 <sha256 of the independent re-run's fit lines> \
  --new-version-of-deposition <deposition_id of early_note/DR4RES1_record_v1.json> --check
```

- `DR4RES1_early_figures.py` (called by the generator): fig1 the fit per footing with the registered values that footing's
  own `[7(e)]` lines name (Newton, the four Amendment 10 anchors, the two quoted thresholds; labels in the pipeline's own
  wording); fig2 the two projections per footing; fig3 the cut flow of `G8_primary_build.json`; fig4 the catalogue's columns
  as distributions (separation, distance, and v_perp / v_c against separation with the frozen pipeline's G, MSUN, KAU and
  VTCAP, imported as `build_catalog.py` does; the import runs no fit). Bin edges: the limits of the separation and distance
  cuts named in the cut flow, VTCAP for the velocity; the bin counts (20, 25, 24) are a plotting choice. Each `figN_data.json`
  holds the plotted values, the sources with sha256, and every text string read back from the drawn figure. Figure PDFs
  are byte-for-byte reproducible.
- Audit: E3 / E4 also cover the captions and every figure text; E6 the figure data files and the manifest; **E11** recomputes
  every plotted value with the audit's own code (pipeline constants parsed from its source text, counts by bisection) and
  requires equality with the data files, checks the figure and data sha256 against the manifest, the sources' sha256, the
  inclusion of each figure, and the figure PDFs' own text (pdftotext) for forbidden and label words. Twin **T4** alters one
  plotted value in a scratch copy of the figures; E11 must fail on the recomputation.
- Publish: `actions/newversion` on version 1.0's deposition; the version-1.0 PDF is kept (md5 checked) and
  `DR4RES1_early_note_v1_1.pdf` added; writes `early_note_v1_1/DR4RES1_record_v1_1.json`; the full results then publish as a new
  version of version 1.1. `--rehearsal-dr3 --figures` builds `early_note_REHEARSAL_DR3_NOT_A_RESULT_v1_1/` (watermark on every
  page and in every figure); the publish script never reads it and refuses any manifest marked rehearsal.

## FULL RESULTS (version 2.0 of the results record; decision 2026-12-02f), first built on the real files 2026-12-02

The commands are those of "The three commands for release" below. What version 2.0 adds (all in `DR4RES1_full_extras.py`,
called by the generator; every value a fact read from a named file):

- Page one in plain words before the registrations: what was tested, gamma-hat per footing with sigma_fit, sigma_sys(b) and the
  total, the registered label, the outcome map's own UNDECIDED sentence (once) and the release-day file's plain sentence, what is
  still owed (the full archive comparison of the cones; DR4NZ1 if its RESULT.md is absent at build time).
- ERRATUM section (anisotropy frame defect; `NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md`, DR4AN1), stated before the detail; the
  v1.1 projections figure is repeated as Figure 2 with the erratum in its caption.
- Registered results added: DR4BR1's branch name per footing (read from DR4HIS1's `wb_score_dr4.out`, which ran the rule; said so),
  the stability sentence of `RESULT_2026-12-02.md` / `RESULT_WIDE_BINARIES_2026-12-02.md`, the C7 spot-check line of
  `w3_spotcheck_EARLY.json`, the release folder's NOTE files and every 12-02 owner decision by name; DR4SF1's departures listed.
- Section POST HOC, INFORMATION ONLY: DR4HIS1, ARA5, AST1, DR4AN1, DR4NZ1 (picked up automatically when its RESULT.md has the
  word table; otherwise "not finished when this version was built"). Theory-construction lanes (ARA1-ARA4, ARA6) are not reported.
- Figures (`figures/`): 1-4 of version 1.1 (`DR4RES1_early_figures.py`, unchanged), 5 the registered label per footing, 6 the
  seven registered r_b bins (left, nothing fitted) and ARA5's templates (middle and right, marked post hoc), 7 the ladder shifts.
- Lean: 16 theorems on the PRINTED numbers of `outcome_map_dr4.out` (total sigma, both distances, three edges, the label rows,
  R below its kill line), each with a failing twin; half a unit of the fourth decimal (0.00005) is allowed as a structural literal.
- Build: git-ignored files (run logs) are excluded from the archive with their sha256 (they can never be committed, so F1 could never pass with them).
- Audit: C15 recomputes every plotted value (figures 1-4 by the early audit's code, 5-7 by the audit's own) and reads the figure
  text; C16 the wording rules (no confirm / support / favour / rule-out sentence outside the frozen labels and the owner's quoted
  words, every post hoc item says so, UNDECIDED explained once, page one carries both footings' numbers and labels, the erratum
  present before the detail, no theory-construction lane). Twins T4 (one plotted value) and T5 (a wording sentence): 5 of 5.
- Publish: the full path is a new version of version 1.1 (`early_note_v1_1/DR4RES1_record_v1_1.json`); a new gate checks that
  receipt lists exactly the two earlier PDFs and that the local copies have their md5 and size, that the metadata version is
  "2.0 (full results)" and that no v2.0 receipt exists; publish writes `DR4RES1_record_v2_0.json`.

## How it works

- `DR4RES1_required.json`: the files a FINAL build needs (wide-binary outputs named as `dr4_release_day.sh` writes
  them, CFG816's once-only file, the Milky Way result and its captures, the ledger, the correction, the freeze proof,
  the permission). Two are conditional (fallback counts only if the NSS-off rung is IMPLEMENTED; `sepbins_dr4.json`
  only if `sepbins_status.txt` says RUN).
- `DR4RES1_build.py`: refuses (exit 3, nothing written) if a required file is missing, unless `--dry-run-partial`;
  runs `DR4LED1/ledger_fill.py` read-only on the release folder into `ledger/`; runs `DR4RES1_generate.py`; compiles
  the PDF with tectonic (cached resources only, network-deny sandbox) and the Lean certificate and its twin (`lake env
  lean` in `fable_independent_2026/lean_2026`, same sandbox); records the sha256 of every data product (archive extract
  chunks, proper-motion files, catalogue, pair table and cones when they exist; checked against the file when it is on
  this machine); writes `DR4RES1_archive_2026.zip` and `DR4RES1_archive_manifest.json`. Last line of
  `DR4RES1_build.out`: `BUILD: FINAL`, `BUILD: PARTIAL (...)` or `BUILD: FAILED (...)`.
- `DR4RES1_generate.py`: writes `DR4RES1_gaia_dr4_results_2026.tex`, `DR4RES1.lean`, `DR4RES1_MUTATE.lean`,
  `DR4RES1.zenodo.json` and `DR4RES1_facts.json`. Every number, quote and label is a "fact" read from a named file by a
  recorded recipe (regex, JSON path, owner quote, ledger cell, sha256) or computed from other facts (`sub`,
  `band_dist` = MWB1's `dist()`); comparison words ("farther", "below") are chosen from the numbers and certified in
  Lean. The wide-binary section and its Lean theorems appear only when `outcome_map_dr4.json/.out` exist.
- `DR4RES1_audit.py`: own re-reading code (imports nothing of the kit or the record); checks C1-C14 (ledger
  reproducible; every fact re-read; every .tex value equal to its source; labels in the frozen vocabulary of
  `ledger_spec.json`; "self-built only" on every LFL1 label; no bare number outside the fact macros; forbidden wording;
  no home path / e-mail / token / personal communication anywhere, every archive member included; zip = manifest =
  disk; the PARTIAL mark exactly when a required file is missing; Lean literals = facts, compile exit 0, every twin
  theorem fails; PDF built from this .tex; Zenodo creators, licence, keywords as DR4OC1 v1.2's and every registration
  cited; the detail file's labels equal the scorers'). `--final` adds: FINAL, nothing missing, every member equal to the
  committed copy at HEAD (checked live), the wide-binary part present.
- `DR4RES1_audit_twin.py`: three planted faults in scratch copies (one number, the PARTIAL mark, the word
  "confirmed"); each must make the audit fail (`DR4RES1_audit_MUTATE.out`).
- `DR4RES1_wb_codepath_test.py`: before any DR4 wide-binary file exists, runs the generator, tectonic and Lean on the
  DR3 dry-run outcome map and on seven synthetic outputs written by the frozen scorer itself, one per label branch;
  NON-SCORING, nothing kept but PASS / FAIL counts (`DR4RES1_wb_codepath_test.out`).
- `DR4RES1_publish.py`: hard interlock first (below); `--check` = gates only; `--publish` = gates, then a new record:
  upload the PDF and the zip, read back the draft's files (exactly two, md5 and size equal), metadata, publish, read
  back again. Token mechanism as the earlier deposits: `token()` and the HTTP helpers are imported from
  `closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_zenodo_publish.py`; the kit never reads or prints it.
- `DR4RES1_publish_refusal_test.py`: the refusal paths only, sockets disabled, opening a token or credentials file
  turned into an error (`DR4RES1_publish_refusal_test.out`, 11 of 11).

## The three commands for release (from the repository root)

Before step 1: the release-day session has written every required file, and every file the archive will hold is
committed (explicit paths only). Optional ledger captures (`--branch-out`, `--stopped-out`, `--vet1-out`) are passed to
the build when the release session has written them.

```
# 1. build (must end "BUILD: FINAL"); then commit the kit's generated files with explicit paths
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_build.py

# 2. audit (must end "AUDIT: PASS") and the twins (must end "3 of 3 twins bite")
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.py --final | tee closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit.out
python3 -I -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_audit_twin.py

# 3. publish (a person runs it; --check first, then --publish)
python3 -B closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_publish.py \
  --owner-permission-recorded prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02f_DR4_RESULTS_DEPOSIT.md \
  --final-confirmed-by-release-session "<the release-day session's own words that the results are final>" \
  --publish | tee closure_2026_12_02/DR4RES1_results_deposit/publish_<date>.out
```

If the build is rerun after the commit, commit again before step 2 (the audit compares every member with HEAD).

## What "final" requires

1. Every file of `DR4RES1_required.json` exists (the dry run lists fifteen wide-binary files still missing).
2. `ledger_fill.py` reports no PARSE FAILED and no VOCAB FAIL row.
3. The Lean certificate compiles (exit 0) and every theorem of its twin fails; the PDF compiles offline.
4. The release-day session says, in its own words, that the results are final (passed to the publish script).
5. `DR4RES1_audit.py --final` passes on committed files, and the twins bite.

## What a person must read before publishing

- The whole PDF, and the wide-binary section side by side with `release_2026_12_02/RESULT_2026-12-02.md` (the kit
  never reads the RESULT's prose, only the scorers' files; any difference between them must be resolved first).
- The ledger's NEEDS LEAD items (`ledger/LEDGER_DR4RES1.md`: MW1-MW5 qualifier and radial range, MW21 / MW22, W9) and
  the five BY HAND rows: the note shows them as the ledger reads them and decides none.
- `DR4RES1.zenodo.json` (title, description, related identifiers).
- The manifest's `excluded` list (files left out and why) and `data_product_notes` (recorded hashes that differ from a
  file now).
- The owner's words quoted in the departures section (they are verbatim, informal wording included).
- That the DR4LFC1 correction is stated in the note but the registration DR4OC1 is not given a new version (that needs a
  further word from the owner, decision 12-02f "Not covered").
