# NOGO1 kit, version 1.2 (2026-11-29): DEPOSITED

**DOI 10.5281/zenodo.24651726**, a new version of 10.5281/zenodo.24517095 (version 1.1) under concept
10.5281/zenodo.24504172; version 1.0 is 10.5281/zenodo.24504173. Title unchanged: "A No-Go for the Counted-Once Halo of a
Conserved Cold Field". Published 2026-11-29 07:33 EST on the owner's word of that morning: "publish to zenodo but dont push to
repo". Untracked (commit freeze until Gaia DR4): nothing committed, nothing pushed. kappa = 1/2 FITTED; not theory closed.
Adopts nothing. Nothing here says the data favour the framework.

- **Public record read back:** version 1.2, open, CC BY 4.0, publication date 2026-11-29, 2 files; the PDF (111,939 bytes)
  and the supplement zip (2,091,062 bytes) equal the local files by size and md5; the version list is 1.2, 1.1, 1.0 and the
  concept record resolves to 1.2 (`readback.json`; versions 1.0 and 1.1's logs and read-backs are kept beside it).
- **Note** (`NOGO1_counted_once_halo_no_go_2026.tex`, 13 pages; `tectonic -C` exit 0, no warning): version 1.1's TeX with
  - date line "29 November 2026, version 1.2"; seven sentences added to the abstract;
  - new section "Lanes added in version 1.2": FLH1 (EMPTY), OUT1 (NO OUTLET IN THE ACTION AS WRITTEN), CKC1 (NO CARRIER
    IN THE CLASS), TCM1 (NO CONSTRUCT), AEK1 (EMPTY, the nearest miss), each with its numbers on both footings, what is
    frozen and what is post hoc, and a Lean line; and the lead's checks;
  - new section "Closure statement": in the record's member sense the joint is closed, not constructible in form B's
    action family; the four results; the combinations (JCL1.lean, logic only); parent actions; what it means for form B;
    what would reopen it; the assembly (not frozen in advance, disclosed);
  - must-drop rows H1 / H3, H8, H9, H10, H12 and the open-doors paragraph updated; Limits and Files extended; "Changes
    from version 1.1"; a preamble line that forbids a line break after the hyphen of a number range. No number of
    version 1.0 or 1.1 changes.
- **Audit** `nogo1_note_audit.py`: 365 of 365 (version 1.1's 247 checks, with the must-drop words and the version line
  changed by design, plus the version 1.2 block: criteria and inventory sha256 of the five lanes; every quoted number bound
  to its lane output file; words; amendments; six Lean logs with every twin theorem failing; the re-run comparison; the
  recompile; JCL1's own check 88 / 88 and its twin; COVERAGE still clean). Mutate modes, all BITE: the six of version 1.1
  plus --mutate-v12 (a source value) and --mutate-tex12 (a TeX number).
- **Lean, written 2026-11-29 after the lanes (algebra and logic only; disclosed in the note):** FLH1 10 theorems, OUT1 8,
  CKC1 8, TCM1 10, AEK1 9 (two Opus agents), JCL1 6 (the lead). Each main file exit 0 with no error or sorry; in each twin
  every theorem fails. The lead recompiled all twelve: every log equals the stored one (`v12_recompile.out`).
- **The lead's re-run** of every script of the five lanes in a mirror copy (`v12_rerun.sh`, `v12_rerun_compare.py`,
  `v12_rerun_compare.out`): 50 output files; 27 identical, 22 differ only in run-time fields, 1 (aek1_numbers.out) also in
  the print order of a set of two labels; none otherwise different.
- **Supplement** `NOGO1_counted_once_halo_no_go_supplement_2026.zip`: 273 files, 2.09 MB: version 1.1's four lane folders,
  the five lane folders of 2026-11-28, the JCL1 folder, six Lean compile scripts, and this kit's TeX and scripts with the
  re-run and recompile outputs. Exclusions: none. Scanned for e-mail addresses, home paths and user names: none.
- **Publish script** `nogo1_zenodo_publish.py --newversion 24517095`: gates (pending, supplement, audit with eight mutate
  modes, PDF, metadata) all passed before the token was read (`publish.log`). The metadata gate now refuses a second
  publication (a 'deposited' block is present).
- **JCL1 folder:** `JOINT_CLOSURE_STATEMENT.md`'s header and file list were edited on 2026-11-29 to say that a Lean file
  was added (it had said "No Lean file"); `run_commands.txt` gained the compile line. No lane file of FLH1, OUT1, CKC1,
  TCM1 or AEK1 was edited; Lean files, compile logs and compile scripts were added.
- **Not done:** no commit, no push; the lanes were not blind; the closure check was not frozen in advance.
