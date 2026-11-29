# NOGO1 kit, version 1.0 (2026-11-24): PREPARED, NOT PUBLISHED

A NEW Zenodo record (not a new version of any existing record): "A No-Go for the Counted-Once Halo of a Conserved Cold
Field". Publishing needs the owner's word. Untracked (commit freeze until Gaia DR4); nothing committed or pushed; no
network used in building the kit. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

- Note: `NOGO1_counted_once_halo_no_go_2026.tex`, a copy of ../NOGO1_counted_once_halo_no_go/NOTE_DRAFT.tex (left
  unchanged) with these edits, no claim changed:
  - date line "DRAFT, not deposited" -> "24 November 2026, version 1.0";
  - C4: "delays photons ... by at least 3.5e8 s" ("at least", as THEOREM.md and DEC1's min_delay field say);
  - C5: the draft put galaxy q <= 2844 / 3114 beside "the gap is +3.92 / +3.88 dex", but TDK1's gap is measured from
    the SMALLEST galaxy q (21.8 / 24.0; log10(1.80e5 / 2844) is 1.80, not 3.92). Now states the range 21.8 / 24.0 up to
    2844 / 3114, the gap from the smallest (+3.92 / +3.88 at z 3400, +24.62 / +24.58 at BBN) and the generous gap from
    the largest (+1.80 / +1.76 at z 3400), all from TDK1 tdk1_numbers_MAIN_A1.json T2 (and TDK1 RESULT.md:81-83);
  - Certificate: says the Lean skeleton certifies the logic only and the physics is carried by each source lane's own
    certificates; "every number above is re-read by nogo1_check.py" corrected to "every number of the theorem file ...;
    the deposit's audit checks every number of this note" (the note now quotes four TDK1 numbers THEOREM.md does not);
  - must-drop table: H7 row added ("not droppable without changing the a0 law"), matching THEOREM.md section 4;
  - Files: one sentence on the supplement.
- PDF: `tectonic -C`, exit 0, 5 pages, 69,131 bytes (tectonic.log).
- Audit `nogo1_note_audit.py`: 143 of 143 (every quoted number rebuilt from the lane files nogo1_check.py reads, plus
  TDK1's qlaw_min / gap_dex_generous, DEC1's and HRE2's frozen lines, GLC2's 5.41, the footings; COVERAGE: no
  unverified number left in the TeX body; NOGO1 criteria sha256 d0f23ad1...; 18 lane criteria hashes and SLR1's three
  sealed sheets; nogo1_check main 62 / 62 and MUTATE failing on N12 only; Lean main exit 0, 12 theorems, standard
  axioms; twin exit 1 with errors inside no_go; required statements and caveats; must-drop rows H1-H12 vs THEOREM.md
  section 4). `--mutate` (TDK1 X_s canonical +0.10) BITES (4 rows fail); `--mutate-tex` (84.1 -> 84.7) BITES.
- Supplement: `NOGO1_counted_once_halo_no_go_supplement_2026.zip`, 20 files, 0.142 MB: the NOGO1 lane folder in full
  (16 files, including the lane's NOTE_DRAFT.tex / .pdf) and this kit's TeX and three scripts. Exclusions: none (no file
  carries a home path; the builder would list any in the manifest's "excluded" block).
- `.zenodo.json`: workingpaper, creators copied from the elimination-note kit, license cc-by-4.0, version 1.0,
  related_identifiers: references 10.5281/zenodo.24465082. Description numbers hand-checked against the PDF text: all
  present (the footings appear in the PDF as 9.3603 x 10^-11 / 1.1312 x 10^-10).
- `python3 -I -B nogo1_zenodo_publish.py --check`: pending, supplement (20 files), audit (143 of 143; both mutate modes
  bite) and PDF gates passed; Zenodo not contacted, token not read.
- Publish (owner's word only): `cd closure_2026_11_24/deposit_nogo1 && python3 -I -B nogo1_zenodo_publish.py`;
  resume a stalled draft with `python3 -I -B nogo1_zenodo_publish.py DRAFT_ID`. `--newversion` is refused.

## DEPOSITED 2026-11-24 EST on the owner's "Yes, build and deposit"
- DOI 10.5281/zenodo.24504173 (new record). Gates passed (audit 143/143). Public readback size+md5 equal (readback.json). Untracked.
