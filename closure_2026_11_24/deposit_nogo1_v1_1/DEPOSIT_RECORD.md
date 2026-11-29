# NOGO1 kit, version 1.1 (2026-11-24): PREPARED, NOT PUBLISHED

A NEW VERSION of Zenodo record 24504173 (version 1.0, DOI 10.5281/zenodo.24504173), title unchanged: "A No-Go for the
Counted-Once Halo of a Conserved Cold Field". Publishing needs the owner's word. Untracked (commit freeze until Gaia DR4);
nothing committed or pushed; no network used in building the kit. Built in a copy of deposit_nogo1 (left unchanged); no
lane folder edited. kappa = 1/2 FITTED; not theory closed. Adopts nothing.

- Note (`NOGO1_counted_once_halo_no_go_2026.tex`), version 1.0's TeX with:
  - date line "version 1.1"; three sentences added to the abstract;
  - new section "Lanes added in version 1.1": TDK1 (FAILS COSMOLOGY, FAILS AT THE SUPPLY WALL, covariant form UNHEALTHY;
    the ordering lemma in Lean; A1 post hoc), MSE1 (DOES NOT BALANCE; the stationary-edge momentum identity in Lean;
    supply / need, needed fraction against 1/k, Lambda over-fill, energy outlet; simulations; frozen words vs A1 post hoc),
    KRR1 (STILL FAILS vs raw B21 Fig-3, full covariance; per-radius-group table, no correction / central / most
    favourable, both footings; corrections; form A and the crude unfitted Moster + Duffy comparator; "says nothing about
    LCDM in general"); a line that before corrections the stack at 0.5-2.6 Mpc sits above every model graded (a fact
    about the data, not a verdict); the lead's verification lines, stated as the lead's;
  - C5 cites NOGO1 AMENDMENTS.md A1 (the gap from the smallest vs the largest galaxy q was already in v1.0's text);
  - must-drop rows H4 (CLOSED as re-read, KRR1), H10 (tidal key CLOSED, TDK1), H12 (multi-stream edge CLOSED, MSE1);
    open doors restated; Limits and Files extended; "Changes from version 1.0". No version 1.0 number changes.
- PDF: `tectonic -C`, exit 0, 8 pages, 92,371 bytes (tectonic.log; no overfull box).
- Audit `nogo1_note_audit.py`: 247 of 247 (version 1.0's 143 checks plus 104 for the three lanes: criteria sha256 of
  MSE1 and KRR1 added to the lane list; every quoted number rebuilt from the lanes' json / out / Lean logs; words; Lean
  main exit 0 and twin error counts (TDK1 3, MSE1 2); amendments frozen vs post hoc; json counts of the lead lines;
  COVERAGE still clean). Changed v1.0 checks, by design: must-drop rows H4 / H10 / H12 now require their v1.1 words;
  the "favour" count ignores KRR1's "most favourable corner"; STRUCT allows "version 1.1", the v1.0 DOI and "exit 0".
  Mutate modes, all BITE: --mutate (4 rows), --mutate-tex (2), --mutate-tdk1 (3), --mutate-mse1 (2), --mutate-krr1 (2),
  --mutate-tex11 (2).
- Supplement: `NOGO1_counted_once_halo_no_go_supplement_2026.zip`, 130 files, 1.24 MB: NOGO1 folder in full (with
  AMENDMENTS.md), TDK1, MSE1 and KRR1 folders in full, this kit's TeX and three scripts. Exclusions: none (no .npz / .npy
  in these folders, no file with a home path; the builder lists any in the manifest's "excluded" block).
- `.zenodo.json`: version 1.1; description extended (three lanes, must-drop words, files); numbers hand-checked against
  the PDF text: all present (footings appear as 9.3603 x 10^-11 / 1.1312 x 10^-10). previous_version block holds v1.0's
  DOI; v1.0's publish log and readback are kept here as publish_v1_0.log / readback_v1_0.json.
- Publish script: `--newversion 24504173` added (copied from elm_zenodo_publish.py; deletes the inherited v1.0 files
  before upload; refuses any other record id and refuses to make a separate new record). The audit gate runs all six
  mutate modes; the PDF gate checks v1.1 strings.
- `python3 -I -B nogo1_zenodo_publish.py --check`: all gates passed; Zenodo not contacted, token not read.
- Publish (owner's word only): `cd closure_2026_11_24/deposit_nogo1_v1_1 && python3 -I -B nogo1_zenodo_publish.py --newversion 24504173`;
  resume a stalled draft with `python3 -I -B nogo1_zenodo_publish.py DRAFT_ID`.

## Version 1.1 DEPOSITED 2026-11-24 EST on the owner's "Yes, publish it"
- DOI 10.5281/zenodo.24517095, new version of 24504173. Audit 247/247; public readback size+md5 equal. Adds TDK1, MSE1, KRR1. Untracked.
