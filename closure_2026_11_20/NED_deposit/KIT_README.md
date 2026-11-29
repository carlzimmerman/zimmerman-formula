# NED negative-results note: deposit kit (NOT PUBLISHED)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Owner, 2026-11-20: "Yes, deposit it" (Zenodo only; no push to the
repository; commit freeze stands). Built and checked by the session that ran NED2-NED5; the publish step is the lead's.

- Note: `ned_mutation_search_note_2026.tex` -> `ned_mutation_search_note_2026.pdf` (tectonic; 3 pages).
- Metadata: `ned_mutation_search_note_2026.zenodo.json` (isSupplementTo 10.5281/zenodo.24249046; references
  10.5281/zenodo.24406486 and 10.5281/zenodo.24378652; creators copied from the closure note's metadata).
- Supplement: `ned_build_supplement.py` -> `ned_mutation_search_supplement_2026.zip` and
  `ned_mutation_search_supplement_manifest.json` (every file's sha256, and what was left out and why).
- Lean: `NED2.lean` ... `NED5.lean` in the lane folders, with `_MUTATE` twins, `compile.txt`, `compile_MUTATE.txt` and
  `LEAN_NOTE.md`; helpers in `lean_work/` (compile_one.sh, make_twins.py, twin_check.py).
- Audit: `ned_audit.py` (criteria against seals, Lean outputs and every twin theorem failing, no home path or author
  name in the supplement, every quoted number in its source and in the PDF, zip equal to manifest and working tree).
- Publish: `ned_zenodo_publish.py` (cn_zenodo_publish.py's steps unchanged; gates: pend marker, supplement against the
  working tree, audit exit 0, PDF fresh with the note's numbers). Run here with `--check` only.

Order if anything changes: edit -> `tectonic ned_mutation_search_note_2026.tex` -> `python3 ned_build_supplement.py` ->
`python3 ned_audit.py` -> `python3 ned_zenodo_publish.py --check` -> (lead) `python3 ned_zenodo_publish.py`.
