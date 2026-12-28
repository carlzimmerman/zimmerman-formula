# NGV13: version 1.3 (errata only) of the halo no-go note. PUBLISHED 2026-12-28 = 10.5281/zenodo.25718447

Paper: "A No-Go for the Counted-Once Halo of a Conserved Cold Field", version 1.2 = 10.5281/zenodo.24651726.
Source of the corrections: `closure_2026_12_18/HNC1_halo_no_go_corrections/CORRECTION.md`. Written 2026-12-28.

## Ready
- `NOGO1_counted_once_halo_no_go_2026.tex`, `.pdf` (14 pages): version 1.2 word for word, a box on page 1, twelve red marks
  on pages 1, 2, 4, 7, 10 and 12, the version line "28 December 2026, version 1.3".
- `..._2026.zenodo.json`: the record text; one new paragraph first, three wrong phrases of the old one marked.
- `..._supplement_2026.zip`: version 1.2's 273 files unchanged plus HNC1's 11.
- `ngv13_build.py` builds these from `NGV13_BLOCK.tex` and `NGV13_PARAGRAPH.html`; then `tectonic -C` on the TeX.
- `ngv13_check.py`, `.out` (all pass) and its twin, `ngv13_check_MUTATE.out` (seven planted errors, detected).
- `NGV13_publish.py`: run once on 2026-12-28, on Carl's decision; receipt `NGV13_record.json`, both files read back equal.

## Points for the reviewer
- The mark at H5 (page 2) is not on CORRECTION.md's list: H5 rests on "MBS1 D2", which is the same old 5-28 % amount.
- H7's X(60.00) = 59.5021 is right and is not marked; beside H6's rounded 59.50 it hides the sign at 60 r_M. The box says so.
- The table's H5 row already named the second reason (the tail is not static) in version 1.2.
- CORRECTION.md says "by at least 24.10 / 32.44"; the stored minima are 24.0971 / 32.43999. The draft says "the smallest
  margin is", which is true of rounded numbers.

## Owed before a deposit
- Carl's decision, committed as `CARLS_DECISION_<date>_NGV13_ZENODO.md`; everything here committed.
- If the deposit is on another day than 28 December: the publication date, in `ngv13_build.py`; then rebuild.

## Not checked
- The physics of the lanes and the supply itself; HNC1's programs and Lean file were not run again here.
- The files of version 1.2 inside the supplement still carry the errors; the box says so.
- `--check` and `--publish` were never run. Zenodo was not contacted: version 1.2 was compared with the stored read-back.

kappa = 1/2 is FITTED. Adopts nothing. Footings canonical / alt, never pooled.
