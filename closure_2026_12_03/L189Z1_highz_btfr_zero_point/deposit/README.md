# L189Z1 deposit kit: one new standalone Zenodo record for the lane

Built 2026-12-03 on the lead session's relay of the owner's go ("lets goooo we need to make sure we publish to zenodo too").
Files: the note (`L189Z1_highz_btfr_zero_point_2026.pdf`) and an archive of the lane folder (`L189Z1_archive_2026.zip`,
sha256 per file in `L189Z1_archive_manifest.json`). Related works: PAPER14 v2 (10.5281/zenodo.22961490), the frozen test
(10.5281/zenodo.22563139), PAPER72 v1.8 (10.5281/zenodo.24667539). A NEW record, never a new version of PAPER14.

From the repository root, in order (build && verify && publish):

    python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_build.py          # ends "BUILD: FINAL"
    python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_audit.py          # ends "AUDIT: PASS (9 of 9 checks pass)"
    python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_audit.py --twin   # ends "5 of 5 twins bite"
    python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_publish_refusal_test.py   # REFUSAL TEST: PASS
    python3 -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_publish.py --owner-permission-recorded <decision file> --check
    python3 -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_publish.py --owner-permission-recorded <decision file> --publish

The Lean certificate `L189Z1.lean` (39 theorems, compiled with `lake env lean` in `fable_independent_2026/lean_2026`)
checks only the arithmetic of the words and comparisons the note states; `L189Z1_MUTATE.lean` negates every theorem and
fails on all 39. The receipt `L189Z1_record.json` (DOI, md5 read back) is written by the publish run.

kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
