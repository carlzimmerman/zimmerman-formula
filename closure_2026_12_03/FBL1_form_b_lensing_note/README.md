# FBL1 deposit kit: the form B lensing note (DRAFT, NOT PUBLISHED)

Drafted 2026-12-03 on the owner's "draft the form B lensing note". The draft is not permission to publish: publishing
needs a separate owner decision, committed by itself, that names FBL1 and Zenodo.

What it is: a short negative-result note (4 pages). Form B at its adopted stiffness P9 and with rule 6 fails
galaxy-galaxy lensing beyond 0.5 Mpc (G11a) and the outer cluster shear (G13a) on both footings; two repairs (OSK1, one
outskirts multiplier; CRL1, form B's own correlated matter) fail; a red team of the cluster data (RTG13) leaves G13a
failing. Lanes: FBR1, ISO1, OSK1, CRL1, RTG13 (all `closure_2026_12_03/`). It computes no new number: every number is
read from those lanes' committed RESULT.md files by `FBL1_sources.py`. No registered word changes. A NEW record, related
to PAPER72 v1.8 (10.5281/zenodo.24667539) and CLS1 (10.5281/zenodo.24764103); never a new version of them.

The independent review was run and all 16 of its findings applied (DEPARTURES.md D3).

From the repository root, in order (build && verify && publish):

    python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_build.py          # ends "BUILD: FINAL"
    python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_audit.py          # ends "AUDIT: PASS (9 of 9 checks pass)"
    python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_audit.py --twin   # ends "8 of 8 twins bite"
    python3 -I -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_publish_refusal_test.py   # REFUSAL TEST: PASS
    python3 -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_publish.py --owner-permission-recorded <decision file> --check
    python3 -B closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_publish.py --owner-permission-recorded <decision file> --publish

A negative result, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
