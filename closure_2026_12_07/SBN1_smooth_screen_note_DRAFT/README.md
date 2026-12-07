# SBN1 kit (DRAFT, NOT PUBLISHED): results note on the SBC1 smooth-screen lane

Title: "A Smooth, Convex Screen for the Relativistic a0 Law Fails at Well-Posedness: a Graded Negative Result".
A NEW standalone Zenodo record, related to ARA2 (10.5281/zenodo.24782161), CLS1 (10.5281/zenodo.24764103) and EQN1
(10.5281/zenodo.24900125). Author metadata, upload type, publication type and licence as EQN1's.

Lane: `closure_2026_12_07/SBC1_smooth_convex_screen` (criteria local e4e085940e / origin cba882a998; D1 origin
0ec35c0829; D2 origin 1931adbe42; D3 origin a474235e6d; result origin 7e682e1f37). Facts pinned at the origin commit
in `SBN1_pin.txt`.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_audit.py --twin
    nice -n 17 python3 -I -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_publish_refusal_test.py

Publishing needs the owner's explicit go, recorded as a committed decision file
`closure_2026_12_07/OWNER_DECISION_2026-12-07<x>_SBN1_ZENODO.md` with the line
`DECISION: publish the note SBN1 on Zenodo`, then:

    python3 -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_publish.py --owner-permission-recorded <that file> --publish

Nothing in this kit has run the publish step.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
