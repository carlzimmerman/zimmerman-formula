# DLN1 kit: Zenodo note on lane DLC1 (our frozen wide-binary estimator on Devine's DR4 pair catalogue)

Title: "Gaia DR4 Wide Binaries: Two Readings, One Pair List". Carl, 2026-12-08: "publish it to zenodo".

- **Lane:** `closure_2026_12_08/DLC1_devine_catalogue_like_for_like` (criteria e518689725, result 93f6d0f9d7 local; origin 13f824920d).
- **Facts:** pinned at origin `13f824920d` (`DLN1_pin.txt`). Every number and word in the note is a macro read by script from the lane's JSON at that pin. Outside numbers are checked verbatim in committed files at the pin.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_audit.py --twin

**State:**
- BUILD FINAL: tectonic, SOURCE_DATE_EPOCH 2026-12-08, 0 warnings, PDF and archive each built twice identical. 3 pages.
- AUDIT PASS: A1-A7, the A7 check comparing every number in the Zenodo description with the facts.
- Twin caught.
- Archive: 42 members.

**Publish kit:**
- `DLN1_zenodo_metadata.json`: a NEW standalone record, related to 10.5281/zenodo.24763220, 24807968, 24904470 and 24903799.
- `DLN1_publish.py`: copied from ARN1's, with its gates unchanged.

Publishing needs Carl's go, recorded as a committed decision file `closure_2026_12_08/CARLS_DECISION_2026-12-08*_DLN1_ZENODO.md` carrying the line `DECISION: publish the note DLN1 on Zenodo`, committed alone after this kit. Then:

    python3 -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
