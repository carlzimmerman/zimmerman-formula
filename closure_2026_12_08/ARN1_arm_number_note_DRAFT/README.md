# ARN1 kit (DRAFT, NOT PUBLISHED): results note on the three spiral-arm lanes

Title: "Can Spiral-Arm Counts Tell a MOND-type Acceleration Law from a Dark Halo? Three pre-registered attempts, why
none could decide, and the sample that would". Owner, 2026-12-08: "write up a paper for it when it lands..".

Lanes (folder `closure_2026_12_08`; origin commits): ARM1 criteria 1ecb7af54d, result e6d7ddc05a; ARM2 criteria
d0e79bea96, result 15b1412480; ARM3 criteria fa5c0fa03d, result 481e8c0a50. Facts pinned at origin `481e8c0a50`
(`ARN1_pin.txt`). Every number and word in the note is a macro read by script from the lanes' JSON at the pin;
frozen-criteria constants are checked verbatim in the criteria files at the pin.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_audit.py --twin

State: BUILD FINAL (tectonic, SOURCE_DATE_EPOCH 2026-12-08, 0 warnings, PDF and archive each built twice identical), AUDIT
PASS (A1 facts re-read, A2 macros, A3 no typed decimals, A4 build, A5 hygiene, A6 words in the PDF, A7 description
numbers), twin caught. 3 pages.

Publish kit (copied from SBN1's, gates unchanged in logic): ARN1_zenodo_metadata.json (NEW standalone record, related to
CLS1 10.5281/zenodo.24764103 and EQN1 10.5281/zenodo.24900125; creators, type and licence as EQN1's), ARN1_archive_2026.zip
and ARN1_archive_manifest.json (46 members: the kit, the three lanes, the five data tables; sha256 of each), ARN1_publish.py,
ARN1_publish_refusal_test.py (PASS: 0 network calls, 0 token or helper opens). Audit A7 checks every number typed in the
Zenodo description against the facts.

Publishing needs the owner's go, recorded as a committed decision file closure_2026_12_08/OWNER_DECISION_2026-12-08*_ARN1_ZENODO.md
carrying the line `DECISION: publish the note ARN1 on Zenodo`, committed alone after this kit, then:

    python3 -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_08/ARN1_arm_number_note_DRAFT/ARN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
