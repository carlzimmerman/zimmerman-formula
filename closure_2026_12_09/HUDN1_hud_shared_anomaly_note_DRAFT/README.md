# HUDN1 kit: the 105 gas-rich ultra-diffuse galaxies miss both form B and LCDM (research note, 2026-12-09)

Title: "Gas-Rich Ultra-Diffuse Galaxies Miss Both an Acceleration Law and LCDM: A Raw-Data Rebuild Graded Like for
Like". Carl, 2026-12-09: "Yes, start it" (answering whether to start a paper on the 105 HUDs failing both form B and
LCDM, confirmed from raw data). **BUILD ONLY, NOT PUBLISHED.** The focused version of what CLN1 carries inside its
gate table; CLN1 and HIP1 are unchanged.

- **Pin:** origin `f7ed43ed8c` (`HUDN1_pin.txt`), origin/main when the kit was built. It carries CLN1 v3.2's data
  acknowledgements (`b307d142fc`), read verbatim from the providers' pages on Carl's typed GO; nothing was fetched here.
- **Sources:** every number and word in the note is a macro read by `HUDN1_sources.py` from committed files at the
  pin (155 facts): FRZ1 closure sheet and freeze file; LFX1; LCU1; HCR1; RAW10; RAW_CUBE and Carl's decision D7;
  G10C_BIAS, G10C_DISP, G10C_KEY, EFE_MATCH; BPL1; SMR1 part S; SRF2; HLD1; LAW1; LAW2; ORI1; PRX1 and addendum A1;
  Carl's decision 2026-12-09b; FRD1's SEAL.md (cited as sealed only); HIP1's published record (DOI) and frozen facts;
  CLN1's data acknowledgements and Zenodo metadata (author, affiliation).
- **What the note says:** G10c is a SHARED FAIL (LFX1); the raw rebuild keeps the HUD low (RAW10, 91 of 105) and
  AGC 114905's raw VLA cube confirms its tilt (RAW_CUBE); the tested escapes are closed in their own lanes; ORI1's
  orientation-free test is the largest open lever and moves LCDM by the same amount; what the LCDM grading assumes and
  where it is softer; what decides the row (D10c, HIP1, FRD1); limits.

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_audit.py --twin

**State:** `HUDN1_build.out` (BUILD: FINAL; tectonic with SOURCE_DATE_EPOCH 2026-12-09; PDF, 7 pages, and archive, 58
members, each built twice identical; 0 warnings) and `HUDN1_audit.out` (A1-A10 PASS: facts re-read, macros, typed
numbers, the law, build, hygiene, words and provider statements in the PDF, commit ancestry, the Zenodo description,
archive members equal to local HEAD's copies). Twin: `HUDN1_audit_twin.out` (A1 catches a changed RAW10 median).

**Publish kit (NOT RUN):**
- `HUDN1_zenodo_metadata.json`: a NEW standalone record, no related identifiers. Unpublished.
- `HUDN1_publish.py`: copied from HIP1's, gates unchanged in logic (names, decision line and files changed).

Publishing needs Carl's typed "publish", recorded as a committed decision file
`closure_2026_12_09/CARLS_DECISION_YYYY-MM-DD_HUDN1_ZENODO.md` (dated on or after this kit's commit), carrying at
column 0 the line `DECISION: publish the note HUDN1 on Zenodo`, committed by itself after this kit. Pass the
repository-relative path, and keep any scope line free of refusal words (the gate reads the whole file). Then:

    python3 -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_09/HUDN1_hud_shared_anomaly_note_DRAFT/HUDN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
