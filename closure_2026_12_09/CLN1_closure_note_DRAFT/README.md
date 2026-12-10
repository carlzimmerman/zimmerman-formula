# CLN1 kit: a closing note on form B's gate table (state of 2026-12-09, version 3.3)

Title: "A Closed Gate Table for a Dark-Energy-Scaled Acceleration Law: Ten Passes, Five Named Fails, Two Undecided, and
the Data That Decide Them". Carl, 2026-12-09: "okay commit this work and write a paper on it".

- **Version 3.3 (BUILD ONLY, NOT PUBLISHED; requested after the v3.2 publish gate refused a stale FINAL_THEORY copy):**
  re-pinned to origin `ea2195c894`, after pushing the finished FINAL_THEORY revisions and the MUT2 + CHARGE_SYM lane
  (MUT1 and RVL1 are still running and stay local). New paragraph on the action mutation search: MUT2 claimed
  (12, 3, 2, 0); the outside audit's erratum (Carl: "Yes, do both") withdrew the G13a flip; the best valid member is
  11 / 4 / 2 / 0 (= MUT1's), beating form B by one gate (G2) with 8 fitted constants against form B's 3 (LAW2), no
  covariant definition of its screen radius. The final statement and the limits line no longer call the mutation
  searches nulls. A10 now strips each page's own number (pdftotext glued one into a statement). Words and tally of
  form B unchanged (10 / 5 / 2).
- **Version 3.2 (BUILD ONLY, NOT PUBLISHED; Carl: "GO fetch the remaining data acknowledgements for CLN1"):** the
  Acknowledgements section now covers every other public dataset the note's lanes used. Each provider's statement or
  citation request was copied verbatim from its official page on 2026-12-09 into `DATA_ACKNOWLEDGEMENTS.md` (source URL
  per section; no data fetched) and enters the note as a fact. New audit check A10: every quoted statement, read afresh
  from the two acknowledgement files at the pin, is in the PDF text (layout differences only). Pin origin `b307d142fc`.
  Words and tally unchanged (10 / 5 / 2).

  | Dataset | Lanes in the note | Statement in the note |
  |---|---|---|
  | KiDS-1000 gold, KiDS-Legacy shear, KiDS DR4 bright sample | KLG1, KLC1, RAW11, earlier G11a / G13a lanes | KiDS DR4 and Legacy statements, citation paragraphs (`KIDS_ACKNOWLEDGEMENTS.md`) |
  | Gaia DR4 | RAW2, registered G2 / G15 rows | ESA/DPAC statement and the DR4 citation request |
  | eROSITA-DE DR1 (eRASS1 events, cluster catalogue) | RAW13, RAW13b, ZN4 | eROSITA statement (live page 503; the record's 2026-11-10 verbatim copy); Merloni 2024, Bulbul 2024 |
  | NRAO VLA archive, project 17A-210 | RAW_CUBE (AGC 114905) | NRAO statement and the project code |
  | DESI Legacy Imaging Surveys DR10 | RAW10 images | Legacy Surveys scientific acknowledgement |
  | NED | RAW10 (ALFALFA spectra served by NED) | NED statement |
  | ALFALFA alpha.100 | RAW10, RAW_CUBE flux, HUD rows | Haynes et al. 2018, catalogue title |
  | SPARC | G10a / G10b, RAW10 symmetry set, SMR1, BPL1 | SPARC citation request; Lelli, McGaugh & Schombert 2016 |
  | IRSA DUST (SFD 1998, Schlafly & Finkbeiner 2011) | RAW10 extinction | IRSA's source sentence; no IRSA statement found (ack pages 404) |
  | AtomDB 3.1.3 / APEC | RAW13b (D7) | none quoted: atomdb.org unreachable on 2026-12-09 |
  | X-COP gas profiles | RAW13 symmetry row | none: published profiles, no acknowledgement page |
  | FRIDA HI profiles; Donlon et al. 2025 pulsar catalogue | FRD1, DPS1 | cited in the references (unchanged) |

- **Version 3.1 (BUILD ONLY, NOT PUBLISHED; Carl: "Add it first"):** adds an Acknowledgements section with the KiDS
  statements and the citation paragraphs the survey requires, read as facts from `KIDS_ACKNOWLEDGEMENTS.md` (copied
  verbatim from the KiDS web pages on 2026-12-09; no data fetched), and the release papers in the references; the
  "not on the record" caveat is gone. Pin origin `752dfe1add`. Words and tally unchanged.
- **Version 3 (BUILD ONLY, NOT PUBLISHED; Carl: "we need the final closure in a zenodo paper to get a doi"):** re-pinned to
  origin `54228385eb` (includes Carl's decision 2026-12-09d adopting PRX1 addendum A2 with rule EC, read from its file). Adds RAW_CUBE (AGC 114905 from the raw VLA cube, with Carl's D7 flux decision), RAW13b, the
  MECH_SYNTH / MECH_AUDIT mutation search and the verdict of FINAL_THEORY_2026_12_09.md, the cube in the deciders table,
  and HIP1's DOI as a reference. Words and tally unchanged. v2 (pin `d14af4bc81`, kit `88804b9367`) recoverable from git.
- **Version 2:** re-pinned to origin `d14af4bc81` (the commit that put DeepSeek waves 4-8 on
  origin). Adds a section on the later lanes of 9 December (RAW2, PRX1 addendum A2 DRAFT, EFE_MATCH / TIDAL_REGRADE,
  VSG1, TSK1, BPL1, SMR1 + part S, RAW10, VFR1 / SRF2 / HLD1, RAW11, RAW13, CLUSTER_AUDIT, G0B_FIRST / CHARGE_TOP,
  ASG1 + erratum, the SR wave), the HISTKEY result, the TVS1 erratum, A2 in the deciders table and new limits. Every
  gate word and the tally (10 / 5 / 2) are unchanged. Version 1 (pin `c990f88f26`, kit commit `4dc4dcbca2`) stays
  recoverable from git.
- **Pin:** every number and word in the note is a macro read by `CLN1_sources.py` from committed record files at origin
  `752dfe1add` (`CLN1_pin.txt`): by key from JSON files, by one regular-expression group from Markdown files (each
  pattern must match exactly as often as stated). Commit hashes typed in the note are checked to be ancestors of the pin.
- **Sources:** FRZ1 closure sheet, LFX1, Carl's decisions 2026-12-08c, 2026-12-09 (survivor rule and addendum),
  2026-12-09b (PRX1 adopted), PRX1 and addendum A1, DPS1, KLG1, KLC1, EHS1 and correction C1, FRD1, and the DeepSeek
  swarm files (KAPPA_VERDICT, THEORY_SWARM_VERDICT, G10C_BIAS, WAVE2 / G10C_KEY, G10C_DISP / WAVE3, TVS1,
  CLOSURE_ROUTE).

Order (from the repository root):

    nice -n 17 python3 -I -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_sources.py
    nice -n 17 python3 -I -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_build.py
    nice -n 17 python3 -I -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_audit.py
    nice -n 17 python3 -I -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_audit.py --twin

**State:**
- BUILD FINAL: tectonic, SOURCE_DATE_EPOCH 2026-12-09, 0 warnings, PDF and archive each built twice identical. 10 pages.
- AUDIT PASS: A1-A9 (facts re-read at the pin; macros; no typed decimals; every other typed number on a stated
  allow-list or equal to a fact; the equation equals the record's law; build; hygiene of kit and archive; words in the
  PDF; commit hashes are ancestors of the pin and the title's counts equal the tally; the Zenodo description's numbers).
- Twin caught (the FAILS count changed to 4).
- Archive: 88 members, record files read from git at the pin.

**Not sourced from committed files, stated as such in the note:**
- Expected dates of external releases. The windows quoted come from `CLOSURE_ROUTE.md`, which takes them from an
  uncommitted planning note; FRIDA II's "about 2027 (inferred)" comes from PRX1 addendum A1, which takes it from a report
  not on the record. Gaia DR5 and the Pal 4 data have no date on record.

**Publish kit (NOT RUN):**
- `CLN1_zenodo_metadata.json`: a NEW standalone record, related to DLN1 (10.5281/zenodo.24982789) and the registered
  DR4 results (10.5281/zenodo.24763220). Unpublished.
- `CLN1_publish.py`: copied from DLN1's, gates unchanged.

Publishing needs Carl's typed "publish", recorded as a committed decision file
`closure_2026_12_09/CARLS_DECISION_2026-12-*_CLN1_ZENODO.md` carrying the line `DECISION: publish the note CLN1 on
Zenodo`, committed alone after this kit. Then:

    python3 -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_publish.py --owner-permission-recorded <that file> --check
    python3 -B closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_publish.py --owner-permission-recorded <that file> --publish

kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
