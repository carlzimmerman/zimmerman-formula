# QW10_HI_ARCHIVE — SOURCES

Every file read for this lane, with its sha256 (first 16 hex; full values printed in `qw10_reading.out`
section K6 and in `QW10_HI_ARCHIVE_results.json` pins), the last commit touching it, and the role it played.
Paths are repo-relative. "UNTRACKED" = present on disk but not in the git index (gitignored `raw/` material);
such files are **provenance only** — no number from them enters a graded value (criteria section 4).

## Inputs parsed by a committed script (pins)

| file | sha256 (16) | last commit | role |
|---|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW10_HI_ARCHIVE/qw10_scan.json` | `4233221b9579fb54` | own lane (scan run) | the archive inventory consumed by the reading |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/QW9_G10C_HI_READING_results.json` | `832e12bb8f1f0610` | e250085f7e 2026-12-13 | baseline count 10/11 and the committed R1/R4 the lane reproduces (K12) |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/REPORT.md` | `52bc5a53ada1612c` | 218f16d282 2026-12-13 | the previous lane's word and named open steps O1-O5 |
| `closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv` | `21ecdaebf28a2435` | ee951d7590 2026-12-07 | INPUT: the 105 HUD rows and per-row D_B at the J corner (A1 and the base Delta) |
| `closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json` | `79bc18e298356dc8` | ee951d7590 2026-12-07 | INPUT: the J corner parameters, medians, AGC 114905 intervals |
| `closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md` | `c48dd9b848c43a31` | 49ccb0a895 2026-12-07 | the D10c instrument's frozen criteria |
| `closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv` | `90b777efedf7a78d` | e323b2ba97 2026-12-06 | INPUT: published per-object i / V / R / D (MP2019/MP2020, Shi, Siljeg) |
| `closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_table.csv` | `1cdf17fa888a9a51` | 0b18bb6460 2026-12-10 | INPUT: per-object kinematic i_med, Vc_outer, D (the primary measured i) |
| `closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_huds_v5b.jsonl` | `eb2e94a9db3bf60f` | 0b18bb6460 2026-12-10 | INPUT: per-object velocity nodes (the measured R_t) |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/rhc1_table.csv` | `17c82ef7845eba44` | 38d220c17b 2026-12-09 | INPUT: RHC1 v1 i (variant V3) |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/targets.csv` | `bc159cfdccbd7e2a` | 38d220c17b 2026-12-09 | INPUT: per-cube D and mass model |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/fm.py` | `a79515ab23ff5932` | 38d220c17b 2026-12-09 | the record's cube I/O, mask, moments, morphology and PA machinery, imported unchanged |
| `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py` | `4a1440a956b6d38a` | cbee4e17e7 2026-11-29 | the 105 HUD rows, the HI forward model, gl, boot_median (imported through inc2) |
| `closure_2026_11_19/INC2_udg_inclination_selection/inc2.py` | `627d08dd977e9c3c` | cbee4e17e7 2026-11-29 | HCR1's inclination path (pci, hud_vc_w, k_ind) |
| `real_research/data/alfalfa_huds_leisman2017.tsv` | `b07be422ab7df813` | f33d4e86a9 2026-09-03 | the ALFALFA HUD parent table (115 entries) |
| `closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1_table.csv` | `eb166dbdd79b2fc3` | cbee4e17e7 2026-11-29 | INPUT: the six channel-map rows (inadmissible A2/A4) |
| `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv` | `6bc28f77ac26598d` | cbee4e17e7 2026-11-29 | INPUT: the twelve FRIDA objects (no kinematics) |
| `closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv` | `d6e8009349d3b686` | a9074ec9ac 2026-12-09 | INPUT: the 91 single-dish rows (inadmissible A2) |
| `closure_2026_12_10/RAW_CUBE2_17a210_huds/FROZEN_CRITERIA.md` | `cebf8362638340be` | bf5ae3defe 2026-12-09 | the frozen but unexecuted 17A-210 pipeline (ten further HUDs) |
| `closure_2026_12_10/RAW_CUBE2_17a210_huds/out/rc2_measure_agc114905_CD.out` | `f3f54184c3c7c123` | UNTRACKED | the only measurement in that lane: AGC 114905 S1 i = 25 +- 4 deg |
| `closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/plan/targets_ranked_97.csv` | `35f346b9bc2e4df4` | 3bfa9dde37 2026-12-09 | INPUT: 97 ranked, 16 frozen, 8 reserves (prospective) |
| `closure_2026_12_10/TLT1_hud_tilt_audit/tlt1_table.csv` | `200078202c1f62bf` | ea9be9624b 2026-12-10 | per-object tilt variants (context for the extraction limit) |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c0e888f2fb0a6a6c` | c80879dc2c 2026-12-08 | D10c quoted verbatim (section 5a/5b) |
| `closure_2026_12_07/HRC1_hud_resolved_curves/raw/2101.01753/VLAHUDs.tex` | `b62246ed990d7cfa` | UNTRACKED | Gault+2021 paper source: the 12 observed targets, AGC 198596's no-image statement, the inclination table |
| `closure_2026_12_07/HRC1_hud_resolved_curves/raw/2112.00017/agc114905.tex` | `583b2541b3368291` | UNTRACKED | MP2022: "(Hubble-flow) distance D = 76 +- 5 Mpc" |
| `closure_2026_12_07/HRC1_hud_resolved_curves/raw/2404.06537/aanda_1st_rev.tex` | `13e4f3fda145f945` | UNTRACKED | MP2024: 78.7 +- 1.5 Mpc derived from cz + a 150 km/s peculiar velocity |

## Read for provenance or context (no number enters a graded value)

| file | last commit | role |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 2026-12-11 | house rules (read first) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | 6dfecff195 2026-12-12 | wave 5 rules and the 2026-12-12 termination line |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | e2ea58155d 2026-12-08 | G10c's graded row and its datum note |
| `closure_2026_12_09/FMX1_controlled_hud_forward_model/RESULT.md` | 0b18bb6460 2026-12-10 | the controlled 3-D fit and its NOT EVALUABLE word |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/RESULT.md` | 38d220c17b 2026-12-09 | the uncontrolled 3-D fit and its word |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/AVAILABILITY.md` | 5dd075dfbd 2026-12-09 | which products exist per object; the LITTLE THINGS cubes as SPARC controls |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/FETCH_LOG.md` | 0504921ebb 2026-12-09 | HIimages.tar.gz provenance (Carl's browser download) and the 11 cubes |
| `closure_2026_12_07/HRC1_hud_resolved_curves/RESULT.md` | 50f5795192 2026-12-06 | the 15 resolved rows and the "Gault: velocity maps, no speeds" limit |
| `closure_2026_11_19/TRG1_hud_archival_distances/RESULT.md` | cbee4e17e7 2026-11-29 | no primary distance for any HUD or FRIDA object in NED-D / CF4 / EDD |
| `closure_2026_11_19/UDL1_udg_kinematics_literature/NOTE.md` | cbee4e17e7 2026-11-29 | literature census; its "Gault 12 HUDs" row is a count of observed targets |
| `closure_2026_11_19/WRB1_resolved_udg_kinematics_matched/wrb1_tableA.csv` / `tableB.csv` | cbee4e17e7 2026-11-29 | WALLABY / SPARC rows; no HUD-like object of the 105 |
| `closure_2026_12_09/MLS1_mals_cube_agc748816/RESULT.md` | dfd2c67268 2026-12-09 | no public MALS cube; AGC 748816's numbers are paper values |
| `closure_2026_12_10/FXG10_g10c_fix/RESULT.md` | f1d3dfecb3 2026-12-10 | G10c's gate word (NO ROUTE / FAILS) — unchanged by this lane |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/REPORT.md` | 10b1fea78a 2026-12-12 | the 115 = 105 + 9 FRIDA + AGC 114905 partition |
| `qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/REPORT.md` | f67404c5e3 2026-12-12 | the SLACS half of G10c — named, not graded here |
| `deepseek_push/AGENTS_2026_12_10/RAW_CUBE/RESULT.md` | (lane committed) | AGC 114905's C+D reduction: S1 beam-corrected i = 25 +- 4 deg |
| `research_notes/Data that closes open gates/lensing_and_huds.md` | (untracked note) | the 2026-12-08 literature status: ~7-8 resolved UDG curves published |

## Corpora scanned (text search; counts printed in `qw10_scan.out` section 4)

| corpus | files | text read | binary/checkpoint skipped |
|---|---|---|---|
| `astra_63_push/` (incl. `core/`, `join/`, `gravity/`) | 89 | 86 | 3 |
| `astra_goal_2026_11_03/` | 231 | 230 | 1 |
| `astra_goal_2026_11_05/` | 3,359 | 2,437 | 922 (checkpoint/sqlite/pyc) |
| `deepseek_push/astra_spawn_ideas/` | 6,722 | 6,675 | 46 binary, 1 file > 16 MB |

No corpus holds a resolved 2-D HI product for a HUD of the 105. `astra_63_push/` mentions AGC 114905 only in
G10c context (CLOSURE.md, AUDIT.md, join/); `astra_goal_2026_11_03/` has no HUD kinematics; the
`astra_spawn_ideas` measurement corpus carries AGC 114905 in 330 work orders and TRGB in 33, none of them an
executed result.

## FITS inventory (printed in `qw10_scan.out` section 1, machine list in `qw10_scan.json`)

24,134 FITS files in scope, all header-parsed, zero unreadable; 34 carry a spectral axis (NAXIS >= 3 with
CTYPE3 in FELO/FREQ/VELO/VOPT/VRAD/VHEL); 152 more have NAXIS >= 3 with no spectral axis (143 Legacy DR10
optical cut-outs, 4 STOKES planes, astropy test files). The 34 spectral cubes are enumerated one by one with
path, dimensions, OBJECT, BUNIT, size and tracked/untracked status.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
