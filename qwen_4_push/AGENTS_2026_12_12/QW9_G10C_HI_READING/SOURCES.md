# QW9_G10C_HI_READING · SOURCES

Every record file read for this lane, with its sha256, its last commit touching it, and the role it played.
INPUT files are parsed by a committed script; the rest are read for provenance or context and no number of
theirs enters a graded value except where the report quotes them as record numbers (R5). Paths are
repo-relative; the repo root is the branch `main` worktree this lane lives in.

| file | sha256 (first 16) | last commit | role |
|---|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `7683d4c234f83b05` | 393f0a9049 2026-12-11 | house rules (read first) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `f1010cb8d01f85db` | 6dfecff195 2026-12-12 | wave 5 rules + the 2026-12-12 termination line |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c0e888f2fb0a6a6c` | c80879dc2c 2026-12-08 | D10c's text (sect. 5(a)), statistic (sect. 5(b)), words (sect. 5(c)) |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `be91a6b44a6c9441` | e2ea58155d 2026-12-08 | G10c's graded row and its datum note |
| `closure_2026_12_09/FMX1_controlled_hud_forward_model/RESULT.md` | `710c5e258b99a53b` | 0b18bb6460 2026-12-10 | the controlled 3-D fit of Gault+2021's cubes: per-object i and V nodes, its NOT EVALUABLE word |
| `closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_table.csv` | `1cdf17fa888a9a51` | 0b18bb6460 2026-12-10 | INPUT: per-object i_med, Vc_outer, D, quality (the measured i primary) |
| `closure_2026_12_09/FMX1_controlled_hud_forward_model/fmx1_huds_v5b.jsonl` | `eb2e94a9db3bf60f` | 0b18bb6460 2026-12-10 | INPUT: per-object velocity nodes vnodes_kpc / Vc_med (the measured R_t) |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/RESULT.md` | `3a5d194651472490` | 38d220c17b 2026-12-09 | the uncontrolled 3-D fit: per-object i_v1 and Delta; its NOT EVALUABLE word |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/rhc1_table.csv` | `17c82ef7845eba44` | 38d220c17b 2026-12-09 | INPUT: i_v1 per object (the V3 variant) |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/targets.csv` | `bc159cfdccbd7e2a` | 38d220c17b 2026-12-09 | INPUT: D and mass model per cube row |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/AVAILABILITY.md` | `81ff2e4592764ad5` | 5dd075dfbd 2026-12-09 | which products exist per object (class C/T/N); Sijeg/MALS = none |
| `closure_2026_12_09/RHC1_resolved_hud_kinematics/FETCH_LOG.md` | `8f39ea15ffd65712` | 0504921ebb 2026-12-09 | the 11 Gault cubes and their hashes (Carl's browser download) |
| `closure_2026_12_07/HRC1_hud_resolved_curves/RESULT.md` | `0b0bbac9a6516983` | 50f5795192 2026-12-06 | the 15 resolved rows incl. non-HUDs; its 'Gault: velocity maps, no speeds' limit |
| `closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv` | `90b777efedf7a78d` | e323b2ba97 2026-12-06 | INPUT: published per-object i, V, R_out, D, method, source |
| `closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_table.csv` | `a4cf15e889dc05a5` | 8bc539aa0c 2026-12-06 | the per-row Delta table (context for R5) |
| `closure_2026_12_08/HCR1_hud_joint_corner/HCR1_CRITERIA.md` | `c48dd9b848c43a31` | 49ccb0a895 2026-12-07 | the D10c instrument's frozen criteria (AGC 114905 levels, words) |
| `closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md` | `b97c2f7a8e81351d` | ee951d7590 2026-12-07 | the J corner and AGC 114905's interval, as graded |
| `closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv` | `21ecdaebf28a2435` | ee951d7590 2026-12-07 | INPUT: the 105 HUD rows and their committed per-row Delta at the J corner |
| `closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json` | `79bc18e298356dc8` | ee951d7590 2026-12-07 | INPUT: the J corner parameter set and its boot medians |
| `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.py` | `4a1440a956b6d38a` | cbee4e17e7 2026-11-29 | INPUT (read-only import through inc2): HUD rows, the HI forward model, gl, boot_median |
| `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv` | `7bcd6853fd230221` | cbee4e17e7 2026-11-29 | the 105 + 9 chain rows (context) |
| `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_resolved.out` | `395ac1e56528a549` | cbee4e17e7 2026-11-29 | the width/resolved ratio 1.19 (n 8) quoted in the report's bias note |
| `closure_2026_11_19/HIW1_udg_hi_width_red_team/RESULT.md` | `3b29ade0bebceefa` | cbee4e17e7 2026-11-29 | HIW1's word and its resolved-curve findings |
| `closure_2026_11_19/INC2_udg_inclination_selection/inc2.py` | `627d08dd977e9c3c` | cbee4e17e7 2026-11-29 | INPUT (read-only import): the inclination distribution path HCR1 uses (pci, hud_vc_w, k_ind) |
| `real_research/data/alfalfa_huds_leisman2017.tsv` | `b07be422ab7df813` | f33d4e86a9 2026-09-03 | INPUT: the ALFALFA HUD table (W50, r_h, M_HI, cz, S) |
| `closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/mir1_table.csv` | `eb166dbdd79b2fc3` | cbee4e17e7 2026-11-29 | INPUT: the six channel-map rows (inadmissible: A2/A4) |
| `closure_2026_11_19/MIR1_mirashi_udgs_and_agc242019_distance/RESULT.md` | `99df05044331b939` | cbee4e17e7 2026-11-29 | MIR1's word (channel-map widths, NO VERDICT) |
| `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv` | `6bc28f77ac26598d` | cbee4e17e7 2026-11-29 | INPUT: the twelve FRIDA objects (inadmissible: no kinematics) |
| `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/frd1_results.json` | `347ffc7783d7cad8` | cbee4e17e7 2026-11-29 | FRD1's sealed results (context) |
| `closure_2026_12_09/RAW10_g10c_raw_hi/RESULT.md` | `7bb4134a428b68bd` | a9074ec9ac 2026-12-09 | the single-dish 91-row rebuild (inadmissible: A2) |
| `closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv` | `d6e8009349d3b686` | a9074ec9ac 2026-12-09 | INPUT: the 91 HUD rows' W50-based chain |
| `closure_2026_12_10/RAW_CUBE2_17a210_huds/FROZEN_CRITERIA.md` | `cebf8362638340be` | bf5ae3defe 2026-12-09 | the frozen but unexecuted 17A-210 pipeline (ten further HUDs) |
| `closure_2026_12_10/RAW_CUBE2_17a210_huds/NRAO_REQUESTS_FOR_CARL.md` | `d4587258cf174bb3` | (untracked) | UNTRACKED: the restore list (evidence the data were never fetched) |
| `closure_2026_12_10/RAW_CUBE2_17a210_huds/out/rc2_measure_agc114905_CD.out` | `f3f54184c3c7c123` | (untracked) | UNTRACKED: the only measurement in that lane (K0 on AGC 114905's existing cube) |
| `closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/README.md` | `d5b1e47eac3e5779` | c9cd82f3bd 2026-12-09 | the 16-target prospective programme; its own D10c caveat |
| `closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT/plan/targets_ranked_97.csv` | `35f346b9bc2e4df4` | 3bfa9dde37 2026-12-09 | INPUT: 97 ranked, 16 frozen, 8 reserves |
| `closure_2026_12_10/TLT1_hud_tilt_audit/RESULT.md` | `a4b3ad603b8f920e` | ea9be9624b 2026-12-10 | the tilt audit: no method at 2-3 beams measures low tilts |
| `closure_2026_12_10/TLT1_hud_tilt_audit/tlt1_table.csv` | `200078202c1f62bf` | ea9be9624b 2026-12-10 | INPUT: per-object tilt variants (context) |
| `closure_2026_11_19/WRB1_resolved_udg_kinematics_matched/RESULT.md` | `7a291891e04ad257` | cbee4e17e7 2026-11-29 | public resolved samples hold almost no HUD-like objects |
| `closure_2026_11_19/WRB1_resolved_udg_kinematics_matched/wrb1_tableA.csv` | `c68ea275ac6eef22` | cbee4e17e7 2026-11-29 | INPUT: WALLABY kinematic rows (context) |
| `closure_2026_11_19/WRB1_resolved_udg_kinematics_matched/wrb1_tableB.csv` | `831e75caa5d81810` | cbee4e17e7 2026-11-29 | INPUT: SPARC rows (context) |
| `closure_2026_11_19/UDL1_udg_kinematics_literature/NOTE.md` | `38fbea5cf88a7eba` | cbee4e17e7 2026-11-29 | the literature census: MP2019/2022/2024, Gault 12, Shi, Sijeg, Mirashi (PROVISIONAL look-ups) |
| `closure_2026_12_07/OWNER_DECISION_2026-12-07c_HUD_RESOLVED_CURVES_FETCH.md` | `9390410b3af82497` | 834700ab63 2026-12-06 | the owner's GO for resolved curves; 'not in the record: full radial curves point by point' |
| `closure_2026_11_19/TRG1_hud_archival_distances/RESULT.md` | `10e8f4fc47c71c37` | cbee4e17e7 2026-11-29 | no primary distance for any HUD/FRIDA object (the distance clause's rule) |
| `closure_2026_11_19/UDP1_udg_population_host_field/FROZEN_CRITERIA.md` | `bd2efe6f6d57fa65` | cbee4e17e7 2026-11-29 | the AGC 114905 resolved row's provenance (UD1) |
| `closure_2026_12_09/MLS1_mals_cube_agc748816/RESULT.md` | `bee92b58ea919c50` | dfd2c67268 2026-12-09 | no public MALS cube; AGC 748816's numbers are paper values |
| `closure_2026_12_10/FXG10_g10c_fix/RESULT.md` | `4cc53e56564fefd1` | f1d3dfecb3 2026-12-10 | G10c's gate word (NO ROUTE / FAILS) — unchanged by this lane |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/REPORT.md` | `c10dbf5c9c7469eb` | 10b1fea78a 2026-12-12 | the 115 = 105 + 9 + AGC 114905 partition (membership source) |
| `qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/REPORT.md` | `582e27fe6839ffb6` | f67404c5e3 2026-12-12 | the SLACS half's ceiling (30.214/30.559 % vs 31.0 %) — named, not graded |

## The 31 hashed inputs (full sha256 printed in `qw9_audit.out`, section K6)

`scripts/qw9_audit.py` hashes every INPUT file above at run time and prints the full value; the list is the `REL`
dictionary in that script. A mismatch cannot pass silently: the value printed in the `.out` and the value in this
file are the same computation, so a moved file shows up as a different hash in the run, not as a silent reuse.

## Not read, and why

- **Gault+2021's paper and its global tables T1-T4** (inclinations, PA): not on disk in the record; HRC1's
  AVAILABILITY lists them as a direct link never fetched. Their inclinations are therefore not used, and the
  Gault-cube inclinations used here are the record's own fits (RHC1, FMX1).
- **Mancera Pina+ 2019/2020/2022/2024, Shi+2021, Sijeg+2024, MALS 2026, Mirashi+2026 papers**: the numbers
  used are the record's committed transcriptions (`hrc1_inputs.csv`, `mir1_table.csv`, `UDL1 NOTE.md`), not
  values read from the papers by this lane. UDL1 marks its look-ups PROVISIONAL and its numbers are quoted
  only as the record's provenance for a measured i, never computed with.
- **The VLA 17A-210 measurement sets**: never restored, not on disk.
- **AGC 114905's raw visibilities / Gault cube**: not used; the record's own reductions are cited.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
