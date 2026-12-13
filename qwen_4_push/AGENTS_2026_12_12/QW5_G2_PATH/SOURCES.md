# QW5_G2_PATH — sources read, with commit pins

Pins are `git log -1 --format=%h -- <path>` on the local `main` at run time (repo-relative paths; no absolute
paths). "Read" means the file's text or data was used by a script or a sentence of REPORT.md / DEPARTURES.md.
Nothing outside this list was relied on. No file below was written.

| file | pin | date | what was taken |
|---|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | 2026-12-11 | the wave's rules: lane folder, footings, termination line, commit discipline, no network |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | fe3574e0fa | 2026-12-12 | the 25 completed lanes, their words and numbers; the carrier member and member-vs-lens rows |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | 6dfecff195 | 2026-12-12 | the wave-5 dispatch context |
| `astra_63_push/README.md` | 736004a2ef | 2026-12-12 | item 4 (the G2/G15 instruction, verbatim); "even a Newton-side binary verdict retires G2" |
| `astra_63_push/AUDIT.md` | 24b957ae51 | 2026-12-11 | the G2/G15 bullet: FXG2 card, 27.672, S4/EXT 0.99250/0.99641 and 1.01312/0.99859, MUT1best 10.111 / 1.171875 / 1.173906, "the Newton-side G2_N label does pass", RAW2 distances 2.19 / 2.75 sigma, retirement |
| `astra_63_push/CLOSURE.md` | 6d19b7f2a9 | 2026-12-11 | the G2/G15 row of the closure plan: healthy carrier, seven-bin chi2 <= 14.067, S4/EXT in band, G2-R retirement, boost-or-both fails both |
| `astra_63_push/WAVE4_CLOSE.md` | a1c1173e52 | 2026-12-12 | "even the favorable Newton outcome retires G2"; retired/failed/unmeasured kept distinct |
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | 5d43415f65 | 2026-12-07 | row G2 (band 1.1614-1.1814 / 1.1917-1.2267; gamma_v - 1 = 8.1e-6 at 20 kAU, L* 24 pc); section 3 tally 10 / 5 / 2 |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | c80879dc2c | 2026-12-08 | §2 G15 (label lines, sigma_b, sigma_sys(b), the sigma_b table, D15 definition, guard zone); §3 G2 (G2-R vs G2-K, the RETIRED reason sentence, "no other dataset is registered for G2"); §4 G6 |
| `closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A2.lean` | bb899ecca3 | 2026-12-09 | line 43: "G2 for form B with Carl's adopted answer G2-R (decision 2026-12-09b, item 2)"; line 80: retirement only on registered-Newton + RAW2 concordance |
| `closure_2026_12_10/FXG2_g2_fix/FROZEN_CRITERIA.md` | 1c9e032673 | 2026-12-10 | §0 the gate anatomy and reading R (bins <= 14.067, S4, EXT), ALT1, HHG1; §1 the twelve members and their words; §2 controls K0/K1 |
| `closure_2026_12_10/FXG2_g2_fix/RESULT.md` | d06318ebab | 2026-12-10 | bare-law S4 1.147 / 1.207 and bins chi2 48.8 / 84.5; form B 0.9925 / 1.0131; MUT1 K1 (10.111, 1.1719, 1.1739, G1 0.4248); the twelve-member table (S4 1.1856-1.3362, all BREAKS G8; FAILS G2); P18H neutral; mu_K cap 2.3e-4 |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/FROZEN_CRITERIA.md` | 7bf1fc2897 | 2026-12-02 | the grammar's axes; gate order H0, G1, G3, G6, G2; the SURVIVOR definition; calibration cases |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT.md` | 23f492f6ab | 2026-12-03 | the kernel-only table and the G2 estimator's construction (e4, one_seed, the kernel's own two-body benchmark) |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md` | 23f492f6ab | 2026-12-03 | the 3,712-draw map: H0 2,142 / G6 714 / G2 550 / G3 184 / G1 122; the G2 split 232 / 312 / 6; form B's own draw; the "+0.119" range (D5) |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws.csv` | 23f492f6ab | 2026-12-03 | all 3,712 rows: first failing gate, value at first fail, gate path, screen, coupling, clock, content — the reaudit's data |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws_summary.json` | 23f492f6ab | 2026-12-03 | the count vector 122 / 2142 / 184 / 714 / 550 and the 7 tool checks (T6 anchors 1.1614 / 1.1814 / 1.1917 / 1.2267) |
| `closure_2026_12_09/RAW2_g2_raw_gaia/A1/A1_RESULT.md` | 31de768848 | 2026-12-11 | gamma-hat 1.1375 / 1.1575, sigma_fit 0.0475 / 0.0487, sigma_b 0.0629 / 0.0572; +2.19 / +0.38 and +2.75 / +0.60; UNDECIDED / UNDECIDED; "G2 stays FAILS and G15 stays CANNOT BE DECIDED: a rerun of the registered DR4 chain is not D15" |
| `closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md` | 55204df676 | 2026-11-25 | the branch table BN/BS/BM/BL and gamma-hat predictions; bare law 1.1925 / 1.2375 |
| `closure_2026_11_25/DR4BR1_outcome_branch_registry/FROZEN_CRITERIA.md` | 30024796f4 | 2026-11-25 | §3 C-L2: "reported against Arm A's band (1.1614-1.1814 / 1.1917-1.2267) and CW1 (1.149 / 1.208)" — the second reading of the same law |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/REPORT.md` | 183b5fcafa | 2026-12-12 | the FULL member: C4 0.950490-0.952029, C5 worst +4.419e-07, C8 six W1 CENTRAL PASS 6/6, q2 = 0 central pair, join at u_m = 0.20 x_ta |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json` | 183b5fcafa | 2026-12-12 | per-cell x_ta 112.12-123.27, r_M 8.33-9.15 kpc, u_m — the AU-scale separation of M1 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/REPORT.md` | fdebbb9ebe | 2026-12-12 | \|DeltaSigma_member/DeltaSigma_record - 1\| <= 5.7e-10; f_DM(<R_E) 1.10 % / 1.14 % against 60.5 % / 31.0 %; the central hole |
| `qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/QW5_HEALTH_SCREEN_results.json` | 0c8ef60c8c | 2026-12-12 | the verdict block: record placement (0,0) on eps = 0; healthy domain H two components; P14/P16 select neither; 14/14 checks |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/REPORT.md` | 1962338638 | 2026-12-12 | D_bar 0.025495 / 0.023443 against 1, FAIL by 39.2x / 42.7x; the phase-average statistic |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` | 07271facb6 | 2026-12-12 | class J is equivalent to a named condition and is not derivable from (A)'s matching conditions — read for the dynamics enumeration (the joint is a condition, not a mechanism) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/REPORT.md` | 9a2f96ec72 | 2026-12-12 | the derived carrier family's reach law and the two-radius window 64/125 <= C(x)/C(0.8x) <= 1 (read as the carrier context) |

## Read on disk but not pinned

- `neon_push/CLOSURE_PATH_2026_12_08.md` — **untracked by git**, no pin exists. Read for line 131 (the G2-R
  recommendation). Every statement in this lane's deliverables that depends on it is cited from a tracked file
  instead (D8): `astra_63_push/CLOSURE.md`, `astra_63_push/AUDIT.md`, `astra_63_push/WAVE4_CLOSE.md`, and
  `PREREG_OPEN_ROWS.md` §3(c).

## Not read

- Any DR4/DR5 catalogue, pipeline or raw extract (none is needed: G2's frozen word uses no data, and D15 does not
  exist on disk).
- Any other lane's folder (only the five wave-5 carrier/health/surface/joint lanes listed above, each read-only).
- The quarantined `particle_path_a/` tree, any closure_2026_11_* decision file except as quoted through the sources
  above, and any file outside the repository.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
