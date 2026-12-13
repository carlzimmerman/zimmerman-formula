# QW5_TWO_LENGTH · SOURCES

Every record file read for this lane, with the commit that last touched it (short hash, printed by
`git log -1 --format='%h %cs' -- <path>` on branch main at the time of the run), and what was taken.
Read-only throughout; no record file was edited. Numbers quoted from these files are printed beside the
file in the REPORT; the lane's own numbers are recomputed by `two_length.py` from the constants and class
inputs listed here.

## Wave and lane context

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` (2026-12-11) | house style, lane words, commit discipline, deliverables, foothings-never-pooled, termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `9bc6ee4169` (2026-12-12) | the 37 completed lanes and their words; the G2/G6 pair numbers and the P_TWO_LENGTH rank (5th) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md` | `068e007289` (2026-12-12) | pair (iii): `6.978 kAU` vs `21.7 pc`, `641x`; P_TWO_LENGTH's ingredients, postulates, conflicts, falsifier; the G2 row's `8.1e-6` and `19,926x/23,667x` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/REPORT.md` | `617d9d6c70` (2026-12-12) | G2 is theory-vs-theory; band `1.1614-1.1814` / `1.1917-1.2267`; class C_M impossible (`[1, 1.147]`, gap `0.0144`); retirement live-not-triggered; M1 carrier not evaluable at AU; ARA7 550 G2 deaths and ceiling `1.0839/1.1192`; D4/D5 record-text notes |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json` | `183b5fcafa` (2026-12-12) | the six cells: `eta = 1.8120920442420851` can / `1.6483727998821915` alt; `x_ta = 112.12474168671008` / `123.27271736087833` in r_M units; `rM = 2.8240059578366997e20` / `2.5688621184528456e20` m; `c3` ranges `0.017374-0.018652` can / `0.013997-0.014669` alt; the C4 two-radius window `0.950490-0.952029` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/REPORT.md` | `9a2f96ec72` (2026-12-12) | the held system E1-E6; the cusp `C = (eta^2/2)u^2 + a3 u^3 + O(u^4)`; `(C_u/u^2)_u = -eta^2 T/u^2 < 0`; the two-shell window |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md` | `9db154b619` (2026-12-12) | the record charge `Q = sqrt(1/4+u^2)-1/2` (`q2 = 1`); the annulus member's six cells and the `64/125` window |
| `qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md` | `2bda0187b7` (2026-12-12) | `1/mu = 5050.505 pc` (B1), one of the record's derived length candidates; the L* candidates none-match statement |

## The record rows and the two-length pair

| file | pin | what was taken |
|---|---|---|
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | `5d43415f65` (2026-12-07) | row G2: band `1.1614-1.1814` can / `1.1917-1.2267` alt, `FAILS/FAILS`, `gamma_v-1 = 8.1e-6` at 20 kAU (L* 24 pc), CQ2/C6 citations; row G6: floors `21.7`/`22.9` pc (D10 `21.68`/`22.85`), D10/PAL1/P4R1 citations |
| `doors_push_2026_10_22/D10_native_Lstar/README.md` | `3ac0573063` (2026-10-22) | floors `21.68` can / `22.85` alt pc (P1 SPS, E_mid, f_b 0.3); the `x_e` bands `0.0747/0.0923/0.1346` can, `0.0678/0.0836/0.1178` alt; Pal 4/Pal 14/NGC 2419 rows |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` (2026-12-08) | G6's two readings and the Pal 4 data context; the G2-R retirement rule; the "L* = 25 pc not rejected / rejection of the unscreened law" row |
| `closure_2026_12_08/TWR1_tidal_window_reopened/RESULT.md` | `dd4e60f4cb` (2026-12-07) | Pal 4's Delta chi2 `+15.09/+17.08` NEWTON PREFERRED and the FORM B CONSISTENT corner `-0.92/-0.62` |
| `closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py` | `dd4e60f4cb` (2026-12-07) | the record constants `G = 6.6743e-11`, `MSUN = 1.98892e30`, `AU = 1.495978707e11`, `c = 2.99792458e8`, `A0 = 9.3603e-11 / 1.1312e-10`, `GPRI = 1.9e-10`, `GCAS = 2.32e-10` |
| `closure_2026_12_08/SFA1_symmetric_filter_action/SFA1_A1_RESULT.md` | `ee23af428e` (2026-12-08) | the ONE length `ell = 6.978 kAU = 0.033830 pc`, AT THE EDGE both footings, post hoc; the windows `6.494-6.978` can / `6.978-7.365` alt; S4 `1.1631/1.2250`, EXT `1.1670+-0.0049/1.2028+-0.0054`, bins `12.404/13.105`; the `ell`-fitted and one-draw limits |
| `closure_2026_12_08/RGT2_form_bg_regrade/RESULT.md` | `c1b2295098` (2026-12-08) | form B-G's G2 PASS / G6 FAIL squeeze; "L* = 25 pc was long enough to screen Pal 4 and too long for the binaries"; the filter bound `7.4e-4` at Pal 4 and Pal 4 NEWTON PREFERRED `+15.05/+17.04` |

## The prior no-go and candidate evidence

| file | pin | what was taken |
|---|---|---|
| `closure_2026_12_08/ALT1_screen_alternation_g2_g6/ALT1_CRITERIA.md` | `09043b5134` (2026-12-08) | the class definitions and required states; WB mass 0.5-2.5 Msun, radius 2-30 kAU, `g_ext 1.9e-10`; P4 mass via `Upsilon` 0.60 to SPS +1 sigma, radius 13.13-15.88 pc; the one-variable switch count |
| `closure_2026_12_08/ALT1_screen_alternation_g2_g6/alt1.out` | `c019505b22` (2026-12-08) | the log10 class bands: WB size `[14.476, 15.652]`, `g_int [-11.482, -8.431]`, `g_ratio [-1.761, 1.290]`, density `[-17.581, -13.353]`, T `[-26.833, -22.606]`; P4 size `[17.608, 17.690]`, `g_int [-11.212, -10.474]`, `g_ratio [-0.313, 0.681]`, density `[-19.349, -18.528]`, T `[-28.602, -27.780]`; the counts (3 switches; NO SCREEN in mass/g_int/g_ratio) |
| `closure_2026_12_09/ASG1_action_grammar_search/RESULT.md` | `5c25b9550f` (2026-12-09) | 37,491,750 members; "G2 and G6 never pass together for any member, on either footing"; the two-length step family 65,610; the density key a GHOST (step ii); the `Q`-carrier ties |
| `closure_2026_12_09/MUT1_lagrangian_mutation_search/RESULT.md` | `29084ef1d5` (2026-12-10) | MUT1best: gk at `0.05832 pc` (`g_e >= 1e-10`), lo step `25 pc`; S4 `1.1719`, EXT `1.1739`, bins `10.111`, G1 `0.4248 x Park`; 0/100 survive +-10%; 2 (can) / 3 (alt) fitted constants; the health break (G8) |
| `closure_2026_12_10/FXG2_g2_fix/RESULT.md` | `d06318ebab` (2026-12-10) | the bare-law S4 `1.147/1.207` and bins `48.8/84.5`; the twelve `N-RE-*` rows (S4 `1.1969-1.3362`, G1 `1.40-2.74 x Park`, G6 Pal 4 max S 0, G8 break); P18H neutral; `mu_K` cap; "no natural route" |
| `closure_2026_12_10/FXG2_g2_fix/FROZEN_CRITERIA.md` | `1c9e032673` (2026-12-10) | reading R (bins chi2 <= 14.067; S4 and EXT in band); the C2 grammar and the natural-length keys RM/RE; the health rule that stops `sqrt(M)` hi branches above ~4e5 Msun (D1) |
| `closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT.md` | `cdabf32986` (2026-12-08) | the Gaussian filter's lift: G8 NOT EVALUABLE as frozen, UNSTABLE beside (negative charge grows as `exp(k^2 ell^2/2)`) |
| `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` | `05e0721a71` (2026-11-29) | section 9: the way out must "source the law without the conserved charge, hold two lengths, pay the switch, and carry energy away" |

## The ARA7 grammar record (independently reaudited here)

| file | pin | what was taken |
|---|---|---|
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws.csv` | `23f492f6ab` (2026-12-03) | 3,712 rows; 550 first-fails at G2; 312 numeric rows; max `1.0839` can / `1.1192` alt; 0 in band; the ceiling row `simple \| QUMOND \| L0 2 r_M M^0.45 \| clock off`; fresh parse by `two_length_common.ara7_reaudit()` |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md` | `23f492f6ab` (2026-12-03) | the 550-death decomposition (232 quoted N + 6 quoted ISO + 312 computed) and the grammar ceiling, used as the cross-check of the fresh parse |

## Constants

`G = 6.6743e-11 m^3 kg^-1 s^-2`, `Msun = 1.98892e30 kg`, `AU = 1.495978707e11 m`,
`pc = 3.0856775814913673e16 m`, `c = 2.99792458e8 m/s` — TWR1 `twr1.py:38` and SFA1 `sfa1.py:63`, both
pinned above. `a0` footings `9.3603e-11` / `1.1312e-10 m/s^2` — the record's FITTED footings.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
