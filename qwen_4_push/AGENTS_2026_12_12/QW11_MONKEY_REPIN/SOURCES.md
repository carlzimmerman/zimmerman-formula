# SOURCES — QW11_MONKEY_REPIN

Every input this lane reads, with its path and what it is used for. Nothing else is read; no
network; no file outside this list is modified.

## The record's footings and kernel

| file | what it fixes |
|---|---|
| `closure_2026_11_10/CLS2_what_the_cluster_mass_is/FROZEN_CRITERIA.md` §44 | `a0_can = 9.360324825027975e-11`, `a0_alt = 1.1312035414413022e-10` |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/FROZEN_CRITERIA.md` §32 | same footings, "wave footings" |
| `qwen_4_push/AGENTS_2026_12_12/QW8_EFE_ASYMPTOTE` (via `QW8_BAND_TOP` §1) | frozen EFE asymptote `gamma_v = 1.177377080 / 1.212800198`, `w = 1/3` |
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/REPORT.md` §3 | K-AQUAL `nu(y) = (1+sqrt(1+4/y))/2` = form B = the record's closing law; `x_e = 1.9`; `L0`, `B_par`, `B_perp`, the DR4 label |
| `qwen_4_push/QW_MONKEY_LAB/qwenlib.py` | the values it pins (`A0_CAN = 9.3619e-11`, `A0_ALT = 1.1279e-10`) — quoted to show what the pinned copy replaces; **not imported** |

## The target data (read-only)

| file | what it is |
|---|---|
| `qwen_4_push/QW_MONKEY_LAB/click/data_mmr1.json` | MMR1's 258 systems per footing (`closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json`), `R = needed / law-on-baryons`, `sig` in dex; SPARC 153, SLACS 70, KiDS-ISO 12, X-COP 12, KiDS-G11a 8, the three stale G13a rows 3 |
| `qwen_4_push/QW_MONKEY_LAB/click/data_g2_g10c.json` | HUD-G10c 105 rows (`closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv`, `R = 10^D_B_J`) and the single WB-G2 row (`closure_2026_12_09/RAW2_g2_raw_gaia/A1/A1_RESULT.md`, `R = (gamma_hat/anchor)^2`) |
| `qwen_4_push/QW_MONKEY_LAB/click/data_v2_gas.json` | the `fg` column, row-parallel to the two files above, with its flags and its own `doc` |
| `qwen_4_push/QW_MONKEY_LAB/click/deck_v2.json` | the Qwen idea cards (used only if a session turns Qwen on) |

## The record's gate data this lane substitutes (FROZEN_CRITERIA §2)

| file | what it fixes |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW9_G13A_SHEAR_READING/REPORT.md` §3, §5 | G13a's datum: independent HSC-SSP (ESH1) level `+0.239 ± 0.028` dex (Z `+8.598`) can / `+0.252 ± 0.028` (Z `+9.052`) alt above form B; shape `A = +0.028 ± 0.034` (Z `+0.81/+0.79`) PASSES; G13a stays FAILS/FAILS |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G10C_HI_READING/REPORT.md` §1 | G10c's word (NO-DATA on the deciding datum; 10 HUDs of 105 vs the floor 12) and the reading `-0.3472/-0.3861` the HUD rows' `-0.3917/-0.4297` is consistent with (weighting differs) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_TOP/REPORT.md` §1 | the frozen band `[1.1614, 1.1814]` / `[1.1917, 1.2267]` and the K-AQUAL floor/top (`1.1614/1.1814`, `1.1892/1.2242`) reported beside, never substituted |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_KAQUAL/REPORT.md` §1, §3 | the K-AQUAL kernel and the floor's six seeds; `gamma_v` above the floor on both footings |
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/REPORT.md` §1, §4 | the DR4 measurement `1.1375 ± 0.0475` / `1.1575 ± 0.0487`, `sigma_b`, `z_N`, `z_A`, label UNDECIDED |
| `qwen_4_push/AGENTS_2026_12_12/IMPOSSIBILITY_SCOPE_2026_12_13.md` §2, §4 | G2's gate grades the rival's band; the record's own sealed binary prediction is the null (`gamma_r - 1 ≈ 2e-5`); G13a's pass is the data-decided `|Z| <= 2` |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | the gate words: 10 PASSES / 5 FAILS (G0b, G2, G10c, G11a, G13a) / 2 NOT DECIDED; G13a FAILS/FAILS |
| `qwen_4_push/QW_MONKEY_LAB/AUDIT_2026_12_13.md` | the three defects this lane closes (footings, target data, the v2 click word) |
| `qwen_4_push/instructions_from_claude/05_MONKEY_V2_FOR_17.md` | the spec: gates-passed key (§2), the kill rules, "a click is a CANDIDATE" |
| `qwen_4_push/QW_MONKEY_LAB/PROTOCOL.md`, `action/CRITERIA.md`, `click/CRITERIA.md`, `click/CRITERIA_V2.md` | the lab's frozen scoring, walls, seal rule and known limits — kept verbatim where the lane reuses them |

## What is NOT read / NOT touched

`QW_MONKEY_LAB/action_runs/a1`, `click_runs/main`, `click_runs_v2/v2`, their `state.pkl`, and the
live engines `action/action_engine.py`, `click/click_engine_v2.py`, `click/click_report.py` are
**not modified** (the live processes keep running on their own files). `PREREGISTRATION_DR4.md`
and every `*_HASH.txt` are untouched. No file was deleted. No network was used.
