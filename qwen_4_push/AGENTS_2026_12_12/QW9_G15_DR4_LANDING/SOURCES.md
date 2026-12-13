# SOURCES — QW9_G15_DR4_LANDING

Every record file this lane read, with its commit pin (`git log -1 --format=%h -- <path>` at the reading
time) and its content hash where the lane froze one. Nothing here is edited by this lane. Paths are
repo-relative. Read order is the order below; the house-rule files first.

## 1 · House rules and the frozen row

| file | pin | what this lane takes from it |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | the wave's commit discipline (criteria alone first, private index, pathspec add), the deliverable list, the lane words, "footings never pooled", no network, "an invented PASS is the one fatal error" |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | the 2026-12-12 termination line, used verbatim |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | **§0 the arrival check and the read rules; §2 the G15 row in full**: the label rows, the anchors `1.1614 / 1.1917`, `k = 3`, guard `1.23`, gate `0.048 / 0.058`, the robustness rule `(a),(e),(g2)`, the D15 definition, the `sigma_b` / `sigma_fit` / pair table of §2(b), the outcome-to-word table §2(c), and the sentence "the registered 7,416-pair DR4 catalogue and its label are frozen and are not re-read" |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` | the G15 row's filed word **CANNOT BE DECIDED WITH DATA IN HAND / same**, `gamma-hat 1.1375, +2.19 sigma / 1.1575, +2.75 sigma`, `label UNDECIDED`, `sigma_b now 0.0629 / 0.0572`, and the tally rule |

## 2 · The label's frozen machinery (all read-only, all hashed)

| file | pin | sha256 (this lane) | what this lane takes |
|---|---|---|---|
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8` | `7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9` | **run unmodified** as a subprocess (`--catalog` only); constants `A0_CAN 9.36e-11`, `A0_ALT 1.13e-10`, `GEXT_PHYS = 1.9*A0_CAN`; the estimator, the frozen cuts, the self-test gate |
| `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py` | `7b3d933e3f` | `f5df0243fa7d4b56a0b0d3001ad1bd5d968ee12facdab382b42d37fc57f1a749` | the label semantics copied verbatim (§3 of the criteria), `ANCHOR = {1.1614, 1.1917}`, `K = 3`, `GUARD 1.23`, `GATE {0.048, 0.058}`, `SYS_A = 0.020`, `sigma_b_from_ladder`; and run unchanged for control C3/C4 |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` | `f099fe2f8c` | `43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3` | **the registered 7,416-pair DR4 catalogue** (`sep_kAU, v_perp_kms, M1, M2, d_pc, …`); row count checked |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.json` | `57de6b9325` | — | the filed label cell, per footing: `gamma 1.1375 / 1.1575`, `sigma_fit 0.0475 / 0.0487`, `sigma_b`, the four edges, `z_N`, `z_A`, `label UNDECIDED`, the robustness sub-labels |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` | `8dd8f50f84` | — | `sigma_sys (b) 0.04124999999999912 / 0.02999999999999936`, `(a) 0.020`, `(e)`, `(g2)`; the ladder `base_gamma`, `shifts` (V1, V2, V3) and `seed_mean_entry` used by control C7 |

## 3 · The Newton-side number

| file | pin | what this lane takes |
|---|---|---|
| `covariant_push_2026_10_22/C6_literal_cassini/README.md` | `ae428dc252` | the record's line "**Wide binary (1.5 M☉, 20 kAU): γ_v − 1 = 8.1e-6 (24 pc), 1.87e-6 (50 pc) and 5.8e-7 (90 pc)**"; "the anomaly is the hedgehog GM/L★²" |
| `covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini.py` | `ae428dc252` | the object: `iso = 0.5 * (s20 / (Lpc * PC)) ** 2` with `s20 = 20e3*AU`, `AU = 1.495978707e11`, `PC = 3.0857e16`, `LSTARS_PC = [24.0, 50.0, 90.0]`, and the header "gamma_v - 1 (Route F monopole in the Galactic field) vs CFG740 isolated 1/2 (s/L*)^2" |
| `covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini_results.json` | `ae428dc252` | `R3_wide_binary[f"{footing}|{L*}"]["CFG740_isolated"]` = `8.161142016416764e-06 / 1.880327120582423e-06 / 5.803478767229699e-07` (control C6, bar 1e-12), and the Route F full-field `gamma_minus_1` cells (canonical/alt, E0-E3) |
| `doors_push_2026_10_22/D7d_screened_q2/d7d_screened_q2.py` | `b26f14bb82` | the same `iso` line and constants (the parent lane C6 reproduces); read to confirm the formula's provenance, not re-run |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/FROZEN_CRITERIA.md` | `532e0dc567` | the record's own Newton-side statement: "a 1.5 M☉ binary at 20 kAU has γ_v − 1 = 8.1e-6 / 1.9e-6 / 5.8e-7 at L★ = 24 / 50 / 90 pc on both footings (γ_v = √γ_r, Route F monopole in a uniform Galactic field)" |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/README.md` | `95303af61c` | the pin PREREG §2 cites for the 8.1e-6 claim (confirmed to be this commit); its disclosure "Not blind: the record already had γ_v − 1 = 8.1e-6 … (C6, v3)" |

## 4 · The lanes this one composes with (read, not re-run)

| file | pin | what this lane takes |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/FROZEN_CRITERIA.md` | `f673e46a75` | the three-kernel definitions and the label's two kernel-dependent inputs (read to know what is kernel-dependent; this lane runs **no** kernel swap) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/REPORT.md` | `383a56ef99` | the six-cell table (label `UNDECIDED` in every cell), the filed cell `z_A +0.380 / +0.598`, the K-ROUTEA and a0-line asymptotes `1.153673808 / 1.190797893` and `1.097505438 / 1.119849231` used in the anchor-variant table (information only) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/qw8dk_derive.py`, `qw8dk_kernel_run.py` | `47aa0f7e53` | the method of running the pipeline read-only by import (this lane instead runs it as a subprocess, unchanged); the three anchors' arithmetic checked against these numbers |
| `qwen_4_push/AGENTS_2026_12_12/QW8_DR4_KERNEL/QW8_DR4_KERNEL_results.json` | `47aa0f7e53` | cross-check of the QW8 filed cell before this lane computed its own |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_TOP/REPORT.md` | `d13c45be72` | the K-AQUAL band `[1.161400, 1.181400] / [1.189200, 1.224200]` and the asymptote `1.177377080 / 1.212800198` used in the anchor-variant table (information only) |
| `qwen_4_push/AGENTS_2026_12_12/QW8_BAND_TOP/FROZEN_CRITERIA.md` | `8bd95e50bd` | the band's provenance (its `H1-H5`) so the variant table cites the object, not a number out of context |
| `qwen_4_push/AGENTS_2026_12_12/QW8_SYNTHESIS/SYNTHESIS.md` | `e10fcc1406` | S14's L6 status (BROKEN: the mass-deficit arms) and K5 (the wide-binary window is not converged; the composite is report-only) — context for §7's open steps; this lane uses no S14 number |

## 5 · What was NOT read or used

- No D15 sample exists; none was read, built or simulated.
- No Gaia catalogue other than the registered `wide_binaries_dr4.csv` was read.
- No QW8_BAND_KAQUAL output, no QW8_KERNEL_ATTR number, no sibling QW9 lane's work (read only where the
  variant table cites a published endpoint).
- No network. No lakefile, no Lean file, no record file edited. No file deleted.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
