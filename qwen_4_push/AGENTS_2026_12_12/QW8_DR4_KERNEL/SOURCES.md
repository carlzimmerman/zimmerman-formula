# QW8_DR4_KERNEL — SOURCES

Lane `QW8_DR4_KERNEL`, qwen_4_push wave 2026-12-12. Every record file read, with its commit pin
(`git log -1 --format=%h -- <path>` at the lane's start, HEAD `95ded26cd6`) and the sha256 prefix of
the bytes actually read. **Nothing here was written.** `adopts nothing; changes no gate word`.

## 1 · House rules and the lane's own wave

| file | pin | sha256 (16) | what it gave |
|---|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | — | house rules, lane words, commit discipline, deliverable list |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | — | this wave's termination line (`wave 2026-12-12`), frozen-first rule |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/REPORT.md` | `256539a056` | — | D4's three-kernel finding; the anchors `1.177377` / `1.153674` / `1.097505`; the `y_extN` values `1.464688` / `1.289693` / `1.244828` |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/DEPARTURES.md` | `2390c583ac` | — | D4 (the mixing is reported, not repaired), D11 (the DR4 pipeline was not rerun there — this lane reruns it), D17 |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/QW8_KERNEL_ATTR_results.json` | `a24efe8e8a`-era | — | the six committed anchors used as the C3 control targets |

## 2 · The label machinery (the object this lane re-derives)

| file | pin | sha256 (16) | what it gave |
|---|---|---|---|
| `dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py` | `7b3d933e3f` | `f5df0243fa7d4b56` | the label function, copied **verbatim in semantics**: `k = 3`, Newton `1.000`, guard `1.23`, gate `0.048 / 0.058`, the four rows, the robustness sub-labels, `sigma_b = sqrt(sigma_fit^2 + sigma_sys^2)` |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.json` | `57de6b9325` | `1c0f802e5a9fe543` | the filed inputs and every number control C1 reproduces (`sigma_b` 0.06291114766080752 / 0.05719868879616002; `z_N` 2.1856221848208297 / 2.753559623740424; `z_A` 0.3799008743070394 / 0.5979158040122066; edges; robustness) |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out` | `57de6b9325` | — | the printed label lines `[canonical] LABEL: UNDECIDED` / `[alt] LABEL: UNDECIDED`, and `distances (g-1)/sigma +2.19, (anchor-g)/sigma +0.38` |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json` | `8dd8f50f84` | `fcf81c89b0378d97` | `sigma_sys(b)` `0.04124999999999912` / `0.02999999999999936`; the ladder entries and shifts; `sigma_build`; the seed-mean NSS-off `Delta_bar` `+0.0018` / `+0.0053` |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/O12_sigma_sys.out` | `8dd8f50f84`-era | — | the recipe's printed ladder (V0/V1/V2/V3) and `(b) = max(0.020, 1/2 x spread)` |
| `dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py` | `cdd71a3246` | `5fc753c0e24d502b` | the `sigma_sys` recipe re-run in §P7 of `qw8dk.out` (`NM = 1,000,000`, seed `20261216`, the ladder definitions) |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md` | `f1e9d9db8d` | — | the registered result table (`gamma-hat 1.1375 / 1.1575`, `sigma_fit 0.0475 / 0.0487`, `sigma_b 0.0629 / 0.0572`, `+2.19 / +0.38`, labels UNDECIDED) |

## 3 · The pipeline, the pair sample, the kernels

| file | pin | sha256 (16) | what it gave |
|---|---|---|---|
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8` | `7c884e0e0a4cb9cb` (full `7c884e0e...07c9`, the frozen hash CQ2 records) | `y_newt_from_obs` (the **a0-line** inversion), `y_extN`, `gamma_of_y`, `GEXT_PHYS = 1.9*A0_CAN`, `A0_CAN 9.36e-11` / `A0_ALT 1.13e-10`, `GAMMA_TARGET 1.1614` / `1.1814` / `1.1917` / `1.2267`, `GRID`, `EDGES`, `VTCAP`, the estimator. **Executed**, imported read-only, `main()` guarded |
| `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py` | `cfadb658c0` | `a8e865e30d8d7fda` | PART A's `nu(y) = 1/(1-e^{-sqrt y})` and `x = y*nu(y)` closure (the Route A inversion this lane re-implements as K-ROUTEA); `B_par = nu`, `B_perp = nu/sqrt(1+L0)` — the tensor formula the anchor uses. **Not imported** (it runs a full solve at import); read for the kernel and the tensor |
| `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` | `a553a4a663` | — | Amendment 8(a) ("THE FRAMEWORK HAS CHANGED ITS KERNEL ... `nu(y)=1/(1-e^{-sqrt y})`"), Amendment 8(c)'s four-kernel table (`Route A 1.47342`, `alpha=1 1.29733`, `alpha=2 1.13014`, `Milgrom simple 1.52651`), Amendment 10's band `1.1614 +- 0.0175` / `1.1814 +- 0.0150` / `1.1917 +- 0.0175` / `1.2267 +- 0.0200` and its **total-mass floor / benchmark-corrected top** grading |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` | `f099fe2f8c` | `43badf73ec687097` (full `43badf73...27b3`, the G8 catalogue hash) | **the pair sample: 7,416 pairs**, columns `sep_kAU, v_perp_kms, M1_msun, M2_msun, d_pc, l_gal, b_gal, pa_deg, source_id1, source_id2, R_chance`. This is the data the fit runs on |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pairs_dr4.csv` | `f099fe2f8c` | `ee5e2920fef0da6e` | the converter's pair table (same 7,416 pairs; the loader's other view; used only to confirm the sample's identity) |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` | `f099fe2f8c` | — | the release-day fit lines this lane reproduces (`catalog [a0 canonical] gamma_inf = 1.1375 +- 0.0475`, `... alt footing ... 1.1575 +- 0.0487`, `y_extN=1.4647 | 1.1513`) |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out` | `f099fe2f8c` | — | the same lines in the fit-only capture |

## 4 · The record's kernel statements, PRX1, CQ2

| file | pin | sha256 (16) | what it gave |
|---|---|---|---|
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | `c0e888f2fb0a6a6c` | **the D15 label map** — §2 (G15): the label definition, the four verdict words, the sigma_b ceilings and the D15 → G15/G2 word tables (§3 reads G2 from D15's label). **Note:** the task's "PRX1 §4" is §2 in the committed file; §4 is G6 (globular clusters) |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` | `95303af61c` | `1d65509dbf277fe5` | the adopted theory's reading (v3s screened, Newtonian: `gamma_r - 1 <= 4.45e-05`), the frozen pipeline sha256 `7c884e0e...07c9`, seeds `20261216` etc. |
| `closure_2026_11_06/QX4_udg/aqual.py` | `beabff85b5` | — | `mu_fn(x) = x/(1+x)` — the K-AQUAL kernel, read (via QW8_KERNEL_ATTR K4) and not re-executed here |

## 5 · What is NOT in the repo, and is therefore not used

- No K-AQUAL band and no a0-line band: no full nonlinear ALE-EFE solve exists in either kernel
  (Amendment 10's band is a K-ROUTEA object; `QW8_KERNEL_ATTR` §8 step 1 names this as the missing
  provenance). This lane therefore uses the **analytic** anchor in every kernel (§4 A1 of the
  criteria) and never invents a band.
- No D15 sample (PRX1 §2(a): a Gaia release after DR4). The registered DR4 label is frozen and not
  re-read as a new sample; this lane re-derives **the same 7,416 pairs** in three kernels and says so.
- No 50-seed sweep is re-run (the `Delta_bar` of the NSS-off rung is quoted from
  `sigma_sys_dr4.json`); §P7 is information only for exactly this reason.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
