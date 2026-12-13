# QW5_MEMBER_VS_LENS · SOURCES

Every record file read by this lane, with the commit pin (`git log -1 --format=%h -- <path>`) at the time of
the run. All are read-only; nothing outside the lane folder was written. No network.

## The member (the object taken to data)

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json` | `183b5fcafa` | the six cells' committed inner coefficients `c_k`, `x_ta`, `eta`, `r_M`, `Q_profile`, `C_08`, `C_x` (the prediction's profile; A0b) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/scripts/qw5im_solve.py` | `183b5fcafa` | the frozen construction re-implemented in `scripts/qw5mvl_common.py` (the BVP, the degree-7 inner pair, the root rule) for A0a |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/REPORT.md` | `183b5fcafa` | the member's provenance, the `q2 = 0` origin class, the band values, the six W1 CENTRAL controls |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json` | `9db154b619` | the stored annulus control values (indirectly: the member's `C` anchors) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/FROZEN_CRITERIA.md` | `ffea781f25` | the annulus construction's frozen conditions |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md` | `9db154b619` | the origin lemma (`q2 = 1` has no `C^2` carrier), the annulus member |

## The record's charge, layout and fits

| file | pin | used for |
|---|---|---|
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py` | `2b49fa87e9` | `M3` and `node_params` (the record's charge and the layout parameters) |
| `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz` | `2b49fa87e9` | the node grid (`LMG` 7.0-13.0, `ZG` 0.0-0.85) |
| `astra_63_push/compensated.json` | `74fbabafbb` | `shell_edges`, `tenths_of_XMb` (the 10.75 row), `donor_edges` |
| `astra_63_push/compensated_results.json` | `74fbabafbb` | the six stored static records at log10 M_b = 10.75, z = 0.3 |
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | `T = 1 + Q`, `g = G M T/r^2`, the point-baryon split, the `F[C,Q]` split |

## The estimator and the same-Lambda background

| file | pin | used for |
|---|---|---|
| `closure_2026_11_10/SRH1R_blind_lensing_regrade/srh1r_model.py` | `d74922437a` | the record's own projection/ESD (`project`, `dsig_exact`), imported read-only in A3/C2; the constants `G, c, MSUN, KPC, MPC, h, Omega_b, Omega_c` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md` | `8868a98052` | the ray geometry, `kappa = 4 pi G D_eff Sigma/c^2`, the same-Lambda cancellation, `kappa_bg = -2.3215000734e-02` / `-3.3905328634e-02`, the geometry `D_eff = 0.7878 Gpc`, `L = 3.4057 Gpc` |
| `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/FROZEN_CRITERIA.md` | `ffa1ba7e3b` | H1-H9 (the chart, the weak order, the background as a solution, the estimator definitions) |
| `qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/qw4_lensing_lib.py` | `8868a98052` | `Lambda_of` (16 pi a0^2/c^2), `Lam_nd`, `rho_Lambda`, `geometry` (the same formulas re-implemented locally) |

## The data facts

| file | pin | used for |
|---|---|---|
| `real_research/data/slacs_auger2009_lenses.tsv` | `f33d4e86a9` (file), sha256 `d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d` | the 70 SLACS lenses: `R_E`, `z_l`, `z_s`, `F_c`, `F_s`, `log M_c`, `log M_s`, `Re(V)` |
| `closure_2026_12_11/SLX1_strong_lens_fdm/slx1.json` | `5ae71b2c0d` | the frozen medians `f_obs` = 0.605 / 0.310 and the registered predictions 25.2% / 28.0% / 17.7% / 20.0% |
| `closure_2026_12_11/SLX1_strong_lens_fdm/slx1.py` | `5ae71b2c0d` | the estimator's definition (`f_DM = 1 - 1/B`, Auger's cosmology, the table read) |
| `closure_2026_12_11/SLX1_strong_lens_fdm/RESULT.md` | `5ae71b2c0d` | the words, the 16-84 bands, the estimator notes (V vs I, B2-B5) |
| `closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json` | `ee2666f778` | the 12 X-COP points (`r_kpc`, `Mb_tot`, `R`, `yN`), 258 points in total |
| `closure_2026_12_11/MMR1_missing_mass_ratio/RESULT.md` | `ee2666f778` | `R = M_obs/M_B` (form B's law on the baryons), the medians 1.64 / 1.52, the `r_ta` exact `M_b^(-1/6)` law |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES/REPORT.md` | `e4cbd3dcf3` | the frozen A1 lines: missing mass inside SLACS `R_E` 1.88e11, inside `R500` 5.07e13, inside 2 Mpc 2.27e13 Msun, with the `M_req = (R-1) M_b` convention |
| `qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES/FROZEN_CRITERIA.md` | `50ee7d60ea` | the A1 anchor definitions |

## The wave's instructions

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, words, commit discipline, deliverables, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `02abf2c08c` | the wave-5 state, the completed lanes, the open items |

All paths above are repository-relative. The pins were read from the worktree at run time and are the commits
the committed scripts will read on a rerun of `main` at or after `19349cbf6b`. If a sibling lane edits one of
these files mid-run, the numbers of this lane refer to the pin printed here; no read-only file was modified.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
