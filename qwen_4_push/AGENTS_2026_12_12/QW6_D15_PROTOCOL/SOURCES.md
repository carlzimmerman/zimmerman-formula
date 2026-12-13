# QW6_D15_PROTOCOL — SOURCES (every record file read, with commit pin)

Commit pins are `git log -1 --format=%h -- <path>` on the landing branch at lane time; a pin names the
last commit that touched the file, not a guarantee that no sibling lane changed it afterwards. Untracked
working-tree files are marked and hashed. Nothing outside this folder was edited. kappa = 1/2, 5.41 and
L* FITTED; footings never pooled.

## Wave / dispatch / proposal

| file | pin | what it supplied |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | wave house style, deliverables, commit discipline, termination line for the wave |
| `qwen_4_push/neon_suggestions/03_NEXT_DISPATCH_QUEUE.md` | untracked working tree, sha256 a3ca9e43b55fe7c6... | lane 6: the QW6_D15_SYSBREAKER task and the sigma_b <= 0.020 target |
| `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md` | untracked working tree, sha256 24ef9d538a556578... | the N4 proposal: 66-month epoch-astrometry veto + projected radial-vs-tangential anisotropy, target sigma_b <= 0.020 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/REPORT.md` | 617d9d6c70 | the retirement rule (registered post-DR4 D15 landing LAW_FIRST_EXCLUDED at 3 sigma_b), the DR4 label UNDECIDED at 0.38/0.60 sigma from the anchor and 2.19/2.75 sigma from Newton, sigma_b 0.0629/0.0572, sigma_sys(b) 0.0412/0.0300, the requirement sigma_b <= 0.0269/0.0320 |

## The frozen DR4 protocol and its estimator

| file | pin / hash | what it supplied |
|---|---|---|
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | 2a18b570e8; sha256 7c884e0e0a4cb9cb... | `make_population`, `vtilde_of`, `gamma_of_y`, `y_extN`, `bin_medians`, `fit_gamma`, EDGES, VTCAP, MINBIN, GRID, ANCHOR, GAMMA_TARGET/ALT, the DR4 error scaling 0.372/0.718 |
| `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` | a553a4a663 (Amendment 22 "after" digest) | the frozen cuts, N = 30,000, the two scored statistics, Amendment 20's anisotropy split |
| `campaign_fresh_gravity/CFG943_dr4_readiness/README.md` | 7356bb671d | the registered estimator's power table (A0 Newton 1.0037 +- 0.0168 at N = 30,000), the guard zone and the MOND power gap |
| `campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_common.py` | 7356bb671d | the byte-exact `mock_population` replica, `velocities`, `BOOSTS` (B1/B3 Arm A floor) |
| `campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_model_medians.npz` | 7356bb671d; sha256 497992dbf53f69cb... | the frozen 3,000,000-pair model medians used by E0 |
| `dr4_push_2026_11_05/DP2_n_forecast_triples/FROZEN_CRITERIA.md` | c9d368f7e4 | the DP2 A-T triple model and A-D epoch/Dphys detection model, f_t = 0.05/0.10/0.20 and the 0.10/0.30 mas thresholds |
| `dr4_push_2026_11_05/DP2_n_forecast_triples/README.md` | 583697a4f7 | the committed triple shifts (+0.007/+0.013/+0.022/+0.042 at f = 0.05/0.10/0.20/0.30, K = 300) and the Dphys removal fractions 0.026/0.051/0.102 |
| `dr4_push_2026_11_05/DP2_n_forecast_triples/dp2_triples.py` | 583697a4f7 | the triple-parameter draws, the baseline-averaged kick, the mass term and the epoch-signal formula, reproduced in `qw6_common.py` |
| `dr4_push_2026_11_05/DP3_release_day/FROZEN_CRITERIA.md` | d66d012f57 | the D6 sigma_sys recipe (a)/(b)/(e)/(g2) and the DR4 release-day chain |
| `dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py` | cdd71a3246 | the executable sigma_sys recipe: (b) = max(0.020, 0.5 x spread), the ladder rungs V1/V2/V3, (a) = 0.020 |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` | sha256 43badf73ec687097... | the registered DR4 catalogue: 7,416 pairs, median s 4.085 kAU, median M_tot 1.254, median d 179.4 pc — the mock sample frame only |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log` | f099fe2f8c | the registered gamma-hat 1.1375/1.1575, sigma_fit 0.0475/0.0487, 7,416 pairs |
| `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.out` | f1e9d9db8d | the registered sigma_sys(b) 0.0412 and sigma_b 0.0629/0.0572 |
| `dr4_push_2026_11_05/DP8_release_path_wiring/RESULT.md` | fed88194de | the DR3 replay of the D6 ladder and the 0.0412/0.0375 values |
| `dr4_push_2026_11_05/DP8_release_path_wiring/checks/c2_d6inputs_seedmean.out` | fed88194de | single-seed (b) 0.0412 vs seed-mean 0.0200 and the 0.0825 spread — the 0.0412 floor's anatomy |
| `dr4_push_2026_11_05/DP5_dr4_fetchers/FROZEN_CRITERIA.md` | c4c56e708e | the stage-A/NSS fetch specification behind the DR4 sample construction |
| `dr4_push_2026_11_05/DP5_dr4_fetchers/README.md` | 80a930c593 | the DR4 extract paths and the NSS id-file plumbing (not exercised: no network) |

## The DR4 follow-up anatomy (companion/systematic context)

| file | pin | what it supplied |
|---|---|---|
| `closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_facts.json` | 205e0e2268 | the flat-offset mu 0.1812 +- 0.0265, the RUWE-linked companion term, the rise +0.0318 +- 0.0077 (ux1), the bright/companion slopes (bt1), the pma1 motion-change excess, the clean-third 1.0775/1.0650 controls |
| `closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/README.md` | 205e0e2268 | the post-hoc information-only status of the DR4XA1 synthesis |
| `closure_2026_12_05/DR4TIA1_blind_triple_injection_audit/RESULT.md` | dae7952718 | the hidden-companion injection populations (P-DR4, P-C, P-LO, P-HI, T2), the Newtonian known answer 0.993 +- 0.007 (sd 0.0407), the separation rise and the veto-count anatomy |
| `closure_2026_12_05/DR4TIA2_velocity_free_companion_fit_then_blind_gamma/RESULT.md` | d0391d0730 | the companion-fit detector failures (bright-star listing, low-RUWE binaries), the W_U blind window log P 4.5-6.0 d at q < 0.3-0.7, f_hi 0.092 — the population behind B4 |

## What this lane did not read

No DR5/D15 astrometry, epoch data, NSS orbital columns, RV, or archive query was read; the lane used no
network. The DR4 extract directories (`real_research/data/widebinaries/...`) and the DRX lane outputs beyond
the committed facts above were not opened. The two neon suggestion files are untracked working-tree
documents; their sha256 is given because no commit pin exists.

________________
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
