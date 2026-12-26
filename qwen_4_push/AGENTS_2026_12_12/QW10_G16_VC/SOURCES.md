# QW10_G16_VC · SOURCES

Every record file this lane read, with the commit that carries the version read, and what it was used for. Pins are
`git log -1 --format=%h -- <path>` on branch main at the lane's run time (2026-12-13). Read-only throughout; nothing
outside this lane folder was written. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

| file | commit | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house rules: criteria alone first, pathspec commits, no network, no fabricated numbers, termination line, words, footings never pooled |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | wave 5 brief and this wave's termination line (2026-12-12) |
| `qwen_4_push/AGENTS_2026_12_12/QW10_CLOSURE_MACHINE.md` | `b66be59a40` | the successor map (G16 -> the G16_VC line this parent dispatched) |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | §7 G16 row; option G16-P; the row is NOT DECIDED for want of D16 |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/FROZEN_CRITERIA.md` | `5498a0cd31` | the frozen row: q_rho bands and kill, K_z line, **V_c against the LFL1 form-B bands with the 5 km/s G12 allowance**, A*, M(<80), chi2/dof; R1/R2/R3 definitions; U2/U4 |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/REPORT.md` | `b62b0efe21` | the one-gate miss and its numbers (R3 203.2/207.4 vs 217.6/222.9, -14.4/-15.5 = 2.9x/3.1x) |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/scripts/qw9_common.py` | `b62b0efe21` | **the instrument**: `Working` (grid + census + Newton solve), `Field`, `vc`, `kz_over_2pG`, `field_aqual_exact`, `spherical_round`, `qrho`, `kz_grade` — imported unchanged |
| `qwen_4_push/AGENTS_2026_12_12/QW9_G16P_SHAPE/QW9_G16P_SHAPE_results.json` | `b62b0efe21` | R2/R3/S1 V_c and K_z (K1); R3's other five gates (carried, D4); grid facts (`Mb`, `Mb_of_8p122`) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/FROZEN_CRITERIA.md` | `c942a20497` | the q_rho proxy definition and the G16 comparator row QW9 inherited |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/REPORT.md` | `49108971f7` | the record's zero-new-parameter M1 and its committed numbers (the baryonic model of R1) |
| `closure_2026_11_28/LFL1_like_for_like_milky_way/RESULT.md` | `8085f60556` | the form-B bands at R0 and 20-60 kpc, both footings ("five s, four masses") |
| `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` | `a191b4f001` | the band's definition: form B read "with the baryon scale s free inside the sealed census band"; the scalar-row rule |
| `closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py` | `8085f60556` | `baryon_profile()` (lines 64-69), the sealed-census effective-mass recovery used for the s axis |
| `closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py` | `7fb6d6312f` | `Sealed.band()` (min/max over `at_s`), `Sealed.curve()` (linear in s), `SEALED_SHA`, `VAR`, `R0_SET` — the band's own reading |
| `campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json` | `8fb1f2c622` (sha256 `f8bea44f44c8...`, MWB1's `SEALED_SHA`) | `settings.s_list`, `settings.census_stars`, `settings.kernel = nu_mono`, `bands[*].RMv.P2_Vc_R0.at_s`, `baryon_variants[*].Mb_grid`, the per-variant `Vc_R0` |
| `campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predict.py` | `8fb1f2c622` | the RM-v construction (lines 122-124, 138-142): `Mc = r (r nu_mono(g/a0) g)/G - M_enc` with the **plane** baryon field; `rho_b1(s) = s * rho_stars + gas` (line 93) |
| `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py` | `ee61cf9023` | the census `mcm` (McMillan 2017 stars + HI/H2 gas, `MCM = 5.43e10`), the grid, `solve`, `rho_gas` |
| `qwen_4_push/AGENTS_2026_12_12/QW8_KERNEL_ATTR/REPORT.md` | `256539a056` | the kernel attribution: the record's field equations -> K-AQUAL (`mu = x/(1+x)`); the analysis pipeline -> K-ROUTEA (`nu = 1/(1-e^-sqrt y)`) |

## Committed by this lane

| file | note |
|---|---|
| `FROZEN_CRITERIA.md` | commit `7635257835`, **alone**, before any script, number or output existed in the folder |
| `scripts/qw10_common.py`, `scripts/qw10_run.py`, `scripts/qw10_twins.py`, `scripts/qw10_check.py` | the lane's code; the record's instruments imported read-only |
| `QW10_G16_VC_RUN.out`, `QW10_G16_VC_results.json` | the run's capture and numbers |
| `QW10_G16_VC_TWINS.out`, `QW10_G16_VC_twins.json` | the twins (4/4 detected) |
| `QW10_G16_VC_CHECK.out` | the checker (40/40 PASS; `--mutate` exits 1) |
| `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `twins/MUTATE.md`, `twins/controls/README.md`, `controls/README.md` | the report and its ledger |

No network was used. No record file, sibling lane, lakefile or sealed artefact was edited. `_scratch/` is untracked
and not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
