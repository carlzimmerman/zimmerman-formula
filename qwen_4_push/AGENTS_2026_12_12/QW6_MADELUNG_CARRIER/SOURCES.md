# QW6_MADELUNG_CARRIER · SOURCES (every input, read-only, with its pin)

Lane QW6_MADELUNG_CARRIER, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md` commit `912110c16f`, committed
alone before any script. Nothing here is written to; nothing is adopted. Footings never pooled.

## The two lanes this one inherits

| input | pin |
|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT/` (criteria, `qw6_epoch_bbn.py`, results JSON: H_A/H_B backgrounds, `R_0`, `Omega_stiff`, the three `R_max` roots, `p_min`) | criteria `51d854b0ca` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/` (criteria, `scripts/axi2d_common.py`, `axi2d_run.py`, results JSON: the constant-mu baseline 68.68/69.63, 196.5/199.1, q_rho 0.6682/0.6640, `|p| >= 1` inside 2.267 kpc) | criteria `c942a20497` |

## The N1 proposal and the stiffness class it must not overlap

| input | pin |
|---|---|
| `qwen_4_push/neon_suggestions/05_BEST_NEXT_LANES.md` lane 1 (the exact test and the kill list) | file at the wave's dispatch |
| `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md` N1 (`psi = sqrt(rho_c) e^{i theta}`, `mu_eff`, the five payoffs, the pre-registered kills) | file at the wave's dispatch |
| `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md` (N1 as a twenty-lane entry) | file at the wave's dispatch |
| `closure_2026_12_10/OSP2_local_density_key_overlap/RESULT.md` (the forest/well site table, the bounds 17.02/198.25/8.89e6/1.00/0.765/7.08/5.62 per Mpc, the overlap lemma, its scope list) | commit `670292cbce` |
| `astra_63_push/THEORY.md` (the record's `F[C,Q]`: (N1)-(N5), `W(p) = -|p| - log(1-|p|)`, the 1D reduction) | `fbb4b0d5be` |
| `astra_63_push/gravity/Epoch.lean` (`load`, `today`, `stiff`, `sameAction`, `noVacuumRefit`: the a^-6 term) | read via `QW6_EPOCH_BBN_AUDIT`'s provenance section |
| `astra_63_push/FPC1_A10.lean` (the `f(q)` reduction and the chain rule used by the Epoch audit) | read via `QW6_EPOCH_BBN_AUDIT` §2 |

## The data

| input | pin / hash |
|---|---|
| `real_research/data/sparc_data/*_rotmod.dat` (175 files: `Rad Vobs errV Vgas Vdisk Vbul SBdisk SBbul`) | the SPARC Table 2 content per `real_research/data/SPARC_table.README.md` |
| `closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv` (105 graded rows: `W50, Vc_central, Vc_Jcan, D_B_can_J, D_B_alt_J, ...`) | sha256 `21ecdaebf28a24351e31f7ddc470970aa743caec6a136404976520a4603fc40b` (`join/results.json` `inputs`) |
| `closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json` (the corner's medians/CI and the `rt_meas` 4.501715166606062 / ratio 0.7145579629533432) | sha256 `79bc18e298356dc8e6be2ed04f13afd23e4a8fd1946ba56edb90932aedf97b53` |
| `real_research/data/alfalfa_huds_leisman2017.tsv` (the HI widths `W50`, `e_W50` by AGC, rebuilt into the record's bootstrap sigma) | sha256 `b07be422ab7df813aacff68d7fd344b4215d2753b0beec538d17591edbdad562` |
| `closure_2026_11_19/FRD1_frida_udg_sealed_prediction/prediction_table.csv` (AGC 114905's `Vflat_law`, `R50`, `graded=False`) | sha256 `6bc28f77ac26598d5e7600a16a775324166e3bbe66e6386257ef880620345a82` |
| `real_research/data/mw_kz11_bovyrix2013_table3.tsv` (43 Bovy & Rix 2013 rows at `|z| = 1.1 kpc`) | `f33d4e86a9` (as pinned by the G16 lane) |
| PSR1's McMillan baryons + AQUAL solver + grid (`closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_field.py`) | `ee61cf9023 / 6316ddb8ed` (as pinned by the G16 lane) |
| LFL1's published form-B bands, DESI DR2 III (DW1) anchors, CFG514's exact-field `K_z`, QW5_INNER_MATCH's 1D member, QW5_CARRIER_STATIONARY's charge machinery | `8085f60556`, `21748e1d74`, `68494b0bf4`, `183b5fcafa`, `29de2a82b8` (all as pinned by `QW6_G16_AXI2D/SOURCES.md`, which this lane reuses unchanged) |
| MKV1's `mu = 198/Mpc` and the record's `5.41` share | as pinned by `QW6_G16_AXI2D/SOURCES.md` |

## Constants used (all in the criteria, printed in every capture)

`c = 299792458`, `G = 6.67430e-11`, `Mpc = 3.0856775814913673e22 m`, `Msun = 1.98892e30 kg`,
`H_0 = 100 h km/s/Mpc` with `h = 0.6740783101172539` (B2), `Omega_c = 0.266167654061235744` (B2),
`mu0 = 198/Mpc`, `rho_c0 = Omega_c 3H_0^2/(8 pi G) = 2.271697833437651e-27 kg/m^3 = 33.4866 Msun/kpc^3`,
`a0` canonical `9.360324825027975e-11` / alt `1.1312035414413022e-10 m/s^2`, `R_sun = 8.122 kpc`,
`z_ref = 1.1 kpc`, `M_model = 6.681e10 Msun`, `T_CMB = 2.7255 K`, `N_eff = 3.046` (the Epoch lane's H_A set).

## What is NOT in the repo and is not invented

The DPS1 (Donlon 2025) pulsar catalogue; a full BBN network; a thermal `e+-` history; any SPARC QX8 fit code that would
reproduce the record's `0.0563 / 0.0558` statistic; a Jeans-retention model for HUDs (the lane's frozen model is its
own); a 3D functional for N1 (the record has none). Each absence is stated where it bears on a number.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
