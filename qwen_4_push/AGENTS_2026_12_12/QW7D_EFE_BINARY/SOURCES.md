# SOURCES — QW7D_EFE_BINARY

Every record file read for this lane, with the commit that last touched it (`git log -1 --format=%h`)
and what it was read for. All reads were read-only; no record file was edited.

## House rules and lane dispatch

| file | commit | read for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | house style, commit discipline, deliverables, doors closed |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | this wave's rules and the 2026-12-12 termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | HEAD at dispatch | lane dispatch text: "QW7D_EFE_BINARY — wide binary in the record's full field: G2 as EXACT-NULL / EXACT-BOOST" |

## The two reference predictions

| file | commit | read for |
|---|---|---|
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` | `95303af61c` | the sealed null: the `gamma_r - 1` table at 1-30 kAU (4.998e-08 … 4.450e-05 canonical, 4.501e-08 … 4.013e-05 alt), the 2.5 Msun margin 7.06e+03, near-zone +0.0449 Msun/pc^3 |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/cq2.py` | `95303af61c` | `chi_c6`, `routeF_radial` (copied, not imported) for the V6 control; CQ2's external-field convention `GPRI = 1.9e-10`, `x_e = GPRI/a0` |
| `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/cq2.json` | `95303af61c` | cross-check of the sealed table and the switch-state rows |
| `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` | `e2ea58155d` | the G2 row: "gamma_v - 1 = 8.1e-6 at 20 kAU: Newtonian on both footings", FAILS/FAILS, and §3's three G2 facts |
| `closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md` | `c80879dc2c` | PRX1 §2 (the D15 label map, anchors 1.1614 / 1.1917), §3 (G2's own line is Arm A's band) |
| `astra_63_push/CLOSURE.md` | HEAD | the band's verbatim reading: S4 and EXT in [1.1614,1.1814] canonical, [1.1917,1.2267] alt |
| `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` | `2a18b570e8` | `GEXT_PHYS = 1.9*A0_CAN`; `gamma_v = deep-regime velocity-boost asymptote`; the explicit note that the point-field isotropic asymptote is **not** the full nonlinear AQUAL-EFE solve, "which is OWED" |
| `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py` | `cfadb658c0` | the record's full-solve engine: the linearized operator `mu0[laplacian + L0 (e.d)^2]`, `B_par = nu(y_extN)`, `B_perp = nu(y_extN)/sqrt(1+L0)`, `L0 = dln mu/dln x`, and the band's provenance (Amendment 10) |

## The record's exact-field convention (what "full field" means here)

| file | commit | read for |
|---|---|---|
| `closure_2026_11_06/QX4_udg/aqual.py` | `beabff85b5` | the record's exact-field solver: `div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho`, `mu(x) = x/(1+x)`, units G = 4.30091e-6, `a0_kpc` |
| `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` | `3ba7c78ce6` | that the same solver is the record's exact-field convention (imports `aqual` read-only; `FOOT` footings; the Accelerate FP-flag warning suppression) |
| `closure_2026_11_06/QX4_udg/iter2_efe.py` | `beabff85b5` | the record's own 1D EFE estimator `g = nu((g_N+g_e)/a0)(g_N+g_e) - nu(g_e/a0) g_e` (used as a cross-check only) |
| `closure_2026_11_06/QX10_window_hardening/README.md` | HEAD | read for the QX10 engine's status (a cosmology window lane, KILLED; it carries no exact-field solver — the exact field is QX4/QX8) |

## The phantom background

| file | commit | read for |
|---|---|---|
| `rebuild_2026_10_22/X3_switched_stiffness/x3_switched_stiffness_results.json` | `31febd3b70` | `galactic.at_sun` = 0.044745394676 (canonical) / 0.051362460557 (alt) Msun/pc^3 — the phantom's near-Sun density; the D2 rows' `x_e`, `Lstar_pc`, margins |
| `qwen_4_push/AGENTS_2026_12_12/QW6_PHANTOM_HEALTH/REPORT.md` | HEAD | the record's phantom/`c_s^2` findings (`DRV1.Scalar`, `A = (8+12eps)/eps`, `B = 4(2-alpha)/alpha`) — read to confirm the phantom background carries no constraint used here |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G3_PHANTOM_BRAID/REPORT.md` | HEAD | read for the same reason; its `c_T = c` and six static zeros are not used |

## Constants

`a0` canonical 9.360324825027975e-11 and alt 1.1312035414413022e-10 m s^-2 are the two footings named
in this lane's dispatch; `G = 6.674e-11`, `Msun = 1.98892e30`, `AU = 1.495978707e11`,
`PC = 3.0857e16` are the values used by `cq2.py` / `aqual.py`. kappa = 1/2, the share 5.41 and L* are
FITTED and enter this lane only as the record's constants.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
