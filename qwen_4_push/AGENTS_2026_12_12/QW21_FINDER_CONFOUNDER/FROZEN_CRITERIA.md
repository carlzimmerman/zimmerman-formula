# QW21_FINDER_CONFOUNDER — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after the
commit; changes go in DEPARTURES.md.

## Why

QW20_GAS_ML_DECIDER (1274f190d4) returned SECOND-ARGUMENT-LEAD: at fixed stellar mass, quiescent-rich
groups (F4) have larger velocity dispersions than form B predicts, and neither hot gas nor an old-population
M/L factor below 10x removes it. Its named confounder is the DESI group finder. The finder is halo-based,
so its membership windows scale with an assigned halo mass that may depend on colour. This lane removes
the finder from the measurement and also tests the effect at fixed assigned halo mass. It adopts nothing
and changes no gate word.

## Inputs (frozen)

- The DESI DR1 BGS groups catalogue, sha256 fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b,
  verified first.
- QW18's group list and centres (qw18.py at 71dbdeb102, definitions only, read-only): the 13,226 groups,
  their sky centre (ra, dec), z_grp and HEALPix pixel.
- Footings: canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, never pooled.

## Part A — finder-independent measurement (graded)

- **Tracers**: every catalogue row with Z_ASSIGNED_FLAG == 0, whatever its IGRP.
- **Aperture**: projected radius 500 kpc (physical, at the group's centre redshift) about QW18's sky centre.
- **Window**: |v| < 1000 km/s, with v = c (z - z_c) / (1 + z_c).
  - z_c starts at QW18's z_grp and is re-centred three times to the median z of the tracers in the
    window.
  - Then three passes of 3 sigma_gap clipping.
  - Keep the group if N_ap >= 5 survive.
- **sigma_fw** = gapper of the survivors. Keep 50 <= sigma_fw <= 1500 km/s.
- **Mass**: M_ap = sum of WEIGHT x 10^LOGMSTAR over the survivors.
- **Quiescent fraction**: F4_ap = the WEIGHT-weighted QUIESCENT fraction of the survivors.
- **Radius**: R_ap,rms = projected rms radius of the survivors.
- **Mock bias**: 50 mocks per group (seed 21). Each draws N0 (window count before clipping) from a
  Gaussian of SD sigma_fw truncated at |v| < 1000 km/s, then runs the same clipping. Mocks below 5
  members are skipped; a group with more than 10 skipped mocks is dropped.
  bias_fw = mean log10 sigma_mock - log10 sigma_fw.
- **Regime cut**: G M_ap / R_ap,rms^2 < 0.5 a0.
- **Residual**: r_fw = log10 sigma_fw - log10 sigma_law(M_ap) - bias_fw, with
  sigma_law^4 = (4/81) G M_ap a0.
- **Fit** (all kept groups): OLS
  r_fw ~ 1 + log M_ap + (log M_ap)^2 + N_ap + log10 N_ap + F4z_ap.
  F4z_ap is F4_ap standardised over the kept groups. The graded number is the F4z_ap coefficient s_A.
  Its SE is a HEALPix-pixel (QW18's pixel) delete-one jackknife; z_A = s_A / SE.
- **Words (per footing)**:
  - **NO-DATA**: fewer than 2,000 kept groups.
  - **FINDER-CONFOUND**: z_A < 2. The effect is gone without the finder.
  - **SURVIVES-WINDOW**: z_A >= 5 and s_A > 0.
  - **WEAKENED**: otherwise.

## Part B — at fixed assigned halo mass (graded; M_HALO used only as a control covariate)

- Take QW19's residual r_c and feature F4z (QW19's half-A standardisation), with QW19's nuisance set.
  Add log10 M_HALO and its square as controls. M_HALO is the group's value, i.e. the maximum M_HALO
  over its rows.
- OLS on all QW19 groups: r_c ~ 1 + F1 + F1^2 + F2 + F3 + F13 + log M_HALO + (log M_HALO)^2 + F4z.
  s_B = the F4z coefficient; SE by pixel jackknife; z_B = s_B / SE.
- **Words**:
  - **HALO-CONTROL-SURVIVES**: z_B >= 5 and s_B > 0.
  - **HALO-CONTROL-ABSORBS**: |z_B| < 2.
  - **HALO-CONTROL-PARTIAL**: otherwise.
- Interpretation, fixed now: an absorption here does not by itself prove a confound. The finder's halo
  mass may carry the same physical information. Part A is the primary test.

## Lane word (per footing)

- **CONFOUNDER-CLEARED**: SURVIVES-WINDOW and HALO-CONTROL-SURVIVES.
- **CONFOUNDER-FOUND**: FINDER-CONFOUND.
- **OPEN**: anything else, with both part words printed.

## Controls (failure -> NO VERDICT)

- **K1**: permute F4z_ap among Part A's kept groups 200 times (seed 21). z_A >= 5 must occur 0/200 times,
  and z_A >= 3 at most 10/200 times.
- **K2** (twin outputs): add 0.05 dex x F4z_ap to r_fw. Part A must return SURVIVES-WINDOW on both
  footings.
- **T1**: a results file whose Part A word disagrees with its numbers must make the checker exit
  non-zero.
- **K3, printed**: the median of sigma_fw / sigma_finder, and the overlap fraction between aperture
  tracers and finder members.

## Expectation stated before running

The fixed window admits some interlopers; clipping removes most. Expected: Part A WEAKENED or
SURVIVES-WINDOW; Part B HALO-CONTROL-PARTIAL.

## Scope

CPU only, nice -n 17. Outputs: qw21.py, qw21_check.py, qw21_results.json/.out, twin
qw21_k2_twin.json/.out, REPORT.md, DEPARTURES.md.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
