# UDS1 FROZEN CRITERIA: score the public ALMA cube of UDS16442 (U4-16442), CO(3-2), with the AC1 harness

kappa = 1/2 FITTED; footings never pooled; cold dark energy, never a particle; one disc excludes no model; not theory closed.

## 0. What this is, said first
- **No deposited prediction exists for this galaxy.** PAPER66 (10.5281/zenodo.23958256) seals U4_28473, U4_27928 and
  GS4_24110 only. UDS16442 appears as a dated test (`predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md` section 8) and in
  the undeposited conditional screen `forecasts/condor_2026_11_04/` (F-DESI minus matched MOND at 3 kpc: 1.5 km/s;
  baryons-only 381.6 km/s). Nothing here can confirm or exclude a0(z): the galaxy tests its own mass budget.
- **Timing.** Written on 2026-11-25 while the stream of the spw27 cube ran (owner approval `OWNER_APPROVAL_2026-11-25_STREAM.md`).
  The cutout is written by `ac1_stream_cutout.py`, which prints only the source sha256 and the box. No pixel is read by any
  script or person before this file's sha256 is recorded in `SEAL.md`.

## 1. Data
- MOUS uid://A001/X3788/Xbfca, programme 2024.1.00100.L, public 2026-11-25T00:26:44 UTC (checked by TAP: Public).
- `member.uid___A001_X3788_Xbfca.UDS16442_sci.spw27.cube.I.pbcor.fits`, 35,458,591,680 bytes (HEAD and datalink agree).
  CO(3-2) at z 2.217 lies at 107.49 GHz, inside spw27 (107.0-107.96 GHz). Cutout half-width 4.5" about the phase centre
  RA 34.336700000006104, Dec -5.221070000003198.
- Provenance passes only if source_bytes equals 35,458,591,680 and the box is not clipped.

## 2. Inputs (the only changes from the AC1 harness, frozen 57d3ac6b64 with addenda G1 and G2)
From Tadaki et al. 2023 (arXiv:2309.02703v2) Table 1, row U4-16442, and the condor inputs (KMOS3D):
| constant | AC1 (U4_28473) | UDS1 (U4-16442) | source |
|---|---|---|---|
| RA, Dec | PAPER66 phase centre | 34.3367000, -5.2210700 (phase centre) | ALMA ObsCore |
| z | 2.523 | 2.217 (+-0.003) | Tadaki z_CO |
| CO(3-2) flux | 0.79 +- 0.08 | 0.70 +- 0.08 Jy km/s | Tadaki S dv_CO |
| q (inclination branch "Tadaki") | 0.55 | 0.50 | Tadaki q4.4 |
| gas Re | 1.56 | 1.33 kpc | Tadaki Re,CO |
| stellar shape S1 | Re 1.37 kpc | Re 0.85 kpc | Tadaki Re,4.4 |
| stellar shape S2 | 0.383" | 0.508" | KMOS3D optical (condor inputs.json) |
| log M* | 11.31, 11.35 | 11.22 | KMOS3D (condor inputs.json) |
Everything else (G1-3D, windows, three-start gate, bounds, MOCK error fraction, alpha_CO range [0.5, 6], kernels, footings,
the +1000 km/s MUTATE) is the AC1 code unchanged, applied by `uds1_score.py` through exact one-time string replacements
that the wrapper asserts.

## 3. Verdict rules (AC1's, restated)
1. **Detection.** G1-3D decides: S/N >= 5 and line z within 0.004 of 2.217. Otherwise: NOT DETECTED, an upper limit, no
   kinematics.
2. **MUTATE** (+1000 km/s) must fail G1-3D (bites). If it does not, the detection is NOT DIAGNOSTIC.
3. **Flux check** (information): measured / 0.70 within 30 %.
4. **Kinematics.** A branch is scored only if the AC1 fit is valid (all three starts agree in both pressure branches,
   no parameter at a bound, relative errors <= 25 %, q not clamped). Otherwise: FIT NOT CONSTRAINED, not scored.
5. **Score** (only valid branches): alpha_CO required at 3 kpc for n=1 flat, F-DESI, R-H, Newton, route N; class
   CONSISTENT / IN TENSION / FLOOR as AC1 defines. Inclination and pressure branches are never pooled.
6. **Distinctiveness, declared now:** whatever the classes, the result is NOT DISTINCTIVE between F-DESI and constant-a0
   MOND (1.5 km/s at 3 kpc against a mass uncertainty of +-0.2 dex). It can only say whether the measured speed and the
   catalogue masses are mutually consistent under each law, including Newton.

## 4. Reporting
Every outcome is reported, including NOT DETECTED and FIT NOT CONSTRAINED. The cutout stays outside the repo and is
deleted after scoring unless the owner says otherwise. Nothing is committed, deposited or sent without the owner's go.
