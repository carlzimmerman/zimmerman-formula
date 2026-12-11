# RAW2 A1 criteria: the pre-registered per-object DR4 wide-binary analysis, run exactly as frozen, with KMS1 beside

Frozen 2026-12-11, committed alone before any script of A1 runs. Opened on the coordinating session's brief (Carl's
decision 2026-12-11: keep pushing, data decide). Information only: adopts nothing, changes no gate word. The DR4
pre-registration is FROZEN and is not edited. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No network.

## 1. What the pre-registration requires (step 1 of the brief)

`prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` (sha256 20677265fdac...) scores ONE wide-binary analysis (section 1;
section 2 is the Cassini s^TX template and uses no Gaia per-object data):
- **Per-object products:** per star, the DR4 `gaia_source` astrometry and photometry of the registered extract (the
  12 chunks under `real_research/data/widebinaries/dr4_extract/`), DR4 NSS table membership (cut 12, `nss_ids/`),
  the third-star cones (cut 13, `dp3_q1/`), A_V from SFD98 (`AV_sfd98.npz`), parallax-pm correlations (stage-G cache).
- **Per-object steps:** the frozen cut list (section 1.2, rows 1-13 with amendments) applied per pair by the frozen
  builder, giving per pair (sep_kAU, v_perp, M1, M2, d); then the frozen estimator (section 1.3: per-pair vtilde,
  8-bin medians, kappa anchor, profile chi2 for gamma_inf) in `wide_binary_pipeline.py` (sha256 7c884e0e...); then the
  frozen decision rows in `dr4_outcome_map.py` (sha256 f5df0243...) with sigma_sys(b) from `sigma_sys_dr4.json`
  (fcf81c89...) and the R statistic file (6235027...).
- That chain ran on release day (2026-12-02): catalogue `wide_binaries_dr4.csv` (sha256 43badf73ec687097..., 7,416
  pairs), label UNDECIDED on both footings.

## 2. Inputs on disk (step 2)

Every input in section 1 is present on disk (checked by listing before this file). Nothing is missing; no fetch.

## 3. Run (step 3)

- **A1-K0, hashes:** sha256 of the pre-registration, the pipeline, the outcome map, the catalogue, sigma_sys and R
  files equal the values above; else stop.
- **A1-P, per-object re-derivation from raw rows:** for every catalogue pair, look up both stars in the release-day
  raw extract R0 (`stage_A_nss0.npz`, sha256 2bc0ea72...) and recompute sep_kAU, v_perp_kms, M1, M2, d_pc with the
  frozen builder formulas (`build_catalog.py` `frozen_cuts`, imported read-only, bytecode off). Line: every column
  equal to the catalogue to 1e-9 relative (REPRODUCED), else list the mismatches (NOT REPRODUCED).
- **A1-F, the frozen fit:** `python3 -B prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog
  wide_binaries_dr4.csv` (default seed and n-data, as on release day), output to A1's own folder. Line: the fit lines
  equal release day's `pipeline_dr4.log` fit lines (gamma-hat 1.1375 / 1.1575, sigma_fit 0.0475 / 0.0487).
- **A1-O, the frozen decision:** `dr4_outcome_map.py` on A1-F's log with the release-day sigma_sys and R files.
  **Its own label per footing is A1's verdict word.** Expected (release day): UNDECIDED / UNDECIDED.
- The frozen builder's full rebuild (chance KDE over 30 shifted skies) is NOT re-run: its caches sit in the shared
  extract folder and a forced rebuild would overwrite release-day files. A1-P checks the per-object numbers instead;
  the builder's byte-identity was certified on release day (DR4SF1, E2 BUILDER FILE IDENTICAL).
- Peak RSS logged; stop if any process passes 6 GB.

## 4. KMS1 beside (information only, never a word)

KMS1's motion screen: per pair gamma - 1 = (gamma_law - 1) / (1 + (v / v*)^2), v = speed relative to the Galaxy's
non-rotating frame, v* from KMS1's readings TH / TC (v* <= 1e-5 km/s) and TD (v* = 0.08 / 0.38 / 0.76 km/s at
2 / 10 / 20 kAU for 1.5 Msun canonical, scaling r M^-1/4; alt from `kms1.json`). Per pair v from the catalogue stars'
raw pm, d and the pair-mean RV where present; with no RV, v_min = the part of (v_tan + v_sun) perpendicular to the
line of sight (a lower bound). Solar velocity in the non-rotating frame (11.1, 245.6, 7.8) km/s (EXTERNAL, stated).
Printed: distribution of v and of the screen S per pair, the largest S, and KMS1's predicted pooled gamma
(gamma_law anchor 1.1614 / 1.1917 times mean S) with its distance from A1-O's gamma-hat in sigma_b.

## 5. Words

A1 verdict per footing = A1-O's label, valid only if A1-K0 passes and A1-F reproduces. If A1-P or A1-F does not
reproduce, the word is NOT REPRODUCED with the differences listed. G2 and G15 unchanged whatever A1 reads (a rerun of
the registered DR4 chain is not D15).
