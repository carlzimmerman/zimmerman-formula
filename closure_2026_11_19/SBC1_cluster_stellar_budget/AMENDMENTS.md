# SBC1 amendments

## A1 (2026-11-19, after the data-only extraction `sbc1_stars.py`, before any model-vs-data number): record-grader f* grid
The extraction gives the KiDS-stack (X7, 326 clusters) median A22c f* = 0.323 (light tercile 0.577; ICL 0.40 bracket 0.423, light
tercile 0.755) and the IMF x 1.78 bracket reaches 0.57. The frozen grid stops at 0.45, so these brackets would be EXTRAPOLATED.
Two jobs are added, **f* = 0.60 and 0.80**, so every bracket value up to 0.80 is interpolated. Values above 0.80 stay flagged
EXTRAPOLATED (nearest job). A job at **f* = 0.0615** is added as a second known answer (CAG3's cached BASE_0.0615).
No word, line or statistic changes.

## A2 (same time, before any record-grader run): c_f table path
The record grader (`ZN1_zooms_to_z0/zn1_grade.py`, `run`) opens `CE1_converged_eta_grade/CE1_med_fs{fs}_cf_table.json`, which exists
only for f* 0.034 and 0.0615. The two files are identical (c_f 8.05 / 5.92 / 5.72 at 1e12 / 1e13 / 1e14). The driver therefore points
every job at the fs0.034 table (record files read only, nothing written there). KA4 (0.034) and the added 0.0615 job check that this
reproduces CAG3's cached jobs.

## A3 (same time): X-COP f* and IMF
- Measured X-COP f* (data only, no model): median 0.121 (primary: K18 direct for A2142, A2029, A85, A1795, A22c for the other 8);
  A22c alone 0.126; K18 relation 0.090; the record's X-COP files 0.0615. On the 4 clusters in both, K18's stars are 1.4-2.8 x the
  X-COP files' stars (A85 2.8). Stated, no rule change.
- The IMF of the X-COP `*_mstar.fits` files cannot be read from the files (no header keyword). Stated as unknown.
