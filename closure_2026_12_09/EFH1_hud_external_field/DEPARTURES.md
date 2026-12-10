# EFH1 DEPARTURES

**D1 (code bug found at the first run, before any step-0 number was printed).** The first run's K0(i) also required
each recomputed row to match the table to 0.001; the frozen text gates only the two medians. The per-row recompute
differs by up to 0.010 dex because raw10_table.csv rounds q to 3 decimals and W50 to 0.1 km/s, which moves the
near-face-on rows. The per-row check is now reported, not gated. Delta_law is the table's own value throughout, as
frozen. The same first run crashed on `np.trapezoid` (not in this numpy) before printing any per-row number; it now
uses `np.trapz`. Both fixes were committed before the second run.

**D2 (written with the step-2 code, before its first run).** A1 gives HUD distances as RAW10's D x 70 / 73. RHC1 rows
with no RAW10 row (AGC 114905, AGC 122966) use RHC1's own D_Mpc unscaled (78.7 and 90.0 Mpc); a 4 % distance change
moves a field at 80 Mpc by far less than the factors in play. FRIDA has no positions on disk, so it is NOT GRADED in
step 2 (A1 allowed this).

**D3 (found by the K-S control, AFTER the first step-2 numbers were seen; said openly).** The first step-2 run built the
estimator in `catalog_mode = "full"` (run_pipeline.py's default argument). The stored SPARC vectors
(`gext_vectors.csv`) were written by the gated primary run, `run_pipeline.py ks115 --write` (Chae's text-faithful
Ks <= 11.5 cut; validation/gate_report.md), so K-S failed (max 0.13 dex, median -0.016 dex). The frozen K-S requires
reproducing that file, so the graded run now uses `ks115`. The first run is kept as `efh1_grade_fullmode.out / .json`
and its words are reported beside. Its words were NO in all four cells, so this change cannot have been chosen to
move a word toward the brief's hoped-for direction; it is reported either way.

**D4 (K-S tolerance; found at the ks115 run).** gext_vectors.csv prints log e to 5 decimals, so the closest any
re-computation can match it is half a unit in the last place, 5e-6 dex. The frozen 1e-6 cannot be met from that file.
The ks115 run matches all 175 galaxies to 5.0e-6 (that rounding), and the tolerance is now 5.01e-6. No number moved.
