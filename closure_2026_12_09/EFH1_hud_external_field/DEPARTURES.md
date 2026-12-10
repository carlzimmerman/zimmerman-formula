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
