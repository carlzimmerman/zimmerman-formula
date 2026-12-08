# RGT1 departures (stated after the numbers they concern; none changes a frozen word)

- **D1 (G10a).** The frozen rule compares a worst-point S' bound (3 n u/(1+u) at the most-screened SPARC point) with
  the rms margin. It reads NOT GRADED FOR THIS COMPLETION, and that word stands. Beside it, the pointwise worst case
  (each point's extra field times S(1 +/- 3 n u/(1+u))) gives rms 0.05628 / 0.05584, which HOLDS. The parent G10
  FAILS via G10c either way.
- **D2 (control C_S' l = 0).** The first run read 1.3e-3 (20,001 points) and then 1.8e-3 (80,001 points) against the
  1e-3 line (`rgt1_local_run1.out`). The cause was the check's own finite differences of the linearly interpolated W_Q
  table. A cubic spline of the same table is now used on the finite-difference side only, and the check reads 7.9e-6.
  The graded formula (analytic dW_Q) is unchanged. G1, G3, G6 and G16 numbers are identical across the runs.
- **D3 (KR).** The first carrier and MUTATE bins runs failed TSS1's KR memory line (3.79 / 3.82 GB vs 3.5;
  local run logs, git-ignored). The S' term was chunked and both runs repeated (2.70 / 2.72 GB, every check
  passes). Those repeats are the runs of record.
- **D4.** `rgt1_tss1.py` got two edits while the first batch was running: argv defaulting, so that `rgt1_local.py`
  can import it, and the chunking of D3. Neither changes a number.
- **D5 (G12).** G12's LEVEL margin was not re-run in this lane. The row is carried with the field-change bound printed.
