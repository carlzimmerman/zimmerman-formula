# QW31_FORMSHAPE — DEPARTURES

- **D1.** The deciles design built from the nine half-A decile cut points of s_q contains one
  degenerate indicator: I(s_q > q_9) is constant on the half-A rows (more than 10% of the
  groups have s_q = 1, so the 90th-percentile cut equals the sample maximum and the column is
  all-False; its z-standardisation is 0/0 = NaN and the first run died on the SVD).
  Constant columns are dropped from the design (the deciles shape therefore has 8 columns, not
  9). No other change.
- **D2.** The diagnostic print lines (DIAG / mEA / deciles design) were added after the first
  crash; no number or word in the criteria changes.
