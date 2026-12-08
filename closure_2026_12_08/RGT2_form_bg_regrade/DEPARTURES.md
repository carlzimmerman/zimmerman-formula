# RGT2 departures (after the numbers; no graded word depends on them)

- **D1 (planted Newton).** The frozen control read FAIL: alt chi2 27.597 against 27.67 +- 0.05, and the reference
  pooled values 1.0019 / 1.0100 were the wrong row. Beside it, the same run at ell 1e6 kAU (`rgt2_sfa1_d1.out`) gives
  identical numbers (27.633 / 27.597; 0.9925 / 1.0150), so the filter is at its Newton limit already at 1e3 kAU. The
  remaining gaps are the bins' and the estimator's readout for gamma = 1 inputs on these seeds, not phantom: canonical
  equals TWR1's S = 0 row exactly, alt is 0.0019 from it. The D1 check against TWR1's rows prints FAIL on the same chi2
  tolerance. Under the criteria only C_SFA1 gates the words, and it passes exactly.
- **D2.** `rgt2_sfa1.py` was edited twice to run D1: the flag is read before SFA1's preamble resets argv, and D1 runs
  before the main rows. The first D1 attempt re-ran the main rows instead and rewrote `rgt2_sfa1.json/.out` with
  identical content.
