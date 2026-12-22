# CFF1 departures (2026-12-21)

1. **Second layout added after the first pass** (`ADDENDUM_A1.md`, committed before any of its runs). It could only make a pass easier. Its
   letter word is OPENS and it is reported with every reason it does not hold.
2. **X-COP model.** The frozen evaluator used one logarithm for X-COP's mean. That missed the real grader by 1.8 in score for the zigzag
   solution, so KA2 failed on the first pass. X-COP is now modelled cluster by cluster (misses 0.0003 and 0.0017 dex). The word did not move.
3. **X-COP line.** The frozen table carried the mean (|mean| <= 0.05) and left out the scatter (rms <= 0.10). Both readings are given.
4. **Layout 2 sweeps are from the fast evaluator only.** The real graders moved the two main layout 2 solutions by +0.03 and +0.11, always
   upward. All four sweeps are already over the line.
5. **eFEDS baryon mass.** The first table recorded x at the end of the grader's gas scan (14.02, 13.35) instead of the central gas (13.30,
   12.62). Corrected before the first solve; no solved number used the wrong value.
6. No Lean certificate: this is a numerical search, with no statement to prove.
