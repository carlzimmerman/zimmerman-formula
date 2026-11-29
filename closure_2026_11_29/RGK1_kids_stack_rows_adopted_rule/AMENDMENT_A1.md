# RGK1 AMENDMENT A1 (2026-11-29, POST HOC): row 13's neighbour kernel failed KA-N; a refined re-grade, kept apart

Committed alone. It changes no line of FROZEN_CRITERIA.md (9d568f2392). Everything graded under this amendment is POST HOC
and is reported beside the frozen reading, never in its place. Kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## What happened, and what I had seen when writing this

- The frozen run of row 13 (`rgk1_one1.py`, kernel tables 240 x 321 per node) printed, for the canonical footing: KA-O2
  PASS (XJ1's Ec3 reproduced to 4e-16), KA-O1 PASS (ONE1's stored primary to 0.0003 in R_s and 0.007 in z), and then
  **KA-N FAIL: 62 of 300 configurations outside the frozen line (1e-3 |direct| + 1e-4 max|direct|), largest deviation
  6.0e-3 of max.** KA-N was computed inside the same run as the graded configuration, so **the canonical graded numbers of
  layout A (gate status and z values) existed and I read them before writing this amendment.** The criteria allowed
  node refinement only before any graded number existed; that window is closed for row 13.
- A model-only diagnostic (no data; scratchpad) shows the error is the table resolution, not the node interpolation: at
  exact nodes the 240 x 321 tables miss a direct evaluation by up to about 5 % on a few small-separation configurations,
  ONE1's own 480 x 641 resolution by up to about 0.8 %, and a 960 x 1281 table converges onto the direct value.
- For row 12 (KO2's chain), KA-N passed at KO2's line after the node range was widened to cover KA-N's masses (7.75 to
  12.5 in log M), before any neighbour sum or fit of layout A existed (`logs/ko2B_A_c_kernels_try1_KAN_fail.log`, `try2`).
  That is the refinement the criteria allowed and needs no amendment; it is recorded here for completeness.

## The frozen reading of row 13 stands as computed

By section 6 of the criteria a failing KA-N makes row 13's label **NO VERDICT** on the canonical footing. The frozen run is
stopped after the canonical footing's R_3 brackets (compute budget); alt was not reached in the frozen run, so the frozen
reading on alt is NOT COMPLETED. Both are reported first in RESULT.md.

## The post hoc re-grade (A1)

- Kernel tables at ONE1's own resolution, 480 x 641 (`rgk1_one1.py --a1`, outputs `rgk1_one1_A1.*`); nodes, layout,
  chain, gate, label rule and known answers KA-O1, KA-O2, KA-L1, KA-L2 unchanged; layout A_c only, both footings.
- KA-N is reported at the frozen line and at KO2's KA-2b line (0.01 |direct| + 0.003 max|direct|), the tolerance this lane
  froze for the other chain. **The A1 label is printed if KA-N passes KO2's line**; whether it also passes the frozen line
  is stated beside it. Reason: the neighbour term moves the model R_s by about 0.1 to 0.15 in ONE1, so a kernel error of
  1 % moves R_s by about 0.001 to 0.002, against a jackknife error of 0.13.
- Brackets under A1: KO1R and k = 1 from the A1 run; the R_3 brackets (M_b -/+0.2 dex) are taken from the frozen run where
  it computed them (canonical, coarse kernel) and marked so; on alt they are not run.
- What I expect, written now: the A1 canonical status equals the frozen run's, and every z moves by under 0.05.

Kappa = 1/2 and 5.41 FITTED. Rule 6 is a rule, not a solution of the action. Adopts nothing, relabels nothing.
