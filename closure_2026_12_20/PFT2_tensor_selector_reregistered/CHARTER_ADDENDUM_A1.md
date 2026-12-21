# PFT2 — CHARTER ADDENDUM A1 (committed alone, before the graded run)

## Smoke test that prompted this (C1 control only, as the charter allows; disclosed)

`run_eta("1.25")` with the script as first written, PFT1's own candidate, nothing at the graded η computed:

- C1 reproduces PFT1: O3 worst c_T − 1 = 2.582e-35, O4 max graded fraction 7.547e-14; every point cleanly separated
  (tensor weights 1.0, others ≤ 6e-27); per-cluster powers equal PFT1's `radiation()` to 1.9e-301.
- But the C2 identification count read 1 tensor, not 2, at background (a) θ ∈ {π/4, π/2} (O3) and at (a)
  θ ∈ {π/4, π/2, 3π/4} (O4), both footings. There the two tensor polarisations have different speeds (e.g.
  c_T − 1 = 4.6e-43 and 6.1e-43, as PFT1's own O3 output lists). PFT1's clustering merges roots within relative 1e-30
  into one cluster and builds the null space at the first root only. The second polarisation's singular value there is
  ~1e-43, above the 1e-100 null threshold, so the cluster yields one null vector.

C2 as frozen would therefore fail on PFT1's machinery, not on the physics. This is fixed before any graded number.

## Amendments

1. **Multiplicity.** A cluster's multiplicity is its number of roots (len of the cluster). Every mode found in a
   cluster carries the cluster's classification: all null vectors in one cluster must have the same S_pol class (else
   the point is not cleanly separated). The tensor count in C2 is the summed multiplicity of tensor clusters; it must
   be exactly 2.
2. **Every cluster must yield at least one null vector.** A cluster with none makes the point NOT EVALUABLE (PFT1's
   `radiation` drops such clusters silently; PFT2 does not).
3. **O3** takes c_T − 1 = ω/r − 1 for every root r of every tensor cluster (so both split polarisations are graded),
   and C2's 1e-15 condition applies to every such root.
4. **O4 power is PFT1's per-cluster power, unchanged.** In a merged tensor cluster it counts one polarisation's power,
   so the tensor power can be under-counted by up to half and the non-tensor/tensor fraction over-stated by up to 2×.
   That errs toward failing O4. It is kept so that C1 reproduces PFT1, and disclosed in the result.

Nothing else changes: thresholds, grid, words and mutations stand as frozen.
