# RNP1 AMENDMENTS

CRITERIA.md (sha256 749585f8aa..., commit be562efc0b) is never edited. Each amendment is dated, says what had been seen,
and is committed alone.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## A1 (2026-11-30, before any graded number; no script of this lane had run): row 26's layout-term token list

CRITERIA section 2 counts the tokens `halo`, `profile`, `caustic`, `R_3`, `Mph`, `layout` in AZ2's `az2_flat_a0.py`
and AZR's `azr.py`. Reading the two scripts (a source-lane read, no number of this lane) showed that `profile` occurs
in both only in the statistical sense (the profile Delta chi^2 over the nuisance parameters: az2 lines 3, 9, 10, 74,
101, 116, 147, 154, 156; azr lines 134, 157, 162, 170, 171, 182, 238), never as a halo profile. The token `profile`
is replaced by `profile_E` (XJ1's layout function), and one test is added: the scripts' imports and any `exec(` must
name only the standard library, numpy and scipy (no other lane's file). The count and the import list are printed.
Nothing else changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
