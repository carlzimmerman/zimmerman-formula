# H2N3 departures (append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-04): h2n3_algebra.py part A, a script bug fixed after its first output was read

- **What:** the first run of `h2n3_algebra.py` declared the frequency symbol w without `real=True`, so sympy kept
  `conjugate(w)` inside the Hermitian plane-wave matrix and the substitution w -> sqrt(w2) gave a determinant with roots
  +pred and -pred. Part A printed "ok: False" on all 4 trials. The fix: w real, the determinant read as a polynomial in
  w, its odd coefficients checked to vanish (a new reported field `det_even_in_w`), then the even part solved for w2.
- **Numbers seen before the fix:** part A's roots (each +pred and -pred, pred equal to H2N2's formula), and parts B-D
  (all PASS, twin bites 6 of 6), which the fix does not touch.
- **Effect:** none on the criteria; part A then reads 4 of 4 (one root, equal to the formula, determinant even in w).
