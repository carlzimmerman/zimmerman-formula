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

## D2 (2026-12-04): a reported 40-digit spot check added after the float64 check was read

- **What:** `h2n3_check.py` passed R2 (lambda_w >= 1 - max(1e-9, 10 delta_w)), but its float64 rounding scale delta_w is
  large (up to 5.9e-3 on B4 and 2.2 on B5 alt), so R2 is weak: the float lambda_w values below 1 (e.g. 0.99998, B4;
  0.99765, B5 alt nd 64) are rounding. `h2n3_mp_spot.py` (added after reading that output) recomputes lambda_w - 1 and
  lambda_2 at nd 16, l = 1, all four background x footing cases, in mpmath at 40 digits with A^-1 - L^-1 formed
  directly. Reported, not graded. It imports this lane's own `h2n3_check.py` for the profiles, so it was run with
  `python3 -B` (not `-I`, which would drop the script's folder from the import path).
- **Numbers seen before:** the whole `h2n3_check.out` (every case, R1-R5, twins).
- **Effect:** none on any line; it shows what R2 alone cannot (lambda_w - 1 > 0 to 40 digits on those four cases).

## D3 (2026-12-04): a reported check of H2N1's P9 "10 mu_K" cut near the B4 edge

- **What:** while reviewing what the P9 word rests on (Q7), `h2n3_p9_jeans_edge.py` evaluates the closed-form root at
  P9 on H2N2's copy of B4 at R = 1e4 to 3e4 L* (the background is solved to 4.6e4 / 4.4e4 L*), and compares the Jeans
  wavenumber with H2N1's frozen G5 cut |xi| >= 10 mu_K. Reported, not graded (not in this lane's criteria).
- **Numbers seen before:** all of `h2n3_check.out` and `h2n3_mp_spot.out`.
- **Effect:** none on any line; it is finding S4 in REVIEW.md.
