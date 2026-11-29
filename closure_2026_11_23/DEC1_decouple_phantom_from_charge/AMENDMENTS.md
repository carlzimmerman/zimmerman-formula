# DEC1 AMENDMENTS (FROZEN_CRITERIA.md is never edited; sha256 in FROZEN_SHA256.txt)

## A0 (code fix, no criterion changed; before any number of dec1_numbers.py)

The first run of dec1_derive.py printed a non-zero KA residual, -S + sqrt(4 S^2 + 4 S + 1)/2 - 1/2, because sympy did
not take the square root of the perfect square (2S + 1)^2. The script now factors the radicand first. Residual 0. No
criterion, line or word changed.

## A1 (POST HOC, written after dec1_numbers.out was read)

KA3 as frozen compared the conformal branch's KiDS max-abs range over all eight S1 cells (z 0 and 0.3, k 2 and 3) with
NDT1 RESULT's range 1.40-1.49 / 1.44-1.53. That range in NDT1's RESULT is for the z 0.3 cells only. Over all cells this
lane gives 1.320-1.485 / 1.361-1.526, so KA3 FAILS as frozen and the conformal branch's R-KiDS is **NO VERDICT as
frozen** (criteria section 6).

Post hoc reading: compared cell by cell with NDT1's `ndt1_numbers.out` (lines 425-460, S1 T0), all eight cells agree to
the printed 3 decimals in max abs shift and exactly in the count of points over the line (41, 44, 44, 47 canonical; 43,
45, 45, 48 alt). Under this reading KA3 passes and the conformal branch's R-KiDS is FAIL in every cell. This is labelled
POST HOC wherever it is used. No other word depends on KA3.
