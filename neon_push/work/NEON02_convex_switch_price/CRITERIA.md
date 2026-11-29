# NEON02 criteria: is the switch price a wall for every convex dust term? (frozen 2026-11-29, before any number)

Neon's idea (its first reply, path 1a): replace the dust term (mu_K^2 / 2K)(Q-1)^2 by any convex, shift-symmetric
K(h, chi), h = Q - 1, chi any switch or carrier. By the Legendre transform, the energy at fixed dust charge
N = dK/dh is H(N, chi) = sup_h [N h - K(h, chi)]. W1 needs chi to soften the curvature, so H rises at fixed N.
Neon concludes that CKC1's price wall (lemma U1, 5.65-128.6 / 10.62-241.5 times the infall budget) holds for the
whole class. This lane tests that claim. Written by Claude (Opus 5.5) on Neon's idea. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, side by
side, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Not blind.

## What I had seen when writing this

CKC1 RESULT.md and ckc1.json (its 16 cells: log M_b 9.4 / 10.45 / 10.7 / 10.9, k 2 / 3, z 0; R_k, C_law, v_f, c_in,
KE_max, delta_T2). Hand estimate, made before writing: the depth of the law's potential inside R_k with a Plummer core
is about 5-7 v_f^2, against KE_max of 2.5-6.2 v_f^2. No script of this lane has run.

## Part 1: the lemma for softening switches (a theorem)

Class: K(., chi) convex on h >= 0, with K(0) = 0 and K'(0) = 0 (no charge at zero offset).

- (1a) If K_after(h) <= K_before(h) for all h >= 0, then H_after(N) >= H_before(N) for every N >= 0 (Legendre order
  reversal). Pointwise curvature softening, K''_after <= K''_before, implies the premise.
- (1b) If K_before(h) >= k_b h^2 / 2 for all h >= 0, and K_after(h) <= k_a h^2 / 2 on [0, N / k_a], then
  H_after(N) - H_before(N) >= (N^2 / 2)(1/k_a - 1/k_b). With k = mu^2 / K this is U1's (K N / 2)(mu_a^-2 - mu_b^-2) per
  unit charge, now as a bound for the convex class.
- Checked three ways: a Lean file of the two elementary inequalities; sympy for the quadratic identity; and a numeric
  test on 10,000 random convex pairs satisfying the premises. Zero violations beyond 1e-9 relative gives **HOLDS**.

## Part 2: does W1 force a softening at all? The zero-point switch

Candidate member of Neon's class: K_after(h) = (mu^2 / 2K)(h - h_s)^2 for h > h_s, and 0 for h <= h_s. The stiffness is
unchanged; the switch moves the dust's zero point from Q = 1 to Q = 1 + h_s.

Checks (sympy and numeric):
- (i) Convex, K(0) = K'(0) = 0, and n = K' >= 0 (H5).
- (ii) Neon's premise "chi must soften the curvature" fails: K''_after = K''_before for h > h_s.
- (iii) W1's galaxy side: a static clock inside the standing region sits at h = h_ref + D(r), where
  D(r) = [Phi(R_k) - Phi(r)] / c^2 is the depth below the edge and h_ref >= 0. Its dust charge is 0 wherever
  h_ref + D(r) <= h_s. The minimal shift is h_s = D(0), the depth at the centre, with h_ref = 0.
- (iv) Cosmic side: unswitched dust keeps K_before, so H1-H7 are unchanged by construction. This is not re-graded.
- Price (exact): at fixed charge N, H_after(N) - H_before(N) = N h_s. Per unit charge the price is
  P_zp = h_s c^2 = Phi(R_k) - Phi(0).

Graded on CKC1's 16 cells, with CKC1's R_k and v_f, the law's field, and Plummer baryons of scale b = 0.3 r_M
(MSE1, OUT1, NEON01). Compare P_zp / v_f^2 with CKC1's KE_max / v_f^2, cell by cell.

- P_zp <= KE_max in at least 1 of 8 cells on a footing: **ZERO-POINT SWITCH PAYABLE**.
- P_zp > KE_max in all 8: **ZERO-POINT SWITCH SHORT**. Report the factor by which it undercuts U1's c_in.
- Brackets, reported and not graded: b = 0.1 r_M and b = 1.0 r_M.

## Part 3: what survives, the landing tolerance

An unconverted remainder (a fraction delta of the charge) after a zero-point switch is cold dust in the standing region,
not hot pressure. Its bound is therefore H8, extra mass on the exact field of at most 0.33 / 0.19 M_b, read as
delta C_law(R_k) <= f_H8. This is my reading of H8, as in CKC1's POST HOC A2. delta_H8 = f_H8 / C_law(R_k), against
CKC1's delta_T2.

- max delta_H8 <= 0.10 on a footing: **TOLERANCE SURVIVES THE CLASS**.
- otherwise: **TOLERANCE RELAXES**.

## Lane word

- Part 1 HOLDS and Part 2 PAYABLE on a footing: **SOFTENING PRICE IS A THEOREM; NOT A CLASS WALL**.
- Part 1 HOLDS and Part 2 SHORT: **SOFTENING PRICE IS A THEOREM; THE WALL WEAKENS AND STANDS**.
- Part 1 fails, or a known answer fails: **NO VERDICT**.

## Known answers

- KA1: for quadratics, (1b) is an equality and equals U1 (sympy).
- KA2: CKC1's c_in / v_f^2 is reproduced from its R_k and v_f with the law's local density at R_k and the KiDS
  ceiling mu = 1.00 / 0.765 per Mpc, to 1e-3. If CKC1's baryon model differs, say so and use its printed values.
- KA3: the law's enclosed charge at R_k reproduces CKC1's C_law to 1e-3 (point-mass and Plummer both reported).

## Wrong twins (each must bite)

- MT1: h_s = D(0) / 2. Check (iii) must fail, with a nonzero static excess.
- MT2: a K_after that exceeds K_before somewhere. The random test of (1a) must find violations.
- Lean: a twin that drops the convexity or ordering premise must fail to compile.

## Priors (before numbers)

Part 1 HOLDS 97 %. Part 2 PAYABLE in at least one cell 40 %. Tolerance survives 80 %.

## Not in scope

The dynamics of the front at which Q jumps by h_s, the carrier of the switch (CKC1's non-price lemmas A4, B1, B2, C1
and C2 still apply), the edge's momentum (MDF1), and delivery. None of these is graded here.
