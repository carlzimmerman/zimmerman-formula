# H2N2 RESULT: G8b (H2) step 2 by an analytic lower bound on the gradient operator, at P9 and at mu_K = 0

Criteria `FROZEN_CRITERIA.md` (87be9cbf08), committed alone first; departures D1-D3 in `DEPARTURES.md`.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a
gravitating field component, never a particle.

## Words (as frozen)

| | canonical | alt |
|---|---|---|
| **P9 (graded)** | **STEP 2 MET** | **STEP 2 MET** |
| mu_K = 0 (information) | STEP 2 MET | STEP 2 MET |

- Step 2 is H2N1's own definition (linear positivity from ARA2's H2 wording), unchanged. This lane replaces H2N1's
  missed lambda_min(V_l) ladder line and re-decides its alt precision miss. H2N1's other step-2 lines that passed are
  carried as recorded, not re-run: pointwise G1-G5 at P9 and at mu_K = 0, and the A-hat and omega^2 ladders.
- **G8b:** under FBR1's rule (A1 / A5) G8b would read as both steps met: step 1 is met (FBR1 `G8B_H2_AT_P9.md`), and
  step 2 is met on both footings here. **This lane changes no word in the gate table.** G8 stays FAILS through G8c
  (H3), which is the owner's decision.
- **Not tested here:** BL3's sense of "non-radial" (the nonlinear crossing of a non-spherical switch surface). It stays
  open. The Jeans branch at P9 stays ungraded: it comes from a mass term that the H2 wording does not cover.

## The bound

- **Form.** The elimination of dP gives V = A_H^-1 - K L^-1 + G, with A_H = -div H^-1 grad, L = -Laplacian and
  G = gamma_L Theta(x). I4 (H >= K) gives A_H <= L/K, so A_H^-1 >= K L^-1, so **V >= G** as forms, for every l
  (DERIVATION.md section 3). Two consequences:
  - (C-w), the Theta-weighted norm: <u, V u> >= 1 * int gamma_L Theta u^2, so **c_w = 1** on every background and
    footing, at every outer radius.
  - (C-2), the plain L2 norm: **c = gamma_L inf_Omega Theta**.
- **Sharpness.** V - G is compact on the bounded domain, so c is the bottom of the essential spectrum (Weyl). It is
  the infimum of the L2 spectrum but not an eigenvalue. In both cases it sits at the outer edge of the graded domain.

| background | c canonical | c alt | where |
|---|---|---|---|
| B2 FRW (q = 2) | 0.5 | 0.5 | every direction (symbol) |
| B3 Solar System | 193409.598 (= Lam^2/2) | 233737.100 | everywhere (Theta = 1, q_min 6.4e4 / 4.9e4) |
| B4 lone Sun, [1e-2, 1e4] L* | 2.727e-12 | 5.691e-13 | outer edge 1e4 L*, q 5.07e-4 / 3.43e-4 |
| B5 galaxy, [1, 1e6] L* | 6.817e-7 | 1.423e-7 | outer edge 1e6 L*, q 1.13e-2 / 7.67e-3 |
| B1 Minkowski | 0 (V = 0 identically; degenerate, not graded) | 0 | |

## Boundary behaviour

Beyond the layer, Theta = A q^4 with q ~ R^-2, so **c(R) falls as R^-8**:

- B4: c is 2.7e-4, 4.2e-8, 2.7e-12 and 4.2e-16 at R = 1e3, 3e3, 1e4 and 3e4 L* (canonical).
- B5: c is 0.5, 2.9e-3, 6.8e-7, 1.0e-10 and 6.8e-15 at R = 1e5, 3e5, 1e6, 3e6 and 1e7 L* (canonical).
- On an unbounded domain inf Theta = 0. The L2 bound then gives only V >= 0 at infinity, while c_w = 1 holds at every R.

**P9, information:** V9 + K L^-1 >= G K/(K + G mu^2), with c9 as follows:

| background | c9 canonical | c9 alt |
|---|---|---|
| B3 | 6.72e-4 | 8.12e-4 |
| B4 | 2.72e-12 | 5.69e-13 |
| B5 | 2.12e-9 | 1.88e-9 |

The -K L^-1 term carries the Jeans branch.

## Route (i), sympy (`h2n2_derivation.out`): 18 of 18 PASS

The checks cover:
- the Woodbury inverse T^-1 = A_H^-1 + G and the stationary value;
- Sherman-Morrison and the per-l identity;
- A_H <= L/K, A_H^-1 >= K L^-1 and V >= G on exact random instances, plus a counter-instance when H < K;
- the symbol and Omega^2 = rho k^2 V(xi);
- the P9 gap 1/(G(1 + G qH));
- the congruence used by the code and its band formulas;
- f'' = A q^4 on the first piece.

## Route (ii), numerical (`h2n2_grade.out`; 216 cases per footing, nd 24/48/96/192, 50 and 60 digits)

- **N1 PASS** (both footings). On every rung:
  - lambda_w >= 1;
  - lambda_2 > 0 and >= c (minimum lambda_2: B4 2.27e-5 / 1.47e-5, B5 0.5);
  - lambda_A > 0 (minimum 1.9e-20 / 1.6e-20, B5).
- **N2 PASS**, the weighted extrapolation. max |E_b - E_a|/E_b on graded cases:

  | background | canonical | alt |
  |---|---|---|
  | B3 | 1.4e-14 | 1.1e-14 |
  | B4 | 2.2e-13 | 1.8e-13 |
  | B5 | 3.0e-3 | 2.2e-3 |

- **N3 PASS.** E_b(lambda_w) is between 1.0000000 and 1.00057 (canonical) and between 1.0000000 and 1.00042 (alt),
  against the line 0.95. Example, B5 hi l 1: 1.769, 1.160, 1.036, 1.0083 -> E_b 1.00057, second order.
- **N4 PASS.** 50 vs 60 digits differ by at most 4.96e-48 / 4.99e-48 (D3: read at 70 digits). The eigenvalues are
  resolved to the 1e-13 bisection tolerance. This re-decides H2N1's alt miss: lambda_A on B5 l 1 is now consistent
  at 50 and 60 digits.
- **Reported, not graded.** The L2 eigenvalue stays pre-asymptotic, as pre-registered:
  - B4 lo l 0: 7.09e-4, 2.19e-4, 7.00e-5, 2.27e-5, and its Aitken value E_b is 7.8e-7. Some B4 E_b values come out
    negative (down to -1.5e-7 / -9.6e-8, l 8 lo). That is an extrapolation artefact; every rung is positive and >= c.
  - B5 lo sits at the 0.5 plateau.
  - On the nd 192 grid, the single outer-cell Rayleigh quotient is 1.2e-3 / 1.0e-3 (B4) against c 2.7e-12 / 5.7e-13.
    No cells-per-decade ladder reaches c. The analytic bound, not the ladder, carries (C-2).

## Calibration and twins

- **K1 PASS:** H2N1's nd 20 / 24 lambda_min(V_l) on B4 / B5 (all l, brackets) reproduced to 4.6e-14 / 4.6e-14, and A_min
  to 5.4e-10 / 1.2e-9 (H2N1's 30-digit dense value is the less precise one).
- **K2 PASS:** toy weighted E_b 1.0000003 against the known 1; L2 E_b 0.50063 against 0.5. K2c (information): with an
  R^-8 edge the L2 extrapolation is off by 1e21 relative while the weighted one stays at 1.
- **TW-S (Theta -> -f'') bites:** the hypothesis G >= c > 0 fails; lambda_2 is between -3.07 and -3.12 on every rung
  24-192; H2N1's min omega^2 -865.891 / -643.371 is reproduced (rel 0).
- **TW-N (no screen) bites:** min omega^2 -0.14744782 / -0.059234171 is reproduced (rel 8e-9 / 4e-9) over nd 16/20/24
  (D2: the frozen text named nd 16 alone). The twin has c = 0 (gamma_L = 0), and lambda_A < 0 in 5 of 10 cases (I5
  violated).

## Lean (`H2N2.lean`, `lean_run.txt`)

- **H2N2.lean compiles (exit 0).** It is certified under the stated hypotheses for:
  - T1 (finite-sum integrand, plain norm, >= c);
  - T2 (weighted norm, constant 1);
  - T3 (symbol G + 1/qH - K/k^2 >= c, with K qH <= k^2);
  - T4 (P9 multiplier monotone and positive; 1/chi9 >= G K/(K + G mu^2));
  - T5 (omega^2 > 0).

  It also holds exact-rational edge instances: c >= 681/250000000000000 (B4 canonical), 711/1250000000000000 (B4 alt),
  6803/10000000000 (B5 canonical) and 711/5000000000 (B5 alt), each applied to T1. It also holds counter-instances
  for the wrong sign and for a dropped hypothesis.
- **H2N2_MUTATE.lean fails (exit 1),** with an error in each of its 3 theorems: lower bound dropped, I4 dropped, and
  sign flipped.
- **Not certified:** the elimination and integration step (Woodbury, boundary terms); operator monotonicity of the
  inverse; compactness and the Weyl sharpness; f'' >= 0 on pieces 2-4 (H2N1's Sturm counts); I3-I5 holding on the
  backgrounds.

## Files

- Scripts: `h2n2_numeric.py`, `h2n2_derivation.py`, `h2n2_twn_ext.py`, `h2n2_prec_check.py`.
- Outputs: `h2n2_*.json`, `*.out`, `run_*.txt`.
- Lean: `H2N2.lean`, `H2N2_MUTATE.lean`, `lean_run.txt`.
- Per-case `ckpt/*.json`. The `ckpt/*.npz` files are H2N1's background arrays (sha256 in `bg_copies_sha256.txt`) and
  are not committed.
