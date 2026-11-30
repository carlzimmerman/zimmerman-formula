# NEON09 AMENDMENTS

Criteria `CRITERIA.md`, sha256 51f51429ce94090521ff67e8c0645baf464c61039265c8ef71928da3640008eb, frozen
2026-11-30T02:40:23Z, committed alone (a02e351bdc) before any script or number.

## A0 (implementation, written with the scripts before their first run)

Choices the criteria left open:

1. **V0 in 1+1** uses a generic sympy function L(F01, D0, D1); the 3+1 FRW checks use explicit forms with generic
   functions f(Q), theta(Q) and a generic vector field A^n standing for u's acceleration (it is built from u, not from
   B, so it is held fixed when B is varied). u is held at its FRW value u_m = (-N, 0, 0, 0).
2. **V1a / V1b health** uses NEON07 B9's real reduced longitudinal form, with velocities written as separate symbols
   (vb, vc) and coordinates (b, c). b_0 has no time derivative and is eliminated exactly. T is the Hessian in the
   velocities, U minus the Hessian in the coordinates; there are no velocity-coordinate cross terms in this form.
3. **V1a gate maximisation**: m_B on a log grid from 1e-6/R_3 to 1e4/R_3 (4001 points); zeta_max(m) = min(1, S1 line,
   S2 line); 1 + z_BBN = T_BBN/T_CMB with k_B T_BBN = 1 MeV (the entropy reheating of e+e- annihilation ignored,
   PROVISIONAL); rho_gamma0 = a_rad T_CMB^4/c^2, a_rad = 7.5657e-16 J m^-3 K^-4.
4. **V1b construction**: rho(y) piecewise linear, slope M = 1/(q_B R_3^2) (so m_0 = 1/R_3) up to rho_a = rho_c0, then
   a steep slope M_hi = 1e30 M; the closed form of rho_B for M_hi -> infinity is used and checked against the finite
   M_hi value.
5. **Q3-S**: point-mass baryons with the law's phantom (enclosed X(x)); g_ph^Y computed by summing the exact Yukawa
   shell fields over 20000 log-spaced shells in x from 1e-4 to 1e4 (outer shells beyond 1e4 r_M dropped, which removes
   only an inward contribution to f_d, conservative).
6. **Q3-D**: units G = M_b = r_M = a0 = 1 (K = 4 pi). The phantom density is evaluated exactly from sympy-lambdified
   analytic derivatives of the Miyamoto-Nagai potential, averaged over 3 x 3 x 3 sub-points per cell; the baryon
   density for KA7 likewise. Potentials by zero-padded (2N) FFT convolution with the isolated kernels K/(4 pi s) and
   K e^{-m s}/(4 pi s); the origin cell of each kernel takes the cell average of 1/s over a cube of side h,
   2.3800772/h (times 1 for Yukawa: m h <= 0.4 for every tested m). Fields by 4th-order central differences of the
   potential. The phantom is set to zero outside the sphere of radius 7.5 r_M (half a box side minus 4 cells), so
   that the truncated source lies inside the box with a margin. KA7's relative error is
   |g_fft - g_N| / |g_N| over the evaluation region.

## A1 (POST HOC as to timing: faults found in development runs, fixed before the graded run)

1. **FRW comparisons.** sympy left sqrt((Tdot - q b)^2/N^2) unsimplified, so the first run printed the V2/V3/Q2 checks
   as FAIL against a base that was the same expression in another form. Fixed by writing Tdot - q_B b = N Q with
   Q > 0, N > 0 (the clock runs forward) before comparing. No added term entered the FRW B_0 equation in either form.
2. **V1a's m_B -> 0 limit.** The criteria-era note "the other root is the gauge mode (omega^2 -> 0)" was wrong: the
   second root tends to omega^2 = k^2, the longitudinal Proca mode, whose kinetic weight det T = A m_B^2/D vanishes.
   The check now tests both roots. The determinant at m_B = 0 vanishes identically, so the check "c_d^2 (k^2 + A q^2)
   is a root of it" is vacuous; it is printed and not counted (KA2 is carried by the unitary-gauge and limit checks).
3. **V4.** A generic f(Q) left unevaluated derivative objects in the period average; replaced by
   f = 1 + f1 (Q - 1) + f2 (Q - 1)^2, which is general at second order.
4. **Q3-S.** The shell integral came back as a Piecewise and is now checked numerically; sinh/cosh overflowed at
   m = 3/r_M and large x, and the nan was silently read as "no outward force". The shell fields are now written with
   exponentials and a finiteness assert was added.
5. **KA5, r_M.** The first code compared 6.4784 with 6.4783 to 5e-5 kpc (5 digits). Read as frozen (4 digits:
   6.478 = 6.478), it passes.

## A2 (POST HOC: decided after seeing graded numbers; kept apart from the frozen words)

1. **KA5, 4 pi G rho_c0, FAILS as frozen.** This lane gives 1.9053e-36 s^-2; the frozen known answer is AEK1's hand-check
   text "1.906e-36". At 4 digits that is 1.905 against 1.906. The cause is the source: AEK1's own computed value
   (`aek1_numbers.json`, Q4i_flat rho_d0 = 2.27167e-27 kg/m^3) gives 1.90527e-36, and this lane matches it to better
   than 1e-6 on both footings (check KA5_POSTHOC_aek1_computed). Under the frozen rule a failed known answer makes
   every word NO VERDICT. The words "on the source-value reading" in RESULT.md are POST HOC.
2. **KA7a fails at N = 128 (max relative error 0.079 / 0.068 against 0.03).** Diagnosis (`neon09_disc_posthoc.py`,
   canonical): the maximum sits in the disc plane next to the centre ((-0.19, -0.19, -0.06) r_M), where the disc
   (b_MN = 1.85 cells) is not resolved; the 99th percentile is 0.010, the median 0.0012, and off the plane
   (|z| >= 2 b_MN) the maximum is 0.0025. The error falls from 0.119 (N = 96) to 0.079 (N = 128). So Q3-D is
   NOT EVALUABLE as frozen. Its numbers are reported as POST HOC, with their N = 96 / 128 convergence.
3. The note printed by the script's check KA5_POSTHOC_aek1_computed says "(A1)"; the amendment is this A2 item 1.
