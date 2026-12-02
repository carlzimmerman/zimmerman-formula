# XR: independent re-derivation of the ARA2 numbers (checker's report)

Written 2026-12-02/03 by an independent checker. Code written from the problem statements only; of
the ARA2 folder only `constraint_table.json` and `ara2_facts.json` (the claims) were read. Nothing
committed. Units SI; Planck 2018 inputs H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847; G = 6.67430e-11,
c = 299792458 m/s, 1 pc = 3.0856775814913673e16 m, AU = 1.495978707e11 m,
GM_sun = 6.67430e-11 x 1.98892e30 = 1.32746e20 m^3/s^2.

Files (all in this folder): `xr_kernel.py` (shared kernel), `xr1_a0.py`, `xr2_kernel.py`,
`xr3_J_action.py`, `xr4_gr_tails.py`, `xr5_green.py` + `xr5a_qumond_quadrature.py` (QUMOND by
quadrature), `xr5_cyl.py` + `xr5b_aqual_q2.py` (AQUAL solver; stages validate / twin / converge /
produce), `xr5c_inner_cut_sensitivity.py` (information only), `xr6_tensor_speed.py`; one `.out`
and `.json` per script or stage.

## Table

Tolerances: item 1, 5e-5 relative (claims quoted to 5 s.f.); item 3, 5e-4 absolute (claim rounding);
item 4, the integer the claim quotes; item 5, stated per row (my own numerical error is <= 1e-4
relative, see below); item 6, 2 %.

| item | claim | claim value | my value | agree? (tolerance) | method |
|---|---|---|---|---|---|
| 1 | a0 canonical, rho = rho_Lambda | 9.3603e-11 | 9.36032e-11 (rel +2.7e-6) | agree (5e-5) | SI float64 and 40-digit mpmath |
| 1 | a0 alt, rho = rho_crit | 1.1312e-10 | 1.131204e-10 (rel +3.1e-6) | agree (5e-5) | same |
| 1 | a0 = c^2 sqrt(Lambda/(32 pi)) | identity | equal to 1e-16 (float), 0 (mpmath) | agree | Lambda = 8 pi G rho_Lambda / c^2 |
| 2 | mu = 1/nu, x mu(x) = y, x(mu) = ln(1-mu)^2/mu | closed form | sympy residual 0; numeric max rel 5.6e-16 on x in [1e-8, 4e5]; mpmath bisection agrees < 1e-12; x(mu) strictly increasing; L = dln mu/dln x in [0, 1] | agree | sympy + vectorised Newton in t = sqrt y + mpmath |
| 3 | 1 + dJ/dY = mu(sqrt(Y)/a) | identity | sympy exact; central FD agrees to <= 1e-10 at 5 points | agree | sympy with abstract mu; quad + FD |
| 3 | C = F(inf) | 12.988 | 12.9878788045 | agree (5e-4) | three ways (quad in x; t-substitution; by parts in mu) agree to 1e-12 |
| 3 | 1 - C/(16 pi) | 0.742 | 0.741614 | agree (rounding) | from C |
| 4 | log10 (g-g_N)/g_N, 1 AU canonical | -3457 | -3457.204 | agree | g = nu(y) g_N exact in spherical symmetry; 50-digit mpmath, and brute force at ~3500 digits |
| 4 | Mars 1.5237 AU canonical | -2269 | -2268.953 | agree | same |
| 4 | Saturn 9.5826 AU canonical | -361 | -360.779 | agree | same |
| 4 | 1 AU alt | -3145 | -3144.851 | agree | same |
| 4 | Saturn alt | -328 | -328.183 | agree | same (Mars alt, not claimed: -2063.957) |
| 5 | QUMOND Q_zz at g_e/a0 = 2.479 canonical (MOND field), units a0/r_M | 0.2748 (record); 0.2749 (facts "qumond_f23") | -0.274889 at eta = 2.479 exactly; -0.274840 at eta = 2.4785 (= 2.32e-10/a0) | agree (5e-4) | closed 2-D quadrature, two forms (divergence and source), converged to 1e-6; the solver in QUMOND mode gives -0.274839 / -0.274841 |
| 5 | AQUAL Q2, canonical, g_e = 1.778e-10 (eta = 1.8995) | Q_zz 0.2705; abs Q2 3.19e-26; 6.13x | Q_zz 0.26943; abs Q2 3.1766e-26; 6.109x | agree within 1 % (mine -0.42 % in Q2, -0.40 % in Q_zz); NOT to the quoted 3 s.f. | cylindrical FV + Kacanov, Richardson 240/480, Rout = 100 |
| 5 | AQUAL Q2, canonical, g_e = 2.078e-10 (eta = 2.2200) | Q_zz 0.3078; abs Q2 3.63e-26; 6.98x | Q_zz 0.30658; abs Q2 3.6146e-26; 6.951x | agree within 1 % (mine -0.43 % in Q2, -0.40 % in Q_zz); NOT to the quoted 3 s.f. | cylindrical FV + Kacanov, Richardson 240/480, Rout = 100 |
| 5 | AQUAL Q2, canonical, g_e = 2.32e-10 (eta = 2.4785) | Q_zz 0.3355; abs Q2 3.96e-26; 7.61x | Q_zz 0.33423; abs Q2 3.9405e-26; 7.578x | agree within 1 % (mine -0.49 % in Q2, -0.38 % in Q_zz); NOT to the quoted 3 s.f. | cylindrical FV + Kacanov, Richardson 240/480, Rout = 100 |
| 5 | AQUAL Q2, alt, g_e = 1.778e-10 (eta = 1.5718) | Q_zz 0.2289; abs Q2 3.58e-26; 6.89x | Q_zz 0.22791; abs Q2 3.5698e-26; 6.865x | agree within 1 % (mine -0.28 % in Q2, -0.43 % in Q_zz); NOT to the quoted 3 s.f. | cylindrical FV + Kacanov, Richardson 240/480, Rout = 100 |
| 5 | AQUAL Q2, alt, g_e = 2.078e-10 (eta = 1.8370) | Q_zz 0.2628; abs Q2 4.12e-26; 7.92x | Q_zz 0.26179; abs Q2 4.1005e-26; 7.886x | agree within 1 % (mine -0.47 % in Q2, -0.39 % in Q_zz); NOT to the quoted 3 s.f. | cylindrical FV + Kacanov, Richardson 240/480, Rout = 100 |
| 5 | AQUAL Q2, alt, g_e = 2.32e-10 (eta = 2.0509) | Q_zz 0.2885; abs Q2 4.52e-26; 8.69x | Q_zz 0.28739; abs Q2 4.5015e-26; 8.657x | agree within 1 % (mine -0.41 % in Q2, -0.39 % in Q_zz); NOT to the quoted 3 s.f. | cylindrical FV + Kacanov, Richardson 240/480, Rout = 100 |
| 5 | AQUAL/QUMOND ratio range | 1.22 - 1.36 | 1.216 - 1.352 | agree within 1 % | QUMOND Q_zz at the six fields by quadrature (xr5a) |
| 6 | 100 Hz phase-speed shift, coefficient 2 (a/c^2)^2, a = 10 a0 | <= 3.6e-41 | 3.606e-41 (alt), 2.469e-41 (canonical) | agree (2 %); the claim is the alt footing, canonical is smaller | omega^2/c^2 = k^2 + m2, exact sqrt in 60-digit mpmath; shift = (a/c^2)^2/k^2 |

## Item 5 in more detail

Definition used (from the task): div[mu(|grad Phi|/a0) grad Phi] = 4 pi G M delta^3, grad Phi -> g_e
(MOND field) at infinity; anomalous potential near the Sun (1/2) Q_ij x^i x^j, Q_ij = Q2 (e_i e_j -
delta_ij/3), so Q_zz = (2/3) Q2. The lane's "qzz" numbers are Q_zz in units a0/r_M (checked: 0.3355 x
1.5 x a0/r_M = 3.96e-26 reproduces their own conversion). Units a0/r_M = 7.8600e-26 s^-2 canonical,
1.0442e-25 s^-2 alt (r_M = sqrt(GM/a0) = 1.1909e15 m / 1.0833e15 m).

Method (mine, different from an (ln r, theta) finite-volume solve with a Dirichlet-to-Neumann inner
boundary): axisymmetric cylindrical (R, z) finite volumes on a sinh-stretched tensor grid
(NR x 2NR cells, R and |z| up to Rout), the point mass removed analytically (Phi = -GM/r + psi, no inner
boundary at all; the origin sits on a cell corner), zero-flux axis, Dirichlet data at the box from the
linearised AQUAL far field psi = eta z + 1/r - 1/(mu_e sqrt(1+L) sqrt(R^2 + z^2/(1+L))), nonlinear
scheme Kacanov (frozen-coefficient Picard, symmetric sparse LU each step) to a fixed point, true
residual recomputed by an independent routine. Q_zz extracted two independent ways: E1 Green
quadrature of the phantom field W = (1 - mu) grad Phi over the box, E2 least-squares fit of psi to
regular harmonics r^l P_l inside r < 0.05 r_M (where 1 - mu < 2e-9).

Validation (`xr5b_validate.out`): Newton (mu = 1) gives Q_zz = 0 exactly by both extractions;
QUMOND mode of the same solver reproduces the quadrature, -0.274839 (E2) and -0.274841 (E1) vs
-0.274840; AQUAL true residual <= 1.3e-8 of the cell flux; E1 = E2 to 1e-7 after Richardson.

Convergence (`xr5b_converge.out`, canonical, g_e = 1.778e-10): NR = 60/120/240/480 gives E1 =
-0.273552/-0.270456/-0.269684/-0.269491 (differences shrink by 4.0, clean second order) and E2 =
-/-0.269346/-0.269405/-0.269421; Richardson E1 = E2 = -0.269426. Outer radius Rout = 25/50/100/200 at
fixed near-Sun spacing: E2 = -0.269407/-0.269405/-0.269405/-0.269405 (change < 1e-5 relative).
Grid scale c = 0.15/0.25/0.40: E2 within 3e-5. My numerical error on Q_zz is therefore <= 1e-4
relative.

Twin (`xr5b_twin.out`): the sign of the source term flipped inside the linear assembly only. Caught
four ways: QUMOND-mode solve gives +0.2748 instead of -0.2748 (T1); true AQUAL residual 1.0 (T2);
true QUMOND residual 5e-2 (T3); E1 and E2 disagree (+0.004 vs +1.05 for AQUAL; T4).

Finding: every one of the six claimed AQUAL numbers is reproduced to 0.3-0.5 %, but all six claimed
values sit HIGH by 0.38-0.43 % in Q_zz (0.28-0.49 % in Q2), a uniform offset 40 times my numerical
error. At the claimed precision the third significant figure is off by 1-3 units: Q2 3.18 / 3.61 /
3.94 (canonical) and 3.57 / 4.10 / 4.50 (alt) x 1e-26 s^-2 against the claimed 3.19 / 3.63 / 3.96 and
3.58 / 4.12 / 4.52; ratios to 5.2e-27 6.11 / 6.95 / 7.58 and 6.87 / 7.89 / 8.66 against 6.13 / 6.98 /
7.61 and 6.89 / 7.92 / 8.69. The record solver's ratios quoted in the facts (6.18 canonical,
6.96 alt at 1.778e-10) are 1.1-1.3 % above mine. None of this changes any verdict word: the smallest
ratio is 6.11x the 5.2e-27 ceiling. Treating the region r < r_in as exactly Newtonian LOWERS |Q_zz|
(-0.02 % at r_in = 0.1 r_M, -0.37 % at 0.15, -1.6 % at 0.2; `xr5c_inner_cut_sensitivity.out`), so an
inner-boundary placement would not explain a HIGH offset; I did not look for its cause in the
lane's code (not read).

Housekeeping: after the item-5 solver runs, two edits silenced warnings that printed this folder's
absolute path into `.out` files (`np.errstate` in `xr_kernel.nu_minus_1`, a warnings filter in
`xr3_J_action.py`); items 3 and 5A were re-run and print the same numbers; the solver stages use
`nu_minus_1` only in QUMOND mode, where 1/inf = 0 was already the value returned. Production
residuals (Picard plateau stop) are <= 1.3e-6 of the cell flux; Q_zz is unchanged at 1e-6 between
plateau and tight stops (checked at NR = 240).

