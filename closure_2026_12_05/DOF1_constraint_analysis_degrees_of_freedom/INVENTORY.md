# DOF1 INVENTORY: what the record already holds on form B's 3+1 structure, constraints and degrees of freedom

Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
Searched (grep, read) on 2026-12-05: QX17 / QX17A / QX17B / QX17D, C5_health, V3W, V3X, the v3 constraint-algebra review,
H2N1-H2N5, KSC1, G9P1, PAPER70, STANDING.md, and the terms Dirac / first class / second class / degrees of freedom /
hyperbolic / ADM across the repository (forbidden folders not read).

## A. Established in the record (path:line)

1. **A Dirac analysis of v3 exists** (v3 = the law sector with the raw-kink stiffness gamma_L (D.P)^2/2, beta = eta = 0,
   unitary gauge, P spatial, P_perp and lambda not carried): `reviews/v3_constraint_algebra_2026_10_23/README.md:13`
   "(26 - 12 - 8)/2 = 3 DOF (2 tensor + the khronon scalar)"; primaries pi_N, pi_i, pi_P; secondaries C_N, H_i, phi_P;
   no tertiary; first class {pi_s, H_x} in the reduced scalar sector (README:8-20).
   - Frozen-coefficient (WKB) determinant of the (N, P) multiplier matrix A: "det A < 0 everywhere except on the locus
     {mu_K = 0, x = 0, and k = 0 or gamma_L rho_P = -1}" (README:25-26), swept on 476,280 points.
   - MUTATE (clock term P.A deleted): rank 4 -> 2 at Minkowski, mu_K = 0, lapse gauge again, GR's count (README:42-44).
   - Limits printed by the review itself (README:67-73): no sign/health of the reduced Hamiltonian, no vector or tensor
     sector, frozen-coefficient symbol only, exact brackets at homogeneous points only.
2. **C5_health** (`covariant_push_2026_10_22/C5_health/README.md`): for "C4-literal" (beta = eta = 0, the record's form):
   "Only the 2 tensor modes propagate, at c" (:9); "P and the khronon scalar are instantaneous: they obey elliptic
   constraints" (:10); the omega = 0 (linear-in-t) mode has positive energy (:11); FRW dust c_s^2 = (Q-1)/Q (:12);
   DOF table "C4-literal (± BS dust) | 2 + omega = 0 pair | 2 + omega = 0 pair" (:62).
3. **STANDING.md:196-200** carries the review's count into the standing record (3 DOF, closes uniformly).
4. **QX17B** (`closure_2026_11_06/QX17B_adm_lean_solutions/RESULT.md`): 3+1 form (:19-41): "P and N carry no time
   derivatives" (:19), momentum constraint GR's on shell (:21), Hamiltonian constraint and S_ij (:25-38), tensor
   principal part GR's (:41). B1-N numeric row FAIL as frozen: off-shell momentum density relative residual 2.0 on every
   seed (:118-127), attributed to a sign "Not verified component by component" (:125). Lean kernel 12 theorems PASS
   (`fable_independent_2026/lean_2026/QX17B_field_equations.lean`, e.g. `momentum_density_zero` at :68).
5. **The action actually varied** (`closure_2026_11_06/QX17B_adm_lean_solutions/adm_check.py:44-50`, copied from QX17):
   L/sqrt(-g) = K(Q) - W - P^m d_m l - gamma Pi^2/2 + lambda n.P with Pi = div P + P^m d_m l, i.e. the UNPROJECTED
   d_m l. The specification prints P^m A_m and Pi = div P - P.A with A projected. The two differ by terms proportional to
   n.P (a shift of lambda); the printed lambda line of E2 is the unprojected form's.
6. **Spectrum statements:** KSC1 `closure_2026_12_04/KSC1_khronon_strong_coupling_scale/RESULT.md:22-24`: on Minkowski
   the scalar's exact plane-wave determinant is k^4 omega^2 / K (k^2 omega^2 (k^2 + mu_K^2) / K with mu_K), "every mode
   has omega = 0", quadratic Hamiltonian zero, infinitely strongly coupled. KSC1:74 the record's scalar dispersion on a
   background with clock charge, omega^2 = rho (k^2 / chi - K).
7. **Tensor speed and health:** V3W `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md:23` c_T = c (|dv/c| <= 5.1e-32 /
   6.2e-32); :24 no ghost / no gradient instability on galaxy backgrounds (WKB); :121 "C4-literal: 2 tensor modes + an
   omega = 0 pair". H2N1-H2N5 certify G8b step 2 (linear positivity of the radial / non-radial operator at P9 and mu_K = 0).
8. **Spec limits:** `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:118-123`
   (3+1 from QX17B, not certified as a lane) and :230-231 (well-posedness local in time, spherical 3D only).
9. **Blend:** f(q) = 0 for q <= 0 (soft side), A q^6 on (0, 1/2], C^4 convex blend, q^2/2 for q >= 1
   (`closure_2026_11_30/SSG1_screened_star_superposition/ssg1_common.py:60-70`); so F''(0) = 0 and F'' = 0 on the soft side.

## B. Not established in the record

- No constraint analysis of v3s with the Pi^6 blend as adopted (the review used the raw kink; at Pi = 0 the blend has
  F'' = 0, the raw kink a jump), none at P9 specifically, none of the P = 0 dust sector as a separate case.
- No analysis carrying P_perp = n.P and lambda as variables (the review imposed P spatial). With gamma_L F'' != 0 the
  covariant Pi contains d_t P_perp, so the lambda pair's structure is not covered.
- No vector or tensor sector in the Dirac count (C5 covers modes; the review does not).
- No Cauchy-problem statement at the level of principal symbols for cases (a)-(d), beyond C5's "instantaneous".
- QX17B's numeric ADM row not re-run with the sign flipped; its jet variation of the 3+1 Lagrangian NOT RUN.
- No twin with a P kinetic term inside v3s (the DSF-21 / A33 eta > 0 work is a different action; STANDING.md:187-194).

**Consequence for this lane:** a full constraint analysis of v3 (raw kink, P spatial, scalar sector) exists. For that
part DOF1 is its independent review; the blend, P9, the P = 0 sector, the lambda / P_perp pair, the vector and tensor
sectors, the spectrum, the Cauchy statement and the QX17B row are new here.
