# PNX1 — form B's post-Newtonian field equations from its own action (frozen criteria, 2026-12-10)

Committed ALONE, before any PNX1 script, Lean module or number. Opened on Carl's decision (2026-12-10) to keep pushing
on the spine's honest gaps. Gap: DRV1 `SPINE.md` gap (iv) (row S12d, PROVED (PARTIAL): "deriving the PN field
equations from the action") and postulate P13 (Foster-Jacobson alpha1, alpha2 and Jacobson's c_T, literature).
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings
never pooled (the PN parameters below do not depend on the footing; both are printed where a0 enters). Cold dark
energy is a gravitating field component.

Coordination: DRV1 addendum A2 (frozen at origin fedeb9a3b6) works S12d's *static* part in Lean (KM3's reduced
Lagrangian with alpha_c). PNX1 does not edit any DRV1 file; it writes `PNX1_SPINE_PATCH.md` and applies it only if no
other lane's DRV1 patch is mid-flight (checked on `git log origin/main` at the end); otherwise the patch is left for
the parent session.

## 1. Read before this file (not blind)

DRV1 `SPINE.md` (rows S12c, S12d, gap (iv)), `POSTULATES.md` (P1, P2, P12, P13, P14), Lean `DRV1/PPN.lean`,
`DRV1/Solar.lean`, `L280_alpha_ppn.lean`; KM3 (`real_research/khronon_momentum_2026/KM3_chk_one_pn.py`); QX17 RESULT
(form (A) and its stress tensors); FINAL_THEORY_2026_11_07.md; D0PN1 (`closure_2026_12_06/D0PN1_*`: linear
moving-source PPN machinery, validated against Foster-Jacobson's printed Eqs. (3), (10), (11)); DRV1 A2 criteria
section (iv). No PNX1 number exists.

## 2. The action of record, term by term (c = 1, K = 4 pi G)

STANDING.md:84 — "The law's action is the screened Khronon action v3s" (one page: FINAL_THEORY_2026_11_07.md).

    S = Int sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2] / (4K) + P^m A_m - W(K|P|) - gamma_L F(Pi) + lambda n^m P_m }
        + S_m[g, matter]

| term | what it is | cited |
|---|---|---|
| R/(4K) = R/(16 pi G) | metric (Einstein-Hilbert) | FINAL_THEORY_2026_11_07.md:17; QX17 RESULT.md:21 |
| -2 Lambda/(4K) | the Lambda part of J(Y) | FINAL_THEORY_2026_11_07.md:21 (J(Y) = Lambda - ...); QX17 RESULT.md:21 |
| tau, Q = sqrt(-g^mn d_m tau d_n tau), n_m = -d_m tau / Q, A_m = n.nabla n_m | the khronon / aether clock (hypersurface-orthogonal) | FINAL_THEORY_2026_11_07.md:20; QX17 RESULT.md §1 table |
| 2 mu_K^2 (Q - 1)^2/(4K) = K(Q)/(2K) | the clock's cold-dust term: the cold component (5.41 x baryons on FRW, X fitted, P11) | FINAL_THEORY_2026_11_07.md:22; QX17 RESULT.md:21 |
| P.A - W(K abs(P)) | the law's scalar sector, J(Y) in Legendre form; max over P gives (a0^2/K)[u - ln(1 + u)], u = abs(A)/a0 | FINAL_THEORY_2026_11_07.md:17, :21; QX17 RESULT.md:21-23 (K0) |
| -gamma_L F(Pi), gamma_L = K L*^2/2 | the screen (stiffness on Pi = D.P) | FINAL_THEORY_2026_11_07.md:23-24; QX17 RESULT.md:23 |
| P14 radius form | "Newton inside a length L*, the law outside"; the covariant key is not in the action | DRV1 POSTULATES.md:44 |
| lambda n.P | multiplier keeping P spatial | QX17 RESULT.md:21 |
| S_m | matter minimally coupled | FINAL_THEORY_2026_11_07.md:25 |

The literal FINAL_THEORY line 17 carries both -2J(Y) and P.A - W; QX17 RESULT.md:17-19 records that as a misprint
and (A) as the form every lane solved. PNX1 uses (A).

What the action of record does **not** contain (to be checked, not assumed): no aether kinetic terms c1, c2, c3
(no K_B F^2 term, no K^2 term beyond GR's, i.e. khronometric beta = lambda = 0), and no constant alpha_c a^2 term
separate from the law's J(Y). KM3 (alpha_c, c_2 window of L340) and P13 (the map c1 = K_B, c3 = -K_B, c4 = c14 - K_B
of L280's "clock host" pipeline) use constants that must be mapped onto (A) or declared absent.

## 3. The regimes

- **S (screened; the record's G1/G3 regime, inside L*).** The P-sector adds nothing to the metric equation
  (P14's radius form: Newton inside L*). Two sub-readings of the clock, both printed:
  - **S-fall**: the clock is free (no P term in its equation): the khronon equation of (A) with P = 0 is solved by
    Q = 1 at the local (cosmic-background) dust density; the K(Q) stress then vanishes identically.
  - **S-hold**: the clock is held static in the Sun's field (unitary gauge, Q = 1/N), as in QX17's static weak
    reduction div[mu grad Phi] + mu_K^2 Phi = 4 pi G rho_b; mu_K kept symbolic; size at the record's bracket
    mu_K in [198, 8.9e6] Mpc^-1 (CLS1 / KD1) printed beside.
- **U (unscreened).** No screen: the law's J term linearised about the Solar background abs(A) = g >> a0, giving an
  effective (anisotropic) khronometric alpha_eff: radial 2/(1 + u)^2, transverse 2/(1 + u) (u = g/a0), with
  khronometric beta = lambda = 0 from the action; the background's first-order a0 term printed as the S12a bound.

## 4. The derivation (sympy, every step committed)

D1 The full covariant field equations needed are varied from the action (A)'s density by sympy:
   T^Q_mn = -(2/sqrt(-g)) delta(sqrt(-g) L_K)/delta g^mn for L_K = mu_K^2 (Q - 1)^2/(2K), on a general metric
   (checked against QX17 (E4)); the khronon equation of L_K.
D2 Linear moving-source theory (D0PN1's machinery: quadratic action computed from sqrt(-g) R with the metric's own
   Christoffel symbols, one Fourier mode, matter at velocity v in the clock frame, PPN gauge), with the khronon as a
   hypersurface-orthogonal aether (u_mu = -d_mu tau / Q, tau = t + chi), adding K(Q) and the alpha_eff a^2 term:
   G_N/G, gamma, alpha1, alpha2. Controls (must PASS or the grader failed): GR (1, 1, 0, 0); Einstein-aether at
   D0PN1's three rational points equals Foster-Jacobson's printed (3), (10), (11); a khronometric control at
   (alpha, beta, lambda) generic equals BPS 2011's alpha1 = 4(alpha - 2 beta)/(beta - 1),
   alpha2 = (alpha - 2 beta)(alpha - lambda - 3 beta + ... ) as printed (the exact BPS formula is copied into the script from
   the paper's eq. 5.34 as transcribed in L280/KM3; if the transcription disagrees with the derived khronometric
   values at a generic point, that is printed as a finding, not fixed).
D3 1PN nonlinear static order: the PN metric g_00 = -1 + 2U - 2 beta U^2 + ..., g_ij = (1 + 2 gamma U) delta_ij,
   inserted into the metric equation derived from the action (Einstein tensor of the ansatz computed by sympy from
   the metric, plus the D1 stress), O(eps^4) in 00, O(eps^2) in ij, with the potentials' Poisson relations
   substituted; coefficients of U^2, Phi_2, Phi_3, Phi_4 and of the Whitehead structure.
D4 1PN velocity order (linear in G, second order in v): O(eps^4) in 00 and O(eps^3) in 0i with Phi_1, A, V_i, W_i
   (standard PPN gauge), giving the alpha1, alpha2, alpha3, zeta1 combinations.
D5 Extraction: the ten PPN parameters solved from the coefficient equations of D2-D4 (regimes S-fall, S-hold
   (moving-source limit and static), U).

Order (as tasked): g_00 to O(v^4), g_0i to O(v^3), g_ij to O(v^2).

## 5. The words (per parameter gamma, beta, xi, alpha1, alpha2, alpha3, zeta1-4; per regime)

Against two references: (R1) KM3's stored rows (gamma = beta = 1; alpha1 = -4 alpha_c; alpha2 = alpha_c (alpha_c -
c_2)/(2 c_2); alpha3 = zeta_i = xi = 0) and (R2) P13's FJ formulas under the L280 map.
- **MATCH**: the derived value equals the reference's value once the reference's constants are mapped onto the terms
  the action of record contains (an absent term maps to 0).
- **MISMATCH**: they differ, or the reference's formula is undefined (0/0 or 1/0) at the mapped constants; the
  difference is stated and the derived value graded against Cassini abs(gamma - 1) < 2.3e-5, LLR abs(alpha1) < 1e-4
  and abs(eta_N) < 4.4e-4, pulsars abs(alpha2) < 1.6e-9 (KM3's own bounds), plus abs(beta - 1) < 8e-5,
  abs(xi) < 4e-9, abs(alpha3) < 4e-20, abs(zeta1) < 2e-2 (Will 2014 Living Review table 4, printed, not re-derived).
- **NOT DERIVABLE (missing piece)**: the derived equations do not fix the parameter (free amplitude, no slow-motion
  limit, or a term the action lacks); the missing piece is named.

## 6. Lean (algebraic content only)

New library `PNX1` (own `[[lean_lib]]` block in `fable_independent_2026/lean_2026/lakefile.toml`; only that block
committed). 0 sorry, `#print axioms` standard only. Content: (L1) T^Q's two pieces vanish at Q = 1 (and the
K(Q) energy density sign); (L2) the extraction: the coefficient equations of D3/D4 (as derived, polynomial forms)
have the unique solution printed by D5; (L3) the FJ / BPS formulas' denominators at the action's mapped constants;
(L4) the regime-U alpha formulas as derived. MUTATE twin (predicted to FAIL, listed before the run): a wrong trace
coupling in the ij equation (coefficient 1 -> 2) must change gamma; K(Q)'s stress with Q(Q - 1) -> Q^2 must fail to
vanish at Q = 1; a nonzero lambda inserted where the action has none must change alpha2. No Lean build while another
lane's Lean build runs (`ps` check).

## 7. By-hand guess (before any number)

S-fall: the non-GR stress is zero, so the metric equation is Einstein's: gamma = beta = 1, xi = alpha1 = alpha2 =
alpha3 = zeta_i = 0, exactly. S-hold: the same ten values for moving sources; for a static held clock a non-PPN
Helmholtz term of relative size (mu_K r)^2 (gamma still 1). U: gamma = 1, beta = 1 + O(a0/g); alpha1 of order
-4 alpha_eff; alpha2 with khronometric lambda = beta = 0 is singular (no slow-motion limit, as D0PN1 found at c2 = 0)
unless K(Q) regularises it. Against R1/R2: gamma, beta MATCH; alpha1, alpha2 MISMATCH in formula (the action has no
alpha_c, c_2 or K_B; FJ's denominators vanish at c1 = c2 = c3 = 0), both derived values inside the bounds in S.

## 8. Outputs

`pnx1_derive.py` (+ `.out`, `.json`, MUTATE twin), Lean `fable_independent_2026/lean_2026/PNX1/*.lean`, `pnx1_build.out`,
`pnx1_axioms.out`, `pnx1_mutate*.out`, `DEPARTURES.md`, `RESULT.md`, `PNX1_SPINE_PATCH.md`.
