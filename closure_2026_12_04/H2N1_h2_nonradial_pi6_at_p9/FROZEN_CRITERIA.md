# H2N1 frozen criteria: G8b (H2) step 2, the Pi^6 blend's non-radial test, at P9 and at mu_K = 0

Committed ALONE, before any script or number of this lane. Departures go only in an append-only `DEPARTURES.md`, each
saying which numbers had been seen. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing. Cold dark energy is a gravitating field component, never a particle.

## 0. Inventory (done before this file)

- **Lane id free.** `ls closure_2026_12_03 closure_2026_12_04` shows no H2N1 folder; `git log --all --grep=H2N1` is
  empty. `git log --all -i --grep="non-radial"` and `--grep="Pi^6"` return only lanes that state the test as untested
  (BL3 5f66d85740 / 30cfe4a1cf, the PI6 case c526a4818b, the adoption 71e4014cd5, FBR1 a2cd0a4efd / 8b030c61a6).
  Nobody has run it.
- **The criterion (ARA2 `FROZEN_CRITERIA.md` line 60, checked verbatim):** "No gradient instability | PASSES iff the
  operator of every new field's constraint or wave equation is elliptic / has positive gradient energy on Minkowski,
  FRW and the static MOND background (for the constraint: strict convexity, i.e. d(x mu)/dx > 0 for all x > 0)."
  ARA3 G8 takes it as "as ARA2 rows H1-H3" (ARA3 `FROZEN_CRITERIA.md` line 46).
- **No frozen definition of step 2 exists.** The gate table (ARA3 `formB_full_gates/TABLE.md` line 49) names "a
  non-radial well-posedness test of the Pi^6 blend" without a definition; FBR1 A1 / A5 leave it open in the same words;
  the adoption file (`closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md`) says "Non-radial (l >= 1)
  modes are untested (BL3)". BL3's sense of "non-radial" is the NONLINEAR crossing of a non-spherical switch surface by
  the PN charge-velocity system (Kato theory, AC21 iter_1 T3). **This lane does not test that.** The definition below is
  this lane's own, written from the quoted H2 wording alone (a LINEAR positivity statement), and is labelled as such
  everywhere. The nonlinear non-spherical crossing question stays open after this lane whatever it finds.
- **Where the blend lives.** The adopted stiffness is F = gamma b^2 f(Pi / b), Pi = D.P, b = rho_DE, f from AC21
  iter_6 (`action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json`): f = 0 for q <= 0, f'' given as four
  exact rational polynomial pieces on (0, 1/2], (1/2, 5/8], (5/8, 9/10], (9/10, 1), f = q^2/2 for q >= 1.
- **The quadratic action.** V3X's PN L2 (`rebuild_2026_10_22/V3X_v3s_close_undecided/v3x_w4c_health.py` lines
  115-175, commit ee4210e959; FBR1 G8B_H2_AT_P9.md):
  `L2 = -|grad dphi|^2/2K - dXi1 div dP - rho_tau |grad dsig|^2/2 - dP.H.dP/2 - (gamma_L/2) Theta (div dP)^2 + mu_K^2 dXi1^2/2K`,
  `rho_tau = D.P - mu_K^2 Xi/K = D.P + rho_d`, `dXi1 = dphi - d_t dsig`, H the Hessian of W(K|P|) (eigenvalues K M_T,
  K M_L). In flat PN D.P = div P is linear in P, so the blend enters L2 ONLY as Theta = f''(q-bar), q-bar = Pi-bar / b
  (to be shown symbolically, S1 below). The raw adopted v3s form had Theta = Heaviside(q); V3X wrote Theta = 1 because
  D.P > 0 on its domain.
- **Expectation worked by hand before this file (not blind):** the plane-wave dispersion of L2 is expected to be
  Omega^2 = rho_tau (k^2 / chi - K) with chi = xi.(H + G xi xi^T)^-1.xi + mu_K^2 / K, G = gamma_L Theta (V3X's b0
  uniform form, FBR1 D2), so the principal coefficient is c^2 = rho_tau G K / (K + G mu_K^2) in every direction, and
  positivity reduces to f'' >= 0, rho_tau > 0, H >= K. If that holds the result is largely analytic; the lane says so.
  QX19 C5 / C9 recorded f'' >= 0 at 20001 points and f'' <= 6.24; this lane certifies it exactly.

## 1. The test (this lane's own definition of step 2)

For every background point x, every direction xi (|xi| = 1 and scaled), on both footings, at P9 (mu_K = 1e9 per Mpc,
graded) and at mu_K = 0 (information, superseded):

| id | graded quantity (every xi) | pass line |
|---|---|---|
| G1 | stiffness gradient energy gamma_L Theta (xi.dP)^2, Theta = f''(q) | Theta >= 0 at every point; and f'' >= 0 for EVERY real q, f'' > 0 for every q > 0, shown exactly (sympy real-root isolation on each piece, exact rationals) |
| G2 | P-constraint symbol S_P(xi) = H + G xi xi^T | lambda_min(S_P) > 0 for every xi (ellipticity of the dP constraint) |
| G3 | Xi-constraint symbol sigma_Xi(xi) = xi.S_P^-1.xi | > 0 for every xi != 0 (the Poisson symbol \|xi\|^2 is trivially > 0) |
| G4 | khronon gradient energy rho_tau \|xi\|^2 | rho_tau > 0 at every graded point (dust rho_d = 0, X3/V3X's worst case; rho_d >= 0 only raises it) |
| G5 | wave principal coefficient c^2(xi-hat) = lim Omega^2/\|xi\|^2 | c^2 > 0 in every direction at every graded point; and the full non-zero root Omega^2(xi) > 0 for every xi at mu_K = 0, and for every \|xi\| >= 10 mu_K at P9 |

- **Graded points** are those with q > 0 (the stiffness on). Points with q <= 0 (Minkowski everywhere; any soft-side
  point) carry Theta = 0 for the blend AND the raw max form alike: there the wave root has no \|xi\|^2 term (order 0,
  degenerate). They are LISTED with rho_tau and the order-0 root, G1-G3 are still graded there, and G4-G5 are reported
  as DEGENERATE (raw = blend), not graded under step 2. The blend differs from the raw max form only on 0 < q < 1.
- **Not graded here (stays the owner's question):** the long-wavelength Jeans branch FBR1 found at P9 (D2:
  omega^2 -> -rho_tau K below about mu_K). It comes from the mass term + mu_K^2 dXi1^2/2K, which has no gradient; H2's
  wording does not cover it. Negative Omega^2 at \|xi\| < 10 mu_K at P9 is reported, not graded.
- **Also not graded:** the tensor speed (a speed, G4's subject); the nonlinear non-spherical crossing (BL3's sense).

## 2. Backgrounds (each footing separately; canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2)

- **B1 Minkowski:** P = 0, q = 0, rho_tau = 0, M_T = M_L = 1. All points degenerate (q = 0); G1-G3 graded.
- **B2 FRW:** q = 2 (QX19 C4, Lean `frw_point`), Theta = 1, rho_tau = 2 b (dust 0), M = 1. One point, all directions.
- **B3 Solar System (FBR1's):** V3X's Route N background at (30, 48), L* = 24 pc, domain r in [1e-4, L*] r_M, built by
  V3X's own `background()` (copied into the lane with its source path; `v3x_solver.py` imported read-only), rho_tau =
  Sun's response + X3's Galactic phantom (lower / upper brackets as V3X). q = rho_tau / b with b = K rho_DE r_M / a0
  (K = 4 pi G, rho_DE = a0^2 / (kappa^2 c^2 G), SSG1 / CQB1 U1). Expected q >> 1 (Theta = 1, blend inert).
- **B4 lone Sun (static isolated MOND background with the blend live):** LSB1's solution (`closure_2026_11_30/
  LSB1_lone_sun_adopted_blend/lsb1_core.py`, c0ee97d0cb, imported read-only; continuation in b as `lsb1_run.py`),
  L* = 21.7 / 22.9 pc, s_out 1e6 pc, npd 1000. q = Z / Z_b passes through the layer (Pi < b beyond 2.77 / 1.89 kpc).
  M_T = 1 / (1 - |Y|), M_L = 1 / (1 - |Y|)^2. Units: L* lengths, K = 1, gamma_L = 1/2 (LSB1's field equation).
- **B5 galactic (isolated spherical galaxy), lane-built with LSB1's solver unchanged:** a uniform ball of 5e10 M_sun,
  R = 3 kpc (LSB1's tanh edge), s_out 1e9 pc, npd 500 and 1000 (the two must agree on Z to 1e-3 where graded), so that
  the layer (expected near 1 Mpc) lies inside. If its Newton error exceeds 1e-9 at both npd, B5 is NOT BUILT.
- **Point values (reported):** X3's Galactic phantom at the Sun and its box minimum (q from the same b).

Constants at P9: mu_K = 1e9 / (3.0857e22 m); in B3 units mu = mu_K r_M; in B4 / B5 units mu = mu_K L*.

## 3. Two routes that must agree

- **Route (i), symbolic (sympy), `h2n1_symbol.py`:**
  - S1: L2 derived from V3X's PN Lagrangian with the stiffness replaced by a GENERIC F(div P): the result equals L2s with
    gamma_L -> F''(Pi-bar) (EL residuals 0); with F = gamma Pi^2/2 it equals V3X's L2s exactly (K2a).
  - S2: plane-wave determinant of the 5-field L2 with H = diag(h1, h2, h3), general xi, G, mu, rho: the non-zero root is
    Omega^2 = rho (k^2 / chi - K), chi = xi.(H + G xi xi^T)^-1.xi + mu^2 / K (residual 0).
  - S3: principal limit c^2 = rho G K / (K + G mu^2) for every xi-hat; Sherman-Morrison for S_P^-1; the reduction of
    G1-G5 to the inequalities I1 K > 0, I2 gamma_L > 0, I3 f'' >= 0 (> 0 for q > 0), I4 h_i >= K (W convex, M >= 1),
    I5 rho_tau > 0, I6 mu^2 >= 0.
  - S4: exact convexity of the blend (G1's exact line), the minimum of f'' on each piece, max f''.
- **Route (ii), numerical, `h2n1_numeric.py`:**
  - (a) pointwise: at every background node (B3: every 6th radial x every 3rd angular node as V3X; B4, B5: every node of
    the graded domain), 2000 Fibonacci directions, the 5-field plane-wave matrix of L2 built by hand in numpy (not from
    route (i)'s closed form), its roots Omega^2 found as a matrix-pencil eigenvalue problem at \|xi\| = 1e2, 1e4, 1e6
    times 1/r; c^2 estimated from the largest \|xi\|; lambda_min(S_P) and sigma_Xi by direct eigen / solve. Agreement
    with route (i): max relative difference of Omega^2 <= 1e-6 at every evaluated point (where \|Omega^2\| is not below
    1e-12 of its scale).
  - (b) per angular order l = 0..8 (graded l = 1..8), on B3 (both brackets), B4 and B5 (brackets M_lo = min M_T,
    M_hi = max M_L over the domain; rho exact), V3X's finite-volume radial operators (`tridiag`, copied with source
    path) generalised to a per-cell Theta_i:
    - khronon gradient form A-hat_l (rho_tau-weighted): lambda_min > 0;
    - gradient operator V_l = (M - 1) L-hat_l^-1 + diag(gamma_L Theta_i) at mu_K = 0: lambda_min > 0 and
      >= gamma_L min Theta (1 - 1e-12);
    - the omega^2 spectrum at mu_K = 0 (V x = omega^2 A^-1 x): every omega^2 > 0;
    - at P9 (reported, not graded): the spectrum with V_l(P9) = (Y + mu^2/K)^-1 - K L-hat^-1, Y^-1 = K M L-hat^-1 + G;
      the count of negative omega^2, the most negative, and whether it is bounded on the ladder (a mass branch) or
      grows like the grid's k_max^2 (a gradient instability; this WOULD be graded as STEP 2 FAILS).
    - Domains: B3 [1e-4, L*] r_M (V3X's); B4 [1e-2, 1e4] L*; B5 [1, 1e6] L*.
  - Ladder: nd = 16, 20, 24 cells per decade; the 20 -> 24 change of each smallest eigenvalue (lambda_min(A-hat_l),
    lambda_min(V_l), lowest omega^2 at mu_K = 0) < 5 % for every l, bracket, background and footing. Precision: mpmath
    30 vs 40 digits on the l = 1 and l = 8 cases at nd 16, <= 1e-10 relative.

## 4. Calibration (before the non-radial result is looked at)

- **K1:** the lane's own per-l code, at Theta = f''(q) on B3 at mu_K = 0, reproduces FBR1's radial result
  (`closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_h2_ladder.out`): min omega^2 2.8332522e-5 / 2.2656666e-5, min eig
  A-hat 1.01252e-10 / 7.07685e-11, min eig V-hat 193409.598292 / 233737.099866, the nd16 lowest omega^2 by l = 0-4 and
  bracket, every omega^2 > 0, both matrices positive definite, and the 20 -> 24 ladder change 0.02313 / 0.023, each to
  its printed digits or within 1 %.
- **K2:** with the Pi^6 term off (f = q^2/2 everywhere, Theta = 1) the non-radial principal symbol reduces to the
  record's v3s expression: Omega^2 = rho |xi|^2 (gamma_L + 1/(xi.H^-1.xi)) - K rho (V3X W4c-c-sym) at mu_K = 0, and
  FBR1 D2's uniform form rho (k^2/chi - K) with mu_K (residual 0).
- **K3:** V3X's uniform-ball known answer (rho = 1, M = 2, gamma = 0.5: omega^2 = rho (M - 1) + rho gamma lambda_h) to
  <= 1e-25 with Theta_i = 1, and to the same with a variable Theta_i built as gamma_i = 0.5 constant through the array
  path (checks the generalised code).
- If K1, K2 or K3 fails: **NOT DECIDED (CALIBRATION)** on that footing.

## 5. Twins that must bite

- **TW1 (record's no-screen mutation):** V3X's noscreen background (Route N at Lambda = 0, gamma_L -> 0), run through the
  lane's per-l code at l = 0-4: must show omega^2 < 0 and rho_tau < 0, as `fbr1_h2_ladder_MUTATE_noscreen.out`
  (min omega^2 -0.14744782 / -0.059234171). Must be FLAGGED by the lane's grading code.
- **TW2 (wrong-sign Pi^6 coefficient):** Theta -> -f''(q) (a concave blend) on B4's layer: G1 and G5 must be flagged
  (c^2 < 0), and the per-l spectrum must show negative omega^2 whose magnitude grows with the ladder (a gradient
  instability). The algebra (S3) says it should bite; if it does not, the grading code is broken and the word is NOT
  DECIDED (CALIBRATION).
- **TW3 (algebraic):** h_i < K (a non-convex W) gives a negative full root Omega^2 at mu_K = 0 for some xi: exhibited
  as a counter-instance (route (i) and Lean).

## 6. Lean certificate (Mathlib), `H2N1.lean` and `H2N1_MUTATE.lean`

- Over the reals: (L1) S_P(xi) positive definite under I1, I4, G >= 0; (L2) xi.S_P^-1.xi > 0 written as
  qH / (1 + G qH) > 0; (L3) c^2 = rho G K / (K + G mu^2) > 0 under I1, I5, G > 0, mu^2 >= 0; (L4) at mu = 0 the full root
  rho (k^2 (1 + G qH) / qH - K) > 0 for every xi != 0 under I1, I4, I5, G > 0 (and >= 0 at G = 0); (L5) f'' = A q^4 > 0 on
  the first piece for q != 0 with A = 734183424/8922115; exact-rational instances of L3 / L4 at the worst background
  point found on each footing; counter-instances for G < 0 (TW2) and h < K (TW3).
- `H2N1_MUTATE.lean`: L4 with the hypothesis G > 0 replaced by nothing (sign free) and L1 with h_i >= K dropped must
  FAIL to compile.
- Compile exactly as `closure_2026_12_03/KFP1_kappa_half_formula_chain/lean_run.txt`: `lake env lean <relative path>`
  from `fable_independent_2026/lean_2026`, nothing in that project edited, no `lake update` / `lake clean`.
  `lean_run.txt` holds the commands, the sha256 of each .lean file and the full output.
- **What Lean certifies:** the implication from the background inequalities I1-I6 to positivity (certified under the
  stated hypotheses). **What it does not:** that I3 holds on pieces 2-4 of f'' (that is route (i)'s exact sympy
  isolation) or that I4 / I5 hold on the backgrounds (that rests on the numerical evaluation).

## 7. Words (per footing, at P9; the mu_K = 0 row is information)

- **STEP 2 MET:** G1-G5 hold at every graded point and direction on B1-B5 (B1 by G1-G3 only, its points being
  degenerate), routes (i) and (ii) agree, the ladder and precision lines hold, K1-K3 pass and TW1-TW2 bite.
- **STEP 2 FAILS:** a direction and background point with negative gradient energy (G1, G4 at a graded point, G5) or a
  lost ellipticity (G2, G3); given with the growth rate and wavelength. A per-l negative branch that grows with the
  ladder is a FAIL.
- **NOT DECIDED (reason):** CALIBRATION (K1-K3, or a twin that does not bite), CONVERGENCE (ladder / precision /
  route agreement), or BACKGROUND (B3, B4 or B5 not built).
- If STEP 2 MET on both footings: under FBR1's rule (A1 / A5: step 1 and step 2 both met) G8b would then read as the
  two steps met; G8 stays FAILS (G8c, H3, the owner's decision). **This lane changes no word in the gate table**; the
  coordinating session and the owner decide what is recorded. The Jeans branch stays the owner's question.

## 8. Compute and rules

- At most 2 processes, `nice -n 10`, one thread each; per-case results checkpointed to `ckpt/` (JSON per case) so a
  killed run resumes; > 50 GB free on / checked before each run.
- Work only in this folder; record code imported read-only; commits with explicit paths only; nothing pushed.
