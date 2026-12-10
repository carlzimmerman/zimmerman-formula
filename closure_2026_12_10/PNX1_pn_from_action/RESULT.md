# PNX1 RESULT — form B's post-Newtonian field equations from its own action

Lane PNX1, 2026-12-10. Criteria `FROZEN_CRITERIA.md` (origin b0ff7f41e7, committed alone first); departures
`DEPARTURES.md` (D1-D6). Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED. Footings never pooled: no PN parameter below depends on the footing
(a0 enters only regime U's alpha_eff, which is GR there anyway). Cold dark energy is a gravitating field component.

## Words

| parameter | screened regime S-fall (derived) | KM3 row | P13 (FJ under L280's map) | word |
|---|---|---|---|---|
| gamma | 1 | 1 | — | **MATCH** |
| beta | 1 | 1 | — | **MATCH** |
| xi, zeta2, zeta3, zeta4 | 0 | 0 (documentary) | — | **MATCH** (derived here) |
| zeta1, alpha3 | 0 | 0 (documentary) | — | **MATCH** (from "the S-fall equations are Einstein's"; not separately computed, D1) |
| alpha1 | 0 | -4 alpha_c | -4 c14 | **MATCH**. Details below the table. |
| alpha2 | 0 | alpha_c (alpha_c - c_2)/(2 c_2) | alpha2closed(c14, c2) | **MISMATCH (formula)**. Details below the table. |

alpha1: the derived value 0 equals -4 alpha_c and -4 c14 at the action's c14 = 0. P13's raw FJ form is 0/0 at
K_B = 0, but K_B drops out for the khronon (derived), so the reduced -4 c14 is the right formula. KM3's nonzero
window is not the action's: its rows differ from 0 by at most 1.3e-8. The LLR bound is 1e-4.

alpha2: both reference formulas are 0/0 at the action's c2 = lambda = 0. Separately, for the record's
(alpha_c, c_2) parametrisation, the derived khronon alpha2 is `alpha2closed` (the FJ form), **not** the BPS form
KM3 used. The two differ by c14^2 (c14 + 3 c2)/(2 c2 (2 - c14)). KM3's rows differ from the derived 0 by at most
1.6e-9, the pulsar bound's edge. The derived 0 passes.

Other regimes (each printed in `pnx1_derive.out`):
- **U, unscreened, clock free.** The law enters as alpha_eff a^2. Its radial and transverse Hessians are
  2/(1 + u)^2 and 2/(1 + u), with u = g/a0. The result is GR exactly: G_N = G, gamma = 1, alpha1 = alpha2 = 0.
  With lambda = beta_kh = 0 in the action, the khronon's own equation makes the clock fall. Its tilt is
  u^z ~ U / v_z (chi amplitude rho / (k^3 v_z)), its acceleration vanishes, and the law is not seen. This matches
  D0PN1's 1/v finding at c2 = 0 and the record's falling-clock / standing-clock split (rule 6).
- **S-hold and U-hold, moving source, clock held in the cosmic frame (chi = 0 imposed).** INCONSISTENT.
  **NOT DERIVABLE.** The missing piece is the force that holds the clock: the P-sector's khronon current, or
  rule 6's standing clock. It is not in any equation solved here.
- **S-hold, static.** gamma = 1 (from the traceless xy equation). The 00 equation becomes
  LapU + mu_K^2 U = -4 pi rho: a Helmholtz potential, not of PPN form. Sizes, printed beside and not graded:
  - at mu_K = 198/Mpc: (mu_K r)^2 = 9e-19 at 1 AU; constant anomalous acceleration G M mu_K^2/2 = 2.7e-21 m/s^2;
  - at the BBN edge mu_K = 8.9e6/Mpc: (mu_K r)^2 = 1.9e-9 at 1 AU and 1.7e-7 at Saturn; G M mu_K^2/2 = 5.5e-12 m/s^2.

  The last number would need a planetary-ephemeris check if the Solar clock were held at that mu_K (follow-up flag,
  not graded).

By-hand guess (criteria section 7):
- right on gamma, beta, the zeros, S-fall and the formula mismatches;
- wrong on regime U: the guess said alpha1 ~ -4 alpha_eff and alpha2 singular. The free clock falls instead and
  gives GR.
- not anticipated: the held clock's inconsistency for moving sources.

## The action (criteria section 2)

Form (A), QX17 RESULT.md:21 (= FINAL_THEORY_2026_11_07.md:17-25 with the Legendre misprint corrected; STANDING.md:84
names it the law's action):

    sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q - 1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P } + L_m

It has **no** c1, c2, c3 aether kinetic term (khronometric beta = lambda = 0). It has **no** constant alpha_c a^2
term: the law's J(Y) is the only a^2 dependence. KM3's (alpha_c, c_2) window (L340's C-H/K track) and P13's K_B
(L280's "clock host" pipeline) are constants of other parametrisations. They map to 0 in form B's action.

## What was derived (`pnx1_derive.py`, sympy; `pnx1_derive.out`, `pnx1.json`)

- **D1.** sqrt(-g) L_K, with L_K = mu_K^2 (Q - 1)^2/(2K), was varied in the inverse metric on a general
  Lorentzian metric. Result: T^Q_mn = g_mn L_K + Q L_K' n_m n_n, equal to QX17 (E4) (PASS). Both pieces vanish at
  Q = 1, and Q = 1 solves the clock's own equation (charge L_K'(1) = 0). In S-fall (P-sector screened by P14, clock
  free) the action's non-GR stress is identically zero, so **the PN field equations are Einstein's, term by term.**
- **D2.** Linear moving-source theory. The quadratic action comes from sqrt(-g) R, computed from the metric's own
  Christoffel symbols. The source is one Fourier mode moving at v in the clock frame, in PPN gauge; this is
  D0PN1's machinery. The khronon enters as u_mu = -d_mu tau / Q, tau = t + chi.
  - Controls: GR (1, 1, 0, 0) PASS. Einstein-aether at three rational points equals Foster-Jacobson's (3), (10),
    (11): PASS.
  - Khronometric check: alpha1 = BPS's 4(alpha - 2 beta)/(beta - 1) at three points, PASS. At c13 = 0:
    G_N/G = 2/(2 - c14), gamma = 1, alpha1 = -4 c14, alpha2 = c14 (c14 (1 + 2 c2) - c2)/(c2 (2 - c14)) =
    DRV1's `alpha2closed`. K_B drops out under L280's map.
- **D3.** Nonlinear static 1PN. The ansatz g_00 = -1 + 2U + [-2 beta U^2 - 2 xi Phi_W + k2 Phi_2 + k3 Phi_3 +
  k4 Phi_4], g_ij = (1 + 2 gamma U) delta_ij, with a perfect fluid (rho, Pi, p), goes into the metric equation.
  The Ricci tensor is computed from the metric by sympy, at O(eps^4) in 00 and O(eps^2) in ij, with Poisson
  substituted.
  - xy: (1 - gamma) d_x d_y U = 0.
  - 00, O(eps^4) coefficients:
    - |grad U|^2: 2 beta - gamma - 1;
    - Whitehead: xi;
    - p: 2 pi k4 - 12 pi;
    - rho U: 2 pi k2 - 8 pi (beta + gamma - 1);
    - rho Pi: 2 pi k3 - 4 pi.
  - Unique solution: gamma = beta = 1, xi = 0, (k2, k3, k4) = (4, 2, 6). Will's map then gives
    zeta2 = zeta3 = zeta4 = 0.
- **D2's MUTATE** (lambda = 1/3 inserted): alpha1, alpha2 become nonzero in S-fall (-8 m_K^2/k^2, ...) and in U.
  So the zeros rest on the action having no lambda term.

## Lean (library `PNX1`, `fable_independent_2026/lean_2026/PNX1/`)

| module | theorems |
|---|---|
| Stress | `LK_hasDeriv`, `TQ_zero_at_one`, `rhoQ_formula` (n.n T = (mu^2/2K)(Q^2 - 1), QX17 K5), `charge_zero_at_one` |
| Extract | `static_ppn_unique` (D3's six coefficient equations iff gamma = beta = 1, xi = 0, k = (4, 2, 6)), `zetas_zero`, `xx_consistent`, `khronon_alpha2_eq_closed` (D2's alpha2 = `DRV1.alpha2closed`), `khronon_vs_km3` (minus KM3's BPS form = `DRV1.alpha2_bps_vs_fj`'s difference), `fj_undefined_at_action`, `derived_zero_at_c14_zero`, `km3_edge_bounds` |

Build and checks:
- `lake build PNX1`: exit 0, 20.1 s, peak RSS 5.90 GB (`pnx1_build.out`).
- 12/12 axioms standard (`pnx1_axioms.out`); 0 sorry.
- MUTATE twin `PNX1_MUTATE.lean`: exit 1, every mutant fails (`pnx1_mutate_lean.out`):
  - M1: T^Q with Q^2 vanishes at 1;
  - M2: trace coupling 2 consistent at gamma = 1;
  - M3: alpha2 at (1/10, 1/3) = 0;
  - M4: gamma = 2 solves xy.
- Sympy MUTATE (`pnx1_derive_MUTATE.out`): all three bite. Prediction D5 was wrong on one point: M3 also bites in
  S-fall, through mu_K (D6).
- The variation itself is sympy, not Lean: Mathlib has no Lorentzian curvature of a general metric. The coefficient
  equations enter Lean as their derived polynomial forms.

## What changes in the spine (patch: `PNX1_SPINE_PATCH.md`)

- **S12d** stays **PROVED (PARTIAL)**. The residual narrows. The PN field equations of form B's own covariant
  action (A) are now derived by sympy, with no ADM split assumed, to the order PPN needs:
  - static nonlinear: gamma, beta, xi, zeta2-4;
  - moving linear: alpha1, alpha2.

  PNX1 also shows that action (A) contains no alpha_c a^2 or c2 term. A2's KM3 density is a member of the
  khronometric family that reduces to GR at alpha_c = 0 with beta = 1 for all alpha_c, so A2's beta survives.
  The residual is then:
  - the variation is sympy, not Lean;
  - zeta1 and alpha3 rest on "the equations are Einstein's" plus GR's literature PPN;
  - the held-clock moving case is NOT DERIVABLE (missing: the holding force);
  - the screen's P-sector decoupling is P14 (radius form).
- **S12c** stays **PROVED**. alpha1 and alpha2 no longer need P13: D2 derives them for the khronon (FJ control),
  and they vanish at form B's constants.
- **P13** shrinks to c_T only: Jacobson's c_T^2 = 1/(1 - c13). PNX1 did not compute the tensor sector.
- **Counts unchanged** (A2's: 34 rows; 26 PROVED, 5 PROVED (PARTIAL), 2 POSTULATE, 1 POSTULATE-FITTED).

## Files

- `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `RESULT.md`, `PNX1_SPINE_PATCH.md`
- `pnx1_derive.py` (+ `.out`, `pnx1.json`; MUTATE: `pnx1_derive_MUTATE.out`, `pnx1_MUTATE.json`)
- `pnx1_build.out`, `pnx1_axioms.out`, `pnx1_mutate_lean.out`
- Lean: `PNX1.lean`, `PNX1/Stress.lean`, `PNX1/Extract.lean`, `PNX1_Axioms.lean`, `PNX1_MUTATE.lean`, plus the
  `[[lean_lib]] PNX1` lakefile block.
