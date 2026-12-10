# FPC1 addendum A4 — the khronon charge's conservation at function level: RESULT

Lane FPC1, addendum A4, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled (none enters here). Criteria
`FROZEN_CRITERIA_A4.md`, committed alone first.

## Words

| target | word | Lean |
|---|---|---|
| C1 (1+1) | **PROVED** (hypotheses: Phi, xi, chi C^∞; rho_b, S W_Q, chameleon density arbitrary; no K ≠ 0 needed) | `xi_conservation_1p1`, `xi_conservation_1p1_doubled`, `xi_conservation_1p1'` |
| C2 (Phi source) | **PROVED** (same hypotheses), 1+1 and 3+1 | `phi_source_1p1`, `phi_source_1p1_doubled`, `phi_source_3p1` |
| C3 (3+1) | **PROVED** (same hypotheses) | `xi_conservation_3p1`, `xi_conservation_3p1_components` |
| C4 (SPINE3's gap) | **IDENTIFIED and PROVED**: one wrong jet partial | `spine3_residual`, `spine3_residual_f1`, `spine3_not_conservation` |

Statements (ZBS2's normalisation, L = (1/(2K))(-Phi_x^2 + (psi_x - chi_x)^2 + S W_Q + mu_K^2 psi^2) - rho_b Phi +
chameleon, psi = Phi - xi_t - |grad xi|^2/2, N = Lap(psi - chi)/K - mu_K^2 psi/K):

- C1: d_t N + d_x (xi_x N) + EL_xi[L] = 0 at every (t, x); with SPINE3's doubled Lagrangian,
  2 (d_t N + d_x (xi_x N)) + EL_xi[2L] = 0.
- C2: EL_Phi[L] = Lap Phi / K - rho_b - N (doubled: 2 (...)), so EL_Phi = 0 is Lap Phi = K (rho_b + N).
- C3: d_t N + d_1 (xi_1 N) + d_2 (xi_2 N) + d_3 (xi_3 N) + EL_xi[L3] = 0 at every (t, X), X in R^3.
- `zbs2_flux_eq`: ZBS2's flux dL/dxi_x - d_x dL/dxi_xx IS xi_x N.

## How ELxi is derived (not defined)

The Lagrangian is an explicit function of its jet point (`Lag1 : (S1 → ℝ) → ℝ`, 11 slots; `Lag3`, 25 slots). A jet
partial is DEFINED as `deriv` along one slot (`pd1`, `pd3`); its value comes from one `HasDerivAt` chain rule for the
whole Lagrangian along any curve of jet points (`hasDerivAt_Lag1`, `hasDerivAt_Lag3`), specialised to the unit slot
(`pd1_eq`, `pd3_eq`). Fields are functions of (t, x) (or (t, X)); partial derivatives are `deriv` along a line; the
composite psi is a function, and its chain rule (psi_x = Phi_x - xi_xt - xi_x xi_xx) is PROVED (`dx_psi`, `dI_psi3`),
not given. ELxi is assembled by the standard second-order formula from the partials evaluated along the fields.

Mixed partials: the second jets are the ordered partials (xi_xt = d_x d_t xi; in 3+1 all nine d_i d_j xi), and the
EL terms carry the order integration by parts gives (d_t d_x, d_j d_i). With that order the proof needs no symmetry
of mixed partials at all; for the other order `EL_order_free` shows the same expression, using `mixed_symm`, which is
DERIVED from Mathlib's `ContDiffAt.isSymmSndFDerivAt`. So no mixed-partial hypothesis anywhere: the word is PROVED,
not PARTIAL. Smoothness is carried as `ContDiff ℝ ∞` of the uncurried field; closure of smoothness under d_t, d_x,
d_i is proved (`Sm_dt`, `Sm_dx`, `Sm3_dT`, `Sm3_dI`).

Not vacuous: `f0` (Phi = t x, xi = t^2 x + t x^3, chi = x^2 + t) and `g0` (3+1: Phi = t X0,
xi = t^2 X1 + t X0^3 + X2, chi = X2^2 + t) meet every hypothesis, vary in t and in x (`f0_nontrivial`,
`g0_nontrivial`), and carry the identity (`f0_conservation`, `g0_conservation`).

## C4: why SPINE3's F1 stayed OPEN

SPINE3's `Carrier.lean` writes the doubled dL/dxi_x as `-(two * (kinv * (D 1 (D 1 xix) * (psix - D 1 chi))))`:
`D 1 (D 1 xix)` is xi_xxx. The derived partial (`pd_xix`) has xi_xx, since d psi_x / d xi_x = -xi_xx. (Its chain term
`- D 1 (dL_dq1 * xix)` for the mu_K^2 part is right.) Transcribed to functions, SPINE3's EL misses the conservation
law by exactly d_x[(psi_x - chi_x)(xi_xxx - xi_xx)]/K (`spine3_residual`; doubled: 2 kinv d_x[...], SPINE3 RESULT §4,
whose "(xi-only terms)" are the -xi_xt - xi_x xi_xx part of psi_x). On Phi = x, chi = 0, xi = x^2/2 the residual is
1/K at every point while the derived EL gives 0 (`spine3_not_conservation`). The 3+1 `dL3_dxix/y/z` carry the same
extra derivative (`D k (D 1 xix)` where d psi_k / d xi_x = -D k xix), by inspection, not run. So the charge, the
current and the identity were right; one jet partial was not. SPINE3's files are not edited (text-only note).

## Checks

- `fpc1_a4_axioms.out`: 95 theorems, each `[propext, Classical.choice, Quot.sound]`, no sorry-axiom line; no
  `sorry`, `axiom`, `native_decide`; targeted Mathlib imports only.
- Twins (`fpc1_a4_mutate.out`), each exits 1 at its final `ring`/`linear_combination`, every supporting lemma
  compiling: A4-M1 (J = -xi_x N), A4-M2 (factor 2 -> 1 with 2L), A4-M3 (psi = Phi - xi_t, Lagrangian, charge and flux
  rebuilt on it; residual d_x(xi_x N) ≠ 0).
- `fpc1_a4_check.py` (sympy's `euler_equations` on ZBS2's L5, chameleon and screen included): C1, C1 doubled, C2,
  C3 (3+1), C4 residual identity all 0; M1, M2, M3 non-zero (`fpc1_a4_check.out`).

## What this closes and what it does not

Closes: SPINE3's family F1 (OPEN) — the local conservation of the khronon charge in ZBS2's carrier, in its 1+1 and
3+1 non-relativistic reductions, is a theorem of the Lagrangian, with the record's flux J = xi_x N; and SPINE3's F2
(source identity) is re-proved at function level. Does not close: anything relativistic or cosmological. The FRW
dilution a^-3 of the charge (CHAIN link 8, P9) and the clock sector's zero stress on the expanding background stay
cited steps (QX17B, A1). The step from stationarity of the action to EL = 0 is ELV1's (S2b), not redone. kappa, 5.41
and L* are untouched; nothing here fixes any of them.


## ERRATUM 2026-12-10 (forward, append-only): the tilt sign of the C5 clock composite

Carl's decision (2026-12-10): `closure_2026_12_10/CARLS_DECISION_2026-12-10_ZBS2_TILT_SIGN_ERRATUM.md`. Nothing above is edited.

Addendum A4 took its composite from ZBS2; the C5 composite is psi = -ln Q = Phi - xi_t + |grad xi|^2/2 (QX17's Q with tau = t + xi; FPC1 A6 Part A),
not Phi - xi_t - |grad xi|^2/2. The tilt term of ZBS2's own criteria, -(1/2) Pi |grad xi|^2, was folded into psi with
the wrong sign in `zbs2_q1.py` (line 67 and the 3+1 `psi3`). With the corrected composite the khronon charge moves with
v = -grad xi (the leaf normal), its conservation law reads d_t N + div(-grad xi N) = 0, and a positive charge falls into
wells (Jeans scale mu_K). With the slipped composite a positive charge would repel itself. Form B's own reductions
(FLH1, JSS1, SMF1: theta_t + theta_x^2/2 + Phi) already carry the correct sign, and every dust dispersion on the
record is the attractive one. Source: `closure_2026_12_10/FPC1_first_principles_chain/RESULT_A6.md`, `FPC1_A6.lean`
(`dust_euler`, `xi_conservation_covariant`, `jeans_iff_sq_plus`). No graded number found depends on the sign. Changes
no gate word; kappa = 1/2, 5.41 and L* stay FITTED.

What stands here: every theorem of `FPC1_A4.lean` is a true identity of the Lagrangian as ZBS2 wrote it (C1 is the (s_t, s_q) = (-1, -1) case of A6's `xi_EL_general`). What changes: C1 and C3 are identities of the slipped Lagrangian and must not be read as the physical conservation law; the covariant statement is A6's `xi_conservation_covariant`. A4's twin A4-M1 (flux -xi_x N) fails for the slipped Lagrangian, as recorded, and is the correct flux for the covariant one. C4 (why SPINE3's jet proof left a residual) is unaffected.
