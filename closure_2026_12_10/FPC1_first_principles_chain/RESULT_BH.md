# FPC1 A8 (BH) RESULT — the black-hole sector added to the closed chain

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. Criteria `FROZEN_CRITERIA_BH.md` (committed alone first).

## Word

**BLACK-HOLE SECTOR ADDED (CONDITIONAL).** `FPC1_BH.lean` (namespace `FPC1BH`) compiles; 61 declarations, axioms
propext / Classical.choice / Quot.sound only, 0 sorryAx, no `sorry` / `axiom` / `native_decide`, 0 errors or warnings
(`fpc1_bh_axioms.out`). B1 `BHPremises`, B2 `closed_chain_bh`, B3 the clock branches, B4 `bh_consistent` (each
footing), B5 three twins fail on the planted claim (`fpc1_bh_mutate.out`). CONDITIONAL: true given the ledger below.

`closed_chain_bh P B : (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) ∧
BHHolds P B`, the first conjunct is `closed_chain P` unaltered; `BHHolds P B = FieldHolds B ∧ HorizonHolds B ∧
ClockBHHolds B ∧ OpticsHolds B ∧ FarHolds B ∧ BHR1Holds P ∧ BranchHolds P`.

## The black-hole block (each line: its Lean name)

- j1 = (a0/K) d/dx[x - ln(1 + x)](0) = 0. `BHPremises.j1_zero` (BHS1 `lawJ_deriv_zero`)
- From the cited reduced equations r F' + F - 1 + Lambda r^2 = 0, N = F (F = e^{-2B}, N = e^{2A}) and the mass read at one
  radius: F = N = f = 1 - 2m/r - Lambda r^2/3 on r > 0, m = G M/c^2. `BHPremises.sds_of_fe` (DERIVED in Lean: the
  quantity r F - r + Lambda r^3/3 has derivative 0 on (0, inf), so it is -2m)
- r f' + f - 1 + Lambda r^2 = 0. `FieldHolds` (BHS1 `f_hasDeriv`, `hamiltonian`)
- N = 0 iff f = 0 (every Lambda); at Lambda = 0: N(2m) = 0 and N(r) = 0 iff r = 2m. `HorizonHolds`, `f_zero_iff`
  (BHS1 `killing_horizon`; uniqueness via `sound_horizon_unique` at c_s = 1)
- Sound horizon, Lambda = 0: N(r) = 1 - c_s^2 iff r = 2m/c_s^2. `HorizonHolds` (BHS1 `sound_horizon`, `sound_horizon_unique`)
- On the exterior (r > 0, f > 0): Q = 1, u_t = -q/Q = -1, u_t != 0 (no universal horizon), psi = -ln Q = 0, cold
  density mu^2 (Q - 1)/K = 0 and charge flux (mu^2/K) r^2 h' e^{A-B} (1/Q - 1) = 0 for every mu; h'^2 = (1 - f)/f^2;
  the Painleve tilt sqrt(1 - f)/f has Q = 1. `ClockBHHolds`, `tilt_sq`, `Qc_one` (BHS1 `ut_ne_zero`,
  `one_sub_f_nonneg`, `pg_norm`)
- Lambda = 0: b^2 = r^2/N has derivative r^2 (2r - 6m)/(r - 2m)^2 on r > 2m, zero iff r = 3m (photon sphere);
  b^2(3m) = 27 m^2, b_c = 3 sqrt 3 m; b_c minus Schwarzschild's (lapse 1 - 2m/r) = 0. `OpticsHolds`, `photon_crit`,
  `bsq_eq` (BHS1 `photon_sphere_numerator`, `shadow_b2`, `shadow_b`)
- G M/r_M^2 = a0, r_M^2 = G M/a0 at the chain's G and a0; a0 = DRV1's a0 on P's footing. `FarHolds` (BHS1 `rM_unit`,
  `rM_sq`; FPC1 `a0_eq`)
- BHR1 at the chain's G, a0: r_M^2/r_infl^2 = sigma^4/(G M a0) with r_infl = G M/sigma^2; King's weight in form B
  = W_King g/(a0 + g) = W_King/(1 + a0 R/(2 sigma^2)), = W_King at a0 = 0; Eddington balance M = f k sigma^4/(pi G^2);
  (r_infl/r_M)^2 = f k a0/(pi G) on it. `BHR1Holds` (BHR1 `Q_eq`, `weight_formB`, `weight_formB_R`, `weight_newton`,
  `M_sigma_of_balance`, `rinfl_over_rM_sq`)
- B3 (weak field, A6's covariant composite psi = Phi - xi_t + xi_x^2/2, K = the action's K). `BranchHolds`:
  - falling (psi = 0 identically, i.e. xi_t = Phi + xi_x^2/2, `falling_iff_HJ`): for EVERY mu_K the stiffness part
    -mu_K^2 psi/K of N is 0; psi_x = 0 and psi_xx = 0 (the gradient that feeds the law vanishes); N = -chi_xx/K (no
    clock part); v = -xi_x; v_t + v v_x = -Phi_x (free fall). `falling_branch`, `falling_cold_absent`, `falling_law_off`
  - standing (xi_x = 0, xi_t = -C): psi = Phi + C, v = 0, stiffness part = -mu_K^2 (Phi + C)/K. `held_branch`
  - no third static option: falling or held, law on (psi_x != 0 somewhere) and cold term absent (stiffness part 0
    everywhere) imply mu_K = 0; on a held clock with the law on, cold absent iff mu_K = 0. `no_third_static_option`,
    `held_cold_iff`; A5 `L5_cold_iff_muK_zero` for P's sphere and P's mu_K = 0 (`ND_premises_muK_zero`)
  - non-vacuous: falling witness Phi = -x^2/2, xi = x^2/2 (xi_x^2 = -2 Phi, the weak-field Painleve tilt); held
    witness Phi = x with the law on. `branches_nonvacuous`
- B4: `bh_consistent f : ∃ P B, P.footing = f`, `closed_chain_bh_nonvacuous` (A7's witness plus the stealth hole of
  mass 1 at Lambda = 0; placeholder numbers, not data).

## New premise ledger (`fpc1_bh_premises.out`; `BHPremises` 18 fields + `StealthEqs` 2 nested)

| type | fields | n |
|---|---|---|
| PRINCIPLE | a0 (the law's scale at the hole), Λ (Einstein's Lambda) | 2 |
| RULE | q_one (clock at rest at infinity, E = 1, BHS1 D7); falling (Q = 1 on the exterior: the falling branch) | 2 |
| MEASURED | Mbh (the hole's mass), G, mass_at (the Hamiltonian constraint's integration constant is 2 G M/c^2) | 3 |
| CITED STEP | j1, j1_law (J's linear coefficient is the law's, BHS1 D5 / D6); fe (`StealthEqs`: hamiltonian, lapse — the reduced EL of action (A) on the falling clock at j1 = 0, sympy) | 3 (+2 nested) |
| EXISTENCE / REGULARITY | Mbh_pos, Λ_nonneg (positivity); G_tie, a0_tie (ties to P); Frad, Nlap, q, hp (the solution's functions) | 8 |

Totals with A7's 82: PRINCIPLE 17, RULE 4, MEASURED 11, CITED STEP 7, EXISTENCE / REGULARITY 63 (102 fields).

## What stays outside

- The variation of action (A) to the reduced equations (sympy, `bhs1_derive.py`) and the stealth residual formulas
  (in `StealthEqs`'s docstring, not fields); that the clock equation is "charge flux constant" (BHS1 4e) is cited, the
  Lean proves only that the flux is 0. Uniqueness of the hole (a Birkhoff statement for (A)) is not claimed.
- The join of the falling clock near the hole to the held clock in the law zone (BHS1 4d, OPEN); the C != 0 accreting
  branch; strong-field perturbations (BHS1 5c); the clock-mode speed c_0 = 0 (HLT1, cited by BHS1).
- Lambda is not tied to A7's Einstein background; the horizon, photon-sphere and sound-horizon locations are at
  Lambda = 0 (BHS1's scope). The weak-field carrier of B3 and the hole's clock are linked by psi = -ln Q (A6 Part A,
  sympy), not by a Lean map.
- All data rows (EHT, M-sigma, dormant holes, BHR1's grades) and the gate card.

## Fixed paragraph

The hole is Schwarzschild-de Sitter on the falling clock by a cited (sympy) reduction, not by a Lean derivation of
the field equations. On that clock the law is off. How the falling clock near the hole joins the held clock where the
law acts is OPEN (BHS1, and the same missing piece as the held clock of the post-Newtonian lane). The black-hole data
rows are consistency rows with no form-B-only signal, and BHR1's low-sigma row stays in tension as that lane graded
it. kappa = 1/2, 5.41 and L* stay FITTED. The data comparison is outside the Lean.

## Twins (`fpc1_bh_mutate.out`, each exit 1)

- B-M1 (photon sphere at 2M, `photon_crit`'s proof with 3m -> 2m): unsolved goal -8 m^3 = 0; linarith fails.
- B-M2 (falling clock with a non-zero stiffness charge at mu_K != 0): linarith fails on -(mu^2 0/K) = 0.
- B-M3 (`BHPremises` without `fe`, Killing horizon and master concluded): unsolved goal r F' + F - 1 + Lambda r^2 = 0
  for arbitrary F; lapse not provable.

## Reproduction

`bash build_bh.sh <temp dir>`: builds FPC1, A1, A2, A5, A6, CLOSED, BHS1.Stealth / Horizons / FarZone (unedited, root
`fable_independent_2026/lean_2026`), BHR1 (unedited) and FPC1_BH into the temp dir (lean binary called directly,
LEAN_PATH = temp dir + lake's path, LEAN_NUM_THREADS=2), writes `fpc1_bh_axioms.out`, `fpc1_bh_premises.out` and
runs the twins into `fpc1_bh_mutate.out`. No ChainCert, no bare Mathlib, `lakefile.toml` untouched.
