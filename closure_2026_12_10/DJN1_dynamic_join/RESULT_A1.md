**DJN1 A1 words: JOIN EQUATIONS PROVED. CLOCK-TIME STIFFNESS = TIME-ONLY SWITCH (PROVED on held zones; the record's
closure of time-only switches CITED).**

# DJN1 addendum A1 RESULT: the join's equation of motion, energy law, supply bound and a clock-time stiffness

2026-12-10. Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A1.md` (18059a0b7e, committed alone first).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled.
The cold component is cold dark energy.

Files: `DJN1_A1.lean` (namespace DJN1A1, imports `DJN1` and `Mathlib.Analysis.Calculus.Deriv.Inv`; 38 declarations,
exit 0, no errors or warnings); `djn1_a1_axioms.out` (all 38 [propext, Classical.choice, Quot.sound]; 0 axiom lines
with sorryAx; no sorry / axiom / native_decide in the source); `mutate/DJN1_A1_MUTATE_M1..M4.lean` (each exit 1 on its
planted claim, `djn1_a1_mutate.out`); `build_djn1_a1.sh <temp dir>` (rebuilds FPC1_A6, DJN1, DJN1_A1 from source);
`djn1_a1_check.py` -> `.out` (sympy: every residual 0); `djn1_a1_numbers.py` -> `.out`, `.json`,
`djn1_a1_numbers_MUTATE.out`.

## Conventions and hypotheses

L = -rho S - K rho^2/(2 m(theta)) + P d_x S - W(P) - Phi_x^2/(2K) - rho_b Phi (`Lm`), the criteria's convention:
one symbol K = 4 pi G. DJN1's jets, fields and EL expressions are reused unchanged (ELth includes the slot derivative
in theta itself). Bridge: `Lm_const_eq` (K = 4 pi G): at m = mu^2 constant, `Lm` IS DJN1's `Lrec`; `bridge_EL`: the
four EL expressions coincide. Standing hypotheses wherever the Lagrangian is differentiated: m nowhere zero and
differentiable (m' = m1), W differentiable (W' = W1), rho, P, Phi, theta smooth (`SmF`). v = theta_x, N = rho + P_x.

## What is proved (name: plain words; extra hypotheses)

- `EL_rho_m`, `EL_P_m`, `EL_Phi_m`: EL_rho = -S - K rho/m(theta); EL_P = S_x - W'(P); EL_Phi = Phi_xx/K - (rho_b + N).
- **T1** `EL_theta_m`: EL_theta = N_t + (N v)_x + K rho^2 m'(theta)/(2 m(theta)^2), derived from the jet slots.
  `lock_m` (K != 0, EL_rho at the event): rho = -(m(theta)/K) S. `charge_source` (also EL_theta at the event):
  N_t + (N v)_x = -m'(theta) S^2/(2K). `charge_conserved_iff`: conserved there iff m'(theta) = 0 or S = 0.
- **T2** `lock_grad_m` (K != 0, EL_rho near the event along x): rho_x = -(m/K) S_x - (m'(theta) v/K) S.
  `held_theta_const` (v = 0 on an open box): theta takes one value across the box at each time, so m(theta) does.
  `held_lock_m` (v = 0 and EL_rho on an open set): rho_x = -(m(theta)/K) Phi_x there. A clock-time stiffness is
  therefore a time-only switch on a held zone.
- **T3** `energy_identity` (rho_b smooth as well): with H, F as frozen (`Hd`, `Fd`),
  H_t + F_x = Phi d_t rho_b - (EL_theta theta_t + EL_rho rho_t + EL_P P_t + EL_Phi Phi_t) for all smooth fields
  (proved by the chain rule, `FPC1A6.mixed_symm` for theta, P, Phi, and `ring`). `energy_on_shell`: on shell
  H_t + F_x = Phi d_t rho_b, for constant and clock-time stiffness alike: no outlet; the only source is the baryons'
  changing density.
- **T4** `eom` (W1 differentiable, W'' = W2; K != 0; EL_P near the event along x; EL_Phi at the event):
  d_x(v_t + v v_x) = -K (rho_b + rho) + (W''(P) - K) P_x, any motion.
  `eom_linear` (W'(P) = K P): d_x(v_t + v v_x) = -K (rho_b + rho), the phantom part exerts no force on the clock.
  `helmholtz` (m = mu^2, mu != 0, W'(P) = K P, EL_P near the event, EL_rho at the event): S_xx - mu^2 S = K N.
  `eom_held` (v = 0, EL_P, EL_Phi on an open set): K (rho_b + rho) = (W''(P) - K) P_x, the law in differential form.
- **T5** `supply_lemma` (a <= b, g continuous on [a, b], F with derivative F' at every point of [a, b], F' continuous
  on [a, b], g + F' >= 0 there): integral of g over [a, b] >= F(a) - F(b) (fundamental theorem of calculus).
  `supply_reading` (W' zero only at 0, N >= 0 on [x_m, x_e] at time t as a hypothesis, S_x(t, x_e) = 0, EL_P at x_e):
  P(t, x_e) = 0 and the cold charge between x_m and x_e is at least P(t, x_m).
  `supply_weighted`: the same lemma with g = r^2 rho, F = r^2 P: integral of r^2 rho >= a^2 P(a) - b^2 P(b).

## Twins (`djn1_a1_mutate.out`; imports succeed)

A1-M1 charge conserved with m' != 0, S != 0: exit 1 (`ring` leaves -m' S^2/(2K) = 0). A1-M2 energy law with the
baryon work dropped while rho_b changes: exit 1 (leaves Phi d_t rho_b = 0). A1-M3 T4 without the phantom self-term
for W'' != K: exit 1 (`ring` leaves the -K P_x term). A1-M4 supply bound reversed: exit 1, type mismatch.

## Numbers (`djn1_a1_numbers.out`; SI; mu bounds read at the file:line given)

1/mu (pi/mu) in kpc: KiDS host wells 0.765 and 1.00 per Mpc: 1307 (4107) and 1000 (3142) (OSP2 RESULT.md:25);
SPARC wells 5.62 and 7.08: 178 (559) and 141 (444) (OSP2 RESULT.md:26); forest 17: 58.8 (185) (OSP2 RESULT.md:10,21,
table 17.02); z 3400 198: 5.05 (15.9) (OSP2 RESULT.md:22, table 198.25); BBN 8.89e6: 1.12e-4 (3.53e-4)
(OSP2 RESULT.md:23). Charge change per e-fold of m, (c_s/c)^2/2: 9.40e-10, 3.56e-8, 5.01e-7, 8.90e-7 at c_s = 13,
80, 300, 400 km/s. Phantom mass C_0 for B = 6e10 Msun (illustrative): canonical C_0/B = 2.71, 10.04, 31.24 at
R = 30, 99.5, 300 kpc; alt 3.02, 11.08, 34.39. K0: g_N = g^2/(a0 + g) to <= 3.5e-16 in every row (PASS). MUTATE
(a0 doubled): C_0/B moves in every row (BITES; `djn1_a1_numbers_MUTATE.out`).

## What is cited, what the record had, what is new

- The covariant reduction to this Lagrangian: JSS1 MEMBERS.md:27 (CITED, not proved).
- The closure of time-only switches: SLR1 REQUIREMENTS.md:56 ("time-only switches of every form (SV5: A.R11 vs
  A.R12)"); census_A.md:23 (R11, late stiffening only late) against census_A.md:24 (R12, hosts need lambda_J >= 20 Mpc
  at z <= 0.5, "which contradicts R11 for any time-only switch"). Not re-graded here; T2 shows m(theta) is such a switch.
- No outlet: OUT1 RESULT.md:14 (NO OUTLET IN THE ACTION AS WRITTEN, both footings); JCL1 JOINT_CLOSURE_STATEMENT.md:79
  (result 4: the action has nowhere to send energy). T3 is the 1+1 identity behind it, now with m(theta).
- TFD1 INITIAL_RESPONSE.md:5: linear response gives (mu^2 - Laplacian) h = K N and the polarization share
  k^2/(mu^2 + k^2). `helmholtz` restates it exactly: with P = S_x/K, P_x = S_xx/K, so a Fourier mode has
  P_x = k^2 N/(k^2 + mu^2).
- The N >= 0 hypothesis of T5 (advection of non-negative cosmic data) is CITED as the criteria state, not proved.
- New as Lean: everything above in DJN1_A1.lean (the m(theta) EL equations, T1 to T5, the bridge). DJN1 had the
  constant-stiffness equations (DJN1.lean `EL_rho`, `EL_theta`, `lock_grad`), not T3, T4 or T5.

## Fixed paragraph

These are statements about the record's 1+1 weak-field Lagrangian for any smooth clock; the covariant reduction is
cited, not proved; they do not evolve a forming galaxy and they say nothing past the first fold of the clock; rule 6
stays an input.
