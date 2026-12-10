**DJN1 word: DYNAMIC LOCK PROVED + CHARGE BALANCE + SHALLOW WATER.** D5 (quantitative bounds) also PROVED.

# DJN1 RESULT: the dynamic join, from the Euler-Lagrange equations of the record's 1+1 Lagrangian of action (A)

2026-12-10. Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA.md`, committed alone first (c3a8663348).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The cold component is
cold dark energy. Lean plus one sympy cross-check; no data, no solver, no network.

Files: `DJN1.lean` (namespace DJN1; imports the FPC1 lane's `FPC1_A6` for dt, dx, Sm, mixed partials, plus targeted
Mathlib modules; 113 declarations, exit 0, no errors or warnings); `djn1_axioms.out` (every declaration
[propext, Classical.choice, Quot.sound] or none; 0 sorryAx; no sorry / axiom / native_decide in the source);
`mutate/DJN1_MUTATE_M1/M2/M3.lean` (each exit 1 on its planted claim, `djn1_mutate.out`); `build_djn1.sh <temp dir>`
rebuilds FPC1_A6 from its source, then everything; `djn1_check.py` -> `djn1_check.out` (sympy 1.13.1).

## Conventions and signs

L = -rho S - K rho^2/(2 mu^2) + P d_x S - W(P) - Phi_x^2/(8 pi G) - rho_b Phi, S = theta_t + theta_x^2/2 + Phi (JSS1
MEMBERS.md:27, typed literally as `Lrec`; `Lrec_eq` shows it is `LA` at e = K rho^2/(2 mu^2)). K is kept as its own
parameter (the brief's K = 4 pi G is not imposed; the Poisson side carries 4 pi G). Fields theta, rho, P, Phi smooth;
W any function with derivative W1 = W' everywhere. EL expressions are jet-slot partials (a `deriv` along one slot);
theta's is the standard second-order expression (slot theta_xt := d_x d_t theta, as in FPC1_CLOSED). v := theta_x.
**N := rho + P_x, sign +1**, read off EL_Phi (the source beside rho_b). Flux Jf := v N. h := K rho/mu^2.
BHS1 A1's static clock (`bhs1_a1_weak.out`): with theta = -c t + psi(x), S = E - c (E = Phi + psi'^2/2), and in planar
form N + Ecal = c mu^2/K: **BHS1's Ecal is minus our N** (times r^2), at its clock-rate normalisation c = 0; its
w Ecal = C is our static N v = const with C of opposite sign. No other sign difference (`djn1_check.out`).

## What is proved (name: plain words)

D1, the equations, derived:
- `EL_rho`: EL_rho = -S - K rho/mu^2. `EL_P`: EL_P = S_x - W'(P). `EL_Phi`: EL_Phi = Phi_xx/(4 pi G) - (rho_b + N).
- `EL_theta`: the theta equation is exactly d_t N + d_x(N v), the continuity equation of the total clock charge.
- `poisson` (G != 0): on shell Phi_xx = 4 pi G (rho_b + N).
- `first_order_same`: moving d_x onto P (L_B = -(rho + P_x) S - ...) gives the same four expressions;
  `LA_sub_LB`: the two Lagrangians differ by d_x(P S). General cold term -e(rho): `EL_rho_gen` etc.
D2, kinematics:
- `kin`: v_t + v v_x + Phi_x = S_x for every smooth clock and potential (an identity, no equation used).
- `freefall_iff`: free fall on a set iff S_x = 0 there.
D3, the dynamic lock (mu, K != 0; EL_rho on shell near the event):
- `lock`: rho = -(mu^2/K) S at the event. `lock_grad`: rho_x = -(mu^2/K) S_x.
- `lock_kin`: rho_x = -(mu^2/K)(v_t + v v_x + Phi_x). `lock_law` (with EL_P): rho_x = -(mu^2/K) W'(P).
- `lock_general_pt`, `lock_general`: for a cold term -e(rho), S = -e'(rho) and rho_x e''(rho) = -(v_t + v v_x + Phi_x).
D4, no third option for any motion (open set U; EL_rho, EL_P on U):
- `no_third_option`: rho = 0 on U gives S = 0, S_x = 0, free fall and W'(P) = 0 on U (no mu condition needed).
- `no_third_option_PN`: if W' vanishes only at 0, also P = 0 and N = 0 on U.
- `law_on_forces_gradient`: W'(P) != 0 at an event forces rho_x != 0 there.
- `no_third_option_any_motion`: rho = 0 on U and the law on somewhere in U cannot both hold; no stationarity and no
  falling-or-held hypothesis, so A8's static disjunction (FPC1_BH.lean:144) is not needed.
D5, quantitative (any motion):
- `S_diff_bound`: |rho| <= eps at x1, x2 gives |S(t,x2) - S(t,x1)| <= 2|K| eps/mu^2.
- `law_integral`: the x-integral of W'(P) over [x1, x2] equals S(t,x2) - S(t,x1); `law_integral_bound` bounds it.
- `S_diff_time_bound`, `law_time_bound`: the t-integral over [t1, t2] of those differences is at most
  (t2 - t1) 2|K| eps/mu^2 (stated as integrals of differences; nothing is differentiated under an integral).
D6, charge and the join:
- `held_charge_frozen`: v = 0 on an open set (EL_theta on shell) gives d_t N = 0 there; `held_box_charge_const`: on a
  held open box N(., x) is constant in time across the box.
- `falling_zone_empty` (mu, K != 0, W' zero only at 0): S = 0 on an open set gives P = 0, rho = 0, N = 0 there.
- `freefall_zone_uniform`: a zone with only S_x = 0 (free fall in D2's sense) has P = 0 and N = rho with N_x = 0: it may
  carry a spatially uniform charge (S = c(t) != 0); "empty" needs S = 0, the falling clock of FPC1 B3.
- `charge_balance`: on a rectangle, (integral of N at t2) - (at t1) = -(t-integral of N v at x2 minus at x1); Fubini
  via `MeasureTheory.intervalIntegral_intervalIntegral_swap` for the continuous integrand.
- `switch_on`: charge 0 at t1 and non-zero at t2 forces N v != 0 at a boundary point at some time in between;
  `switch_on_carrier`: there the clock moves (v != 0), carries charge (N != 0), and the event lies in no open set with S = 0.
D7, shallow water:
- `sw_continuity` (P = 0): rho_t + (rho v)_x = 0. `sw_momentum`: v_t + v v_x = -(h + Phi)_x (uses only EL_rho; P free).
- `lake_at_rest`: a held open box has h + Phi constant in x on each time slice.
- `sw_with_EL_P`: if P = 0 is also a solution of EL_P with W'(0) = 0, then S_x = 0 and h_x = 0 (the sector is the
  law-free reading, P not varied).
- `energy_pt`, `energy_min`: for continuous h >= 0 with the same integral as hs = max(B - Phi, 0), the integral of
  h^2/2 + h Phi is at least its value at hs.

## Twins (`djn1_mutate.out`; each imports the built DJN1 olean, the import succeeds)

- M1 lock with the opposite sign: exit 1, `ring` leaves -(mu^2 K^-1 S_x) = mu^2 K^-1 S_x.
- M2 law on with rho = 0 on an open set at mu != 0: exit 1, type mismatch (`no_third_option` gives W'(P) = 0).
- M3 held open set whose charge changes: exit 1, type mismatch (`held_charge_frozen` gives d_t N = 0).

## What the record already had, and what is new as Lean

- Words / sympy: theta's equation is the continuity equation of rho + P_x (JSS1 MEMBERS.md:22-23, `out:1`); the lock
  A = -(K/mu^2) d_x rho in reduced form (JSS1 MEMBERS.md:29-32, `out:5`).
- Lean: the theta equation in the second-order form (FPC1_CLOSED.lean:373 `theta_EL`, W as a slot value); the static
  held-clock lock (FPC1_A11.lean:186 `L2_lock`); the static disjunction (FPC1_BH.lean:144 `no_third_static_option`).
- New here, all in DJN1.lean: EL_rho, EL_P (W as a function of P), EL_Phi, Poisson, the first-order form's equality;
  the time-dependent lock and its general-e form; no third option for any motion; the D5 bounds; frozen held charge,
  empty falling zones, the rectangle balance and the switch-on carrier; the shallow-water sector and its energy bound.

## Fixed paragraph

These are statements about the record's 1+1 weak-field Lagrangian of action (A) for any smooth clock; the reduction of
the covariant action to it is cited (JSS1), not proved; they say that no time dependence separates the law from the
cold term's gradient, that a falling zone is empty and a held zone's charge is frozen, so the law can switch on in a
region only by charge flowing in with a clock that moves and is not falling; they do not say what a forming galaxy
does; rule 6 stays an input; kappa = 1/2, 5.41 and L* stay FITTED.

## Addendum A1 (2026-12-10)

Criteria `FROZEN_CRITERIA_A1.md` (18059a0b7e). Words: **JOIN EQUATIONS PROVED**; **CLOCK-TIME STIFFNESS = TIME-ONLY
SWITCH (PROVED on held zones; the record's closure of time-only switches CITED)**. Full result in `RESULT_A1.md`:
`DJN1_A1.lean` (38 declarations, standard axioms only, 0 sorryAx) gives, with the stiffness written as m(theta), the
charge source -m'(theta) S^2/(2K) (T1), the held-zone switch (T2), the energy identity H_t + F_x = Phi d_t rho_b on
shell (T3), the join's equation of motion d_x(v_t + v v_x) = -K (rho_b + rho) + (W'' - K) P_x (T4) and the supply
bound (T5); the four twins fail. `Lm_const_eq` bridges to this file's `Lrec`. Departures J12-J19 below.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.
