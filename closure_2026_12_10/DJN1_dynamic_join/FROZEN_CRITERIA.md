# DJN1 (dynamic join) FROZEN CRITERIA

2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* stay FITTED. The cold component is cold dark energy. Lean only, plus one light sympy cross-check; no data, no network.

Object: the record's weak-field 1+1 Lagrangian of action (A), `closure_2026_12_03/JSS1_joint_ingredient_screen/MEMBERS.md`
line 27: L = -rho S - K rho^2/(2 mu^2) + P d_x S - W(P) - Phi_x^2/(8 pi G) - rho_b Phi, S = theta_t + theta_x^2/2 + Phi.
Fields theta, rho, P, Phi of (t, x), smooth; W any differentiable function with derivative W'. No stationarity anywhere
unless a target says so. Euler-Lagrange expressions are built from jet-slot partials (`deriv` along one slot), the
second-order theta expression as in `FPC1_CLOSED.lean` (ELth); none is defined as its target. Field machinery (dt, dx,
Sm, mixed partials) imported from the FPC1 lane's `FPC1_A6`.

## Targets (file `DJN1.lean`, namespace DJN1)
- D1 EL_rho = -S - K rho/mu^2; EL_P = S_x - W'(P); EL_Phi = Phi_xx/(4 pi G) - (rho_b + N); EL_theta = d_t N + d_x(N v),
  with N := rho + s P_x (sign s read from the derivation; by-hand guess s = +1) and v := theta_x; Poisson on shell.
  Second-order form and the first-order form (d_x moved onto P: -(rho + P_x) S) give the same four EL expressions;
  the two Lagrangians differ by d_x(P S).
- D2 v_t + v v_x + Phi_x = S_x for every smooth theta, Phi; free fall on a set iff S_x = 0 there.
- D3 on shell of EL_rho near an event (mu != 0, K != 0): rho = -(mu^2/K) S, rho_x = -(mu^2/K)(v_t + v v_x + Phi_x), and
  with EL_P rho_x = -(mu^2/K) W'(P). General cold term -e(rho) (e' = e1, e1' = e2): S = -e1(rho), rho_x e2(rho) =
  -(v_t + v v_x + Phi_x).
- D4 open set U, rho = 0 on U, shells of EL_rho, EL_P on U: S = 0, free fall, W'(P) = 0; if W' vanishes only at 0, P = 0
  and N = 0 on U. Converse: W'(P) != 0 at an event forces rho_x != 0 (mu, K != 0). Corollary: no static disjunction.
- D5 |rho| <= eps at x1, x2 (time t) on shell: |S(t,x2) - S(t,x1)| <= 2|K| eps/mu^2 and the x-integral of W'(P) (= of
  S_x) over [x1, x2] equals that difference; time-integrated: integral over [t1,t2] of |S(t,x2) - S(t,x1)| <=
  (t2 - t1) 2|K| eps/mu^2 (no differentiation under an integral).
- D6 (i) v = 0 on an open box, EL_theta on shell there: d_t N = 0 and N(., x) constant in t across the box;
  (ii) S = 0 on an open set, shells, mu, K != 0, W' zero only at 0: N = 0; (iii) rectangle balance by Fubini;
  (iv) switch-on: charge 0 at t1, non-zero at t2 => N v != 0 at a boundary point at some t in [t1, t2].
- D7 (optional) P = 0, h := K rho/mu^2: rho_t + (rho v)_x = 0, v_t + v v_x = -(h + Phi)_x; held (v = 0 on a box) =>
  h + Phi constant in x; energy inequality with hs = max(B - Phi, 0) and equal integrals.
- Twins (mutate/): M1 lock with the opposite sign; M2 law on with rho = 0 on an open set; M3 held box whose charge
  changes. Each must fail on the planted claim (import succeeds). Output `djn1_mutate.out`.
- `#print axioms` of every declaration into `djn1_axioms.out`: only propext, Classical.choice, Quot.sound.
- `djn1_check.py` (sympy): the four EL equations of L, printed; compare signs with the Lean and with
  BHS1 `bhs1_a1_weak.out` (clock: w Ecal = C; Ecal = -(r^2 P)' + mu_K^2 r^2 E/K); differences reported, not hidden.

## The word (frozen)
DYNAMIC LOCK PROVED iff D1-D4 and D6 (i), (ii) hold with standard axioms, 0 sorryAx, twins failing; add
"+ CHARGE BALANCE" iff D6 (iii), (iv) hold; add "+ SHALLOW WATER" iff D7 holds. PARTIAL with the exact list otherwise.
D5 is reported beside the word (proved or not).

Fixed paragraph for the result: these are statements about the record's 1+1 weak-field Lagrangian of action (A) for any
smooth clock; the reduction of the covariant action to it is cited (JSS1), not proved; they say that no time dependence
separates the law from the cold term's gradient, that a falling zone is empty and a held zone's charge is frozen, so the
law can switch on in a region only by charge flowing in with a clock that moves and is not falling; they do not say what
a forming galaxy does; rule 6 stays an input; kappa = 1/2, 5.41 and L* stay FITTED.

## Disclosure (read before freezing)
JSS1 MEMBERS.md lines 14-35; FPC1 RESULT_A11.md (head), RESULT_BH.md section B3; BHS1 RESULT_A1.md lines 1-45;
FPC1_A6.lean lines 1-140 (dt, dx, Sm, mixed partials); FPC1_CLOSED.lean section M5 (Lag5, pd5, ELth, theta_EL);
build_a11.sh; head of bhs1_a1_weak.out. Mathlib names checked: intervalIntegral_intervalIntegral_swap,
IsOpen.is_const_of_deriv_eq_zero, integral_eq_sub_of_hasDerivAt. No Lean of this lane written yet.
