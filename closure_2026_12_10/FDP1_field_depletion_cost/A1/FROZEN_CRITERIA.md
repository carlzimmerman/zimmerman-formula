# FDP1 A1 FROZEN CRITERIA: does action (A) allow U-shape's INWARD redistribution at fixed total?

Carl's decision (2026-12-10): keep pushing; data decide; Lean certifies. This file is committed alone, before any A1
Lean or text result. **Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled (the cold dynamics below carry no a0, so one word serves both, stated per footing).

## The question

FXG13 A3 (`closure_2026_12_10/FXG13_g13a_fix/A3/`) grades U-shape: C_S(r) = min(M_b Mph(min(r, r_ta)/r_M), C_rec). Its total
at r_ta equals the record's (f = 1, FDP1's bound met with equality), but it moves cold inward: delta M / C_rec = +0.44 /
+0.29 at 1.42 / 3 Mpc (canonical; alt +0.46 / +0.30), switch at about 0.2 r_ta. FDP1 proved, under linear response, that
the cold is pushed outward relative to the baryons wherever its carrier density falls outward. A1 asks whether (A)'s cold
dynamics can reach U-shape's layout from the record's at fixed total.

## Hypotheses (the record's 1+1 weak-field Lagrangian, DJN1 / CTS1)

S = theta_t + theta_x^2/2 + Phi, v = theta_x, a_c = v_t + v v_x; the lock rho = -(m/K) S (from varying rho; any W);
S_x = W'(P); Phi_xx = K (rho_b + N), N = rho + P_x; free-falling matter has g = -Phi_x; d_t N + d_x(N v) = 0.

## Statements to prove in Lean (`FDP1A1.lean`, standard axioms only, no unfinished proof)

1. `bernoulli`: a_c - g = S_x exactly (from S's definition; no linear response, no symmetry constant). Its x-derivative
   reproduces DJN1's source difference W''(P) P_x (`bernoulli_matches_djn1`).
2. `rel_any_W`: with m uniform in space at the instant, a_c - g = -(K/m) rho_x for ANY W. So FDP1's beyond-linear-response
   NOT DECIDED is superseded: the sign result needs no linear response (reported as a correction to FDP1 (2)).
3. `shellwise_bound`: for every shell co-moving with free-falling matter, comoving start, rho_x <= 0 and N >= 0 at that
   shell at every step => the cold charge inside that shell never grows. Holds for every shell at once (Fin-indexed).
4. `inward_needs_gain`: a layout with more cold inside a shell than the start (delta > 0) is unreachable under (3).
5. `static_held`: a held state (v = 0, a_c = 0) has rho_x = -(m/K) Phi_x, i.e. rho = rho_0 - (m/K)(Phi - Phi_0): the carrier
   falls outward wherever gravity points inward (`static_monotone`).
6. `euler_sign_open`: at a fixed radius the cold's acceleration is a_c = g + S_x with g <= 0 and S_x >= 0, which takes
   either sign (two witnesses): the Eulerian (held-gas) path is not decided by sign.
7. Words by `decide`.

**MUTATE twin** `FDP1A1_MUTATE.lean`: `bernoulli` with the convective term dropped (a_c = v_t) must fail.

## Words (one per footing; the same physics)

- **INWARD LAYOUT FORBIDDEN** if U-shape's inward shift is unreachable in every frame the record can define.
- **INWARD LAYOUT NOT DECIDED** if it is forbidden relative to free-falling matter (3, 4) but the Eulerian path with
  held baryons is not fixed by sign (6). The class that is FORBIDDEN is named.
- **INWARD LAYOUT ALLOWED** if a path within (A) is exhibited.
- Beside: whether the record's layout and U-shape are themselves states of (A) (G0b: rules 5 and 6 are not solutions),
  which decides whether "from the record's layout" has a dynamical meaning at all.
