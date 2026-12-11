**FDP1 A1 verdict: INWARD LAYOUT NOT DECIDED on both footings.**
- **FORBIDDEN relative to free-falling matter, for any W.** Cold can never gain charge inside a shell that moves with
  free-falling matter.
- **The fixed-radius (Eulerian) path with held baryons is not fixed by sign.**
- **Neither layout is a state of action (A).** The record's layout and U-shape are both rules (G0b), so "from the
  record's layout" has no dynamical meaning in (A).
- **A correction to FDP1 (2).** The relative-acceleration sign needs no linear response, so FDP1's TRANSFER FORBIDDEN
  holds for any W. Its "NOT DECIDED beyond linear response" is superseded.

# FDP1 A1 RESULT: does action (A) allow U-shape's inward redistribution? (2026-12-10)

Carl's decision (2026-12-10): keep pushing; data decide; Lean certifies.
- **Criteria:** `FROZEN_CRITERIA.md` (local 784deb841e), committed alone first.
- **Lean:** `FDP1A1.lean` (12 theorems, standard axioms only, no unfinished proof; `FDP1A1_lean.out`), exit 0.
- **MUTATE twin:** `FDP1A1_MUTATE.lean` drops the convective term and fails (exit 1; `FDP1A1_MUTATE_lean.out`).

**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. The dynamics carry no a0,
so one word serves both footings. No numbers were computed in A1. The shift it asks about, delta M / C_rec = +0.44 /
+0.46 inside 1.42 Mpc (canonical / alt), is FXG13 A3's.

## What is proved

1. **`bernoulli`.** From S = theta_t + theta_x^2/2 + Phi, the cold's acceleration a_c = v_t + v v_x and free-falling
   matter's g = -Phi_x obey **a_c - g = S_x exactly**. No linear response is used, and no symmetry constant.
   - Its x-derivative is DJN1's source equation for any W (`bernoulli_matches_djn1`): d_x a_c = -K(rho_b + rho) +
     (W'' - K) P_x.
   - The (W'' - K) P_x term that FDP1 left NOT DECIDED is simply d_x S_x - K P_x. It integrates into S_x.
2. **`rel_any_W`, `rel_outward`.** The lock rho = -(m/K) S comes from varying rho and holds for any W. With m uniform in
   space at the instant: **a_c - g = -(K/m) rho_x.** Where the cold carrier's density falls outward, the cold is pushed
   outward relative to free-falling matter.
3. **`shellwise_bound`, `inward_needs_gain`.** Take every shell that moves with free-falling matter, all at once. Given
   a comoving start, N >= 0, and rho_x <= 0 at each shell at every step, the cold inside a shell never grows. A layout
   with more cold inside any such shell than at the start (delta > 0) is unreachable.
4. **`static_held`, `static_monotone`.** A held state (v = 0, a_c = 0) has rho_x = -(m/K) Phi_x, so rho = rho_0 -
   (m/K)(Phi - Phi_0). The carrier falls outward wherever gravity points inward. So the hypothesis rho_x <= 0 of (3)
   holds automatically in held zones.
5. **`euler_sign_open`.** At a fixed radius a_c = g + S_x, with g <= 0 (inward pull) and S_x >= 0 (outward push).
   Both signs occur, so the Eulerian path is not decided by sign. It would need |S_x| = (K/m)|rho_x| against |g|
   along the path, and that needs the split of N into carrier rho and phantom P_x. The rule layouts do not supply that
   split.

## Reading for U-shape (FXG13 A3)

- **Matter frame: FORBIDDEN.** Relative to matter that falls freely with the cluster, U-shape needs cold to gain
  +0.44 / +0.46 of C_rec inside 1.42 Mpc. The bound forbids that for any W, as long as the carrier falls outward along
  the way. Held zones guarantee that (item 4). A free zone with a carrier density rising outward, a pile-up, is outside
  the class.
- **Eulerian, with held (hydrostatic) gas as the reference: NOT DECIDED.** Gravity can pull the cold inward faster than
  S_x pushes it out. Whether it does depends on magnitudes that the rule layouts do not define.
- **"From the record's layout" is not a dynamical statement.** Neither the record's counted-once layout nor U-shape is
  a state of (A) (G0b). The meaningful question is whether U-shape is a held state of (A). By item 4 that needs N - P_x
  = rho_0 - (m/K)(Phi - Phi_0), and so P from W'(P) = Phi_x. That test is the next step; it is not taken here.

## Words

| | canonical | alt |
|---|---|---|
| INWARD LAYOUT | **NOT DECIDED** (FORBIDDEN relative to free-falling matter for any W; Eulerian open) | **NOT DECIDED** (same) |
| FDP1 (2), corrected | TRANSFER FORBIDDEN for any W (m uniform in space) | same |

Lean `word_canonical` and `word_alt` give 1 = NOT DECIDED.

## Limits

- 1+1 weak field.
- m uniform in space at each instant. A clock stiffness m(theta) qualifies only where theta is uniform, as in held
  zones; in free zones m_x adds (K rho/m^2) m_x.
- Nothing past the first fold.
