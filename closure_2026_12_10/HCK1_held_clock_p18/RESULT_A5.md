# HCK1 A5 RESULT: P18M H3 after A4 (a Q >= 1 bound, Q < 1 stationary states, a repair term)

Criteria `FROZEN_CRITERIA_A5.md` (committed alone, origin 77235b51da). Carl's decision (2026-12-11). Information only:
adopts nothing, changes no gate word, applies no spine patch. The repair term below is a NEW ASSUMPTION and is not
adopted. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Verdict

| Item | Word |
|---|---|
| 1. Bound | **Q >= 1 PROVED (scope: aligned static branch, weak field, spherical, total source rho_b + rho_Q >= 0 on an annulus, Q >= 1 on its boundary)** |
| 1. Examples | **Q < 1 STATIONARY STATES EXIST**: the record's own galaxy and isolated-mass exteriors on the CTS1 branch (aligned, Pi > 0: A4's ill-posed class), both footings; the self-sourced void (aligned, Pi <= 0: A4's bounded class) |
| 1. A4 void estimate | **REAL STATIONARY (aligned branch)**: Q = q/N is a stationary state of (A) for every static lapse. A self-consistent static void has Pi <= 0, so it sits in A4's bounded class |
| 2. Class F (change gamma_L F) | **NO REPAIR IN CLASS F** |
| 2. Class J (direct A.A term) | **REPAIR TERM FOUND (new assumption; rows graded)**: (1 - s)(eps/2) A.A with W compensated, 0 < e = eps H <= 1.96e-8. **Junction FRAGILE**: KL holds at the frozen frequencies, but the lead check beyond them is not settled |
| H3 | **ILL-POSED without the repair.** WELL-POSED on the scope of item 1's bound. With the repair (new assumption): **WELL-POSED (linear, frozen coefficients)** at the frozen frequencies |

## 1. A Q >= 1 bound outside the screens

### B0 Two stationary branches

- The relation b Pi = -mu Q (Q - 1), which A4 used to tie Q < 1 to Pi > 0, belongs to the **tilted** branch (v != 0).
- On the **aligned** static branch (tau = q t), sympy gives three facts on the static ansatz: the multiplier
  lambda = 0, the khronon current has no radial part, and its divergence is 0.
- So the khronon equation holds identically, and Q = q/N is a stationary state of (A) for every static lapse. In the
  weak field Q - 1 = (q - 1) - Phi/c^2, which is A4's void estimate.
- On this branch Pi is not tied to Q; it is fixed by P, Pi = D.P.

### B1 The tilted branch gives no sign

- For 0 < Q < 1 the relation has the root Pi = 2c/(1 + sqrt(1 + 4 gamma c)) > 0, with c = mu Q (1 - Q) (Lean
  `B1_root`, `B1_c_pos`).
- The tilted comoving charge d/Q >= 0 for every Q > 0 (`B1_charge`), positive on both sides of Q = 1
  (`B1_charge_no_sign`). The charge's sign says nothing about Q - 1.

### B2 Scoped barrier (Lean)

- If r^2 Phi' is nondecreasing on [a, b], with 0 < a, then Phi(r) <= max(Phi(a), Phi(b)) (`B2_barrier`). So
  u = Q - 1 >= 0 inside when it is >= 0 at both ends (`B2_Q`).
- r^2 Phi' is nondecreasing when (r^2 Phi')' = r^2 S with S >= 0 (`B2_flux_monotone`). In the weak field (E4)_00 gives
  S = K(rho_b + rho_Q), with rho_Q = Pi + mu_K^2 c^2 u/K to leading order. That identification is cited, not in Lean.
- Witness: the Newtonian exterior Phi = -1/r on [1, 2] (`B2_witness`).
- So Q attains its minimum on the boundary wherever the total charge is non-negative. With FRW's Qbar > 1 on the
  outer boundary and the screen value on the inner one, Q >= 1 throughout such a region.

### B3 The barrier fails beyond pi/mu_K

- The clock term enters Poisson with the opposite sign to a maximum principle's: div[mu grad Phi] = K rho_b + mu_K^2 c^2 u.
- In the linear model w = sin(m r)/r solves (r^2 w')' + m^2 r^2 w = 0 (`B3_wprime`, `B3_helmholtz`). It is positive on
  (0, pi/m) (`B3_sign`) and zero at pi/m (`B3_zero`).
- In planar form, -sin(m z) is zero at both ends of [0, pi/m] and negative inside (`B3_planar`): Q = 1 on the
  boundary, Q < 1 inside.
- Lengths pi/mu_K:

| Branch | Canonical | Alt |
|---|---|---|
| constant | 0.353 pc (0.016 L*) | 0.353 pc (0.015 L*) |
| CTS1 | 3.14 Mpc | 4.11 Mpc |

### B4 The record's static profiles (aligned branch, gamma_L = 0 reduction, law mu(x) = x/(1 + x))

The reader count is "unscreened": the fraction of the Q < 1 region with r_P >= L*.

| Profile | Branch / footing | First Q < 1 | Q < 1 with Pi > 0, unscreened | Note |
|---|---|---|---|---|
| E1 isolated 1 Msun | CTS1 canonical / alt | 190 kpc / 255 kpc | **yes / yes** (99 per cent unscreened) | gamma size 2.4e-10 / 1.5e-10: evaluated |
| E1g galaxy 6e10 Msun | CTS1 canonical / alt | 41.9 kpc / 42.3 kpc | **yes / yes** (96 per cent unscreened); min Q - 1 = -5.4e-7 / -6.3e-7 | evaluated |
| E1, E1g | constant | at once (oscillation 0.35 pc) | | **NOT EVALUATED**: gamma size 1.9e4 / 2.1e4, so the gamma_L = 0 reading is invalid where Pi > 0 |
| E2 void, Q - 1 = -1e-5 at the centre | CTS1 canonical / alt | the whole ball, radius 1.41 / 1.62 Mpc | Pi <= 0 on the whole ball; 66 per cent unscreened | clock charge negative |
| E2 void | constant | ball radius 0.353 pc | Pi <= 0; 0.6 per cent unscreened | clock charge negative |

- **E2 is exact for the weak-field reduction with gamma_L included**, because Pi_+ = 0 on the Q < 1 ball. Lean
  `B5_step` gives the sign step: with g <= 0 and the law flux nondecreasing, the P flux is nondecreasing. B5 also has
  `B5_ident` and `B5_witness`.
- The void's Q < 1 is self-sourced by the clock's own negative charge, so it lies outside B2's scope, as it must.
- **E1g is the record's galaxy exterior on CTS1.** With q - 1 = Qbar - 1, the law's logarithmic potential overtakes
  Qbar - 1 = 2.0e-8 / 3.4e-8 at about 42 kpc. Beyond that, Q < 1 with Pi > 0 holds over most of the 12.6 Mpc integration.

### B6 The tilted annulus E3 (the record's system, gamma_L exact)

As frozen, **E3 FAILS on every branch:**
- **CTS1, both footings.** Every check passes except e > 0 (e_min = -3.8e-18 / -2.0e-18). At 1 - Q = 1e-5 the clock
  pressure mu u^2/2 exceeds W at x = 0.1. The residual is 8e-8 after A5-D2.
- **Constant branch.** Integration stops at 50.05 kpc: x reaches 0.996. The width cap 1 - Q <= a0/(mu_K^2 w) is
  4e-17 at w = 10 kpc.
- **Beside (A5-D1, not graded, not used for the word).** CTS1 at u1 = -1e-6 passes every check on both footings:
  e > 0, residual 8e-8, reader unscreened (r_P >= 24 kpc), Pi > 0, Gamma = 1.2.

**B word.**
- Q >= 1 PROVED (scope).
- Q < 1 STATIONARY STATES EXIST, through E1/E1g on CTS1 (Pi > 0) on both footings, and E2 (Pi <= 0).
- On the constant branch the Pi > 0 example is not evaluated (gamma_L dominates there); E2 is the example on that
  branch.

## 2. Repair

### Class F

- Any F with F''(Pi0) > 0 caps J at 1/(gamma F'') (`RF_cap`), and the growth then exceeds every bound (`RF_unbounded`,
  `RF_witness`).
- On the tilted branch, Q < 1 states reach every K Pi0 in (0, Pi_max]:

| Branch | Pi_max, canonical / alt (m^-2) |
|---|---|
| constant | 3.0e-34 / 2.9e-34 |
| CTS1 | 2.6e-46 / 1.5e-46 |

- A repair would need F linear on that whole range. The range covers the solar screen's K Pi at L*, which is
  2.8e-48 / 2.7e-48. So F linear there removes the gamma D Pi_+ screen term (C6) where it acts.
- **NO REPAIR IN CLASS F.**

### Class J (NEW ASSUMPTION)

The term is (1 - s)(eps/2) A.A, with W replaced by W_eps, whose Legendre transform is K0 - eps A.A/2.
- It is convex for eps <= 1/(K(1 + u_max)^2), u_max = 100 (`RJ_convex`). Linearised, H_eps^-1 = H^-1 - eps.

| Check | Result |
|---|---|
| Static identity | eps + 1/H_eps = 1/H (`RJ_static`): every P-eliminated static functional unchanged where gamma is inactive |
| R-S1 symbol | theta = 1: s^2 -> 2 H_l Q a (1 - Q)/e (sympy), finite for every e > 0 (`RJ_uncapped`, `RJ_bounded`); grid BOUNDED on every state at e = 0.05 and 0.2 (theta = 1, Q0 = 0.8 growth at k = 1e4: 1.13-4.93 and 0.28-2.26) |
| R-ghost | kinetic coefficient > 0 on the grid |
| R-S3 junction | 512 states, eta = 100 and 1000: no zero; KL HOLDS by the frozen rule |
| Row F (FRW) | A = 0, so the term vanishes: PASS |
| Row L (static law) | max relative change 2.2e-12 over x in [1e-3, 100] (line 1e-8): PASS. Mutant L1 (uncompensated): 4.9e-2, BITES (line 1e-3). Mutant L2 (eps beyond convexity): K0_eps not convex, BITES |
| Row S (gamma > 0 response outside the screen) | largest e with relative change <= 1e-6 over k L* in [1e-3, 10]: e = 1.96e-8. Inside the screen the term is off |
| Row G | A4's theta = 0 states stay BOUNDED, KL holds: PASS |

**Junction caveat.** The thinnest margin is state e = 0.2, theta = 1, Q0 = 0.8, P0 = 0.7, H_l = gamma = 2:
- The ratio min|Delta|/median is 1.06e-6 at eta = 1000, against the 1e-6 zero line; it was 0.998 at eta = 100.
- The lead's probe beyond the frozen range finds small ratios: 1.7e-6 at eta = 1000, 3.7e-7 at 2000, 1.6e-7 at 3000.
- The root-count mismatches cover most of the window there: 89, 708 and 823 of 930 points, and 911 of 930 at
  eta = 5000. The minimum's position does not track frequency.
- So the high-frequency junction with the repair is **NOT SETTLED** here. It may be numerical breakdown of the pencil;
  it may be an interface mode. The KL check was also run at e = 0.05 and 0.2, not at the Row-S e = 2e-8.

**Physical size beside, not graded** (sup growth at e = 1.96e-8, 1 - Q = 1e-5):

| Branch | e-fold, canonical / alt |
|---|---|
| constant | 0.016 yr / 0.016 yr |
| CTS1 | 1.4e5 yr / 1.9e5 yr |

Bounded, but fast on the constant branch.

**MUTATE** (repair uncompensated, eps = 0): theta = 1, Q0 = 0.8 is UNBOUNDED again (G 2462 to 1e4 at k = 1e4), and
Row L FAILS (4.9e-2). The word moves to NO REPAIR IN CLASS J (failed: R-S1, R-S3, Row L, Row G), so the mutation bites.

## Lean and checks

- `HCK1_A5.lean`: 26 theorems, every one on {propext, Classical.choice, Quot.sound}, exit 0, 0 sorry, two
  unused-variable lint warnings. Maximum RSS 5.82 GB (mapped oleans).
- Every theorem with hypotheses has a non-vacuity witness: B1_witness, B1_charge_no_sign, B2_witness, B3_witness,
  B5_witness, RF_witness and RJ_witness. No ContDiff hypothesis is used.
- MUTATE twin `HCK1_A5_MUTATE.lean`: exit 1 with 3 errors:
  - M1, the barrier claimed for Helmholtz sin on [0, pi];
  - M2, Pi <= 0 claimed for Q < 1 on the tilted branch;
  - M3, the uncapped bound claimed at eps = 0.
- Script: `hck1_a5.py` (102 s, about 170 MB) and `hck1_a5.py MUTATE`. Departures A5-D1 to A5-D5.

## Limits

- B2 to B5, E1 and E2 are weak-field. B2's source identification is cited from (E4)_00.
- E3 is relativistic but local: an annulus, with no centre and no FRW matching.
- The P18M reader and switch were not re-derived around P = 0 points. A regular empty void centre reads as screened,
  and was not built.
- The repair is linear with frozen coefficients. Its junction is fragile above the frozen frequencies.
- The rows are the record's reductions, not data. A Q < 1 state's existence says nothing about whether nature
  reaches it.

Files:
- `hck1_a5.py` / `.out` / `.json`
- `hck1_a5_MUTATE.out` / `.json`
- `HCK1_A5.lean`, `HCK1_A5_MUTATE.lean`
- `hck1_a5_lean.out`, `hck1_a5_mutate_lean.out`
- `HCK1_A5_S12D_PATCH.md` (not applied)
