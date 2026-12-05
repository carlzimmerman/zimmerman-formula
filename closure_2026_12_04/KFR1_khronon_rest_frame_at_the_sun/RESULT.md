# KFR1 RESULT: the action does not put the Sun at rest in its own clock. At the planets the Sun moves through its host's clock; which host frame that is, the action leaves to the host's history, and the record fixes it by rules 4 and 6

2026-12-04. Criteria `FROZEN_CRITERIA.md` (2ed41bbd0e), committed alone first. Inventory `INVENTORY.md`. Departures:
none (`DEPARTURES.md`, notes only). Script `kfr1_derive.py` -> `kfr1_derive.out` / `kfr1_derive.json`: 16/16 checks,
one process, 3 s, 72 MB. Information only: this lane changes no gate word and adopts nothing. kappa = 1/2 and 5.41
FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2); every word below is the same on both,
and every derivation is a0-free. Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never
a particle.

## Words per statement

| statement | word | configuration, order, and what decides |
|---|---|---|
| **F-own** (the Sun at rest in its own clock; FN1:25) | **FOLLOWS FROM THE ACTION** only in configuration (b) | a mass at rest in the frame in which the clock is at rest at large distance; boundary conditions: Phi, P, charge decay at infinity, no secular drift of chi. Then the hedgehog is the unique stationary solution (KA1, L3) |
| | **CONTRADICTED BY THE ACTION** for the Sun at the planets | (c) at linear order, r >> R_A: the unique stationary solution has P = 0, charge 0, metric GR's, and the clock streams past at w (1 +- R_A/2r cot(theta/2)) (KA2, L2, L4). (d1) to all orders in the host's field: a stationary, axisymmetric, single-valued clock has u_psi = 0 and cannot co-rotate (E1), so the Sun moves through it at least at its azimuthal speed. In every case the Sun's speed is 276 / 257 (mu_K = 0) or 4.7e6 / 4.4e6 (P9) times the clock's sound speed |
| | **NOT DETERMINED BY THE ACTION** inside the Sun's R_A | 0.034 AU at 229.8 km/s, 0.013 AU at 369 km/s. Whether a captured, co-moving core exists there, and its mass, needs an initial condition (the charge supplied over the Sun's history) and a rule for whether the clock's flow dissipates (shocks) on the downstream axis (AC15 README:100; MVS2 M3). No planet is inside: Mercury is at 11.5 R_A |
| **F-gal** (the Sun moves through the Galaxy's clock; AC15:18, JDB1:77) | **FOLLOWS FROM THE ACTION** in configuration (d1) | given a host clock that stands in the host frame: exact for the no-co-rotation part (E1), linear in the Sun's own field (L2, L4). Speed: the Sun's velocity relative to the Galaxy, 229.8 km/s as the record states (MVS1 FROZEN:36) |
| | **NOT DETERMINED BY THE ACTION** whether the host is (d1) or (d2) | whether the Milky Way's clock stands in the Milky Way's frame or streams through it is the host's configuration. It needs an initial condition (the infall history). The record supplies it by rules 4 and 6, not by a solution: "Where the clock stands still around baryons" (CJ1 COMPLETED_FORM:26), and "How a falling clock becomes a standing one ... a rule, not an equation" (same, :126-127). At linear order the two are one statement: a charge static in the Galaxy's frame (rule 6's halo) requires the clock at rest in that frame, because omega J = 0 (L2) |
| **F-cos** (the clock's frame is the cosmic frame; QX5 iter c:5, NA1:52) | **FOLLOWS FROM THE ACTION** in configuration (a) | homogeneous FRW: by isotropy the leaves are cosmic time (FA1 PHASE1_IDEAS:130, "by construction") |
| | **CONTRADICTED BY THE ACTION** as the clock's frame at the Sun | in (d1): the Sun's clock is the Galaxy's. In perturbed FRW at linear order (F1, KA3): where the clock falls freely (P = 0; charge-free, or the pressureless charge of rule 3) its peculiar velocity obeys v' + H v + grad Phi = 0, the same equation as pressureless matter in the same Phi. The difference decays as 1/a. So a falling clock's local frame is the local bulk-flow frame, not the CMB frame. Matter does not drag the clock (DX1 ANALYSIS:12-13 is right); both fall in the same potential. NA1's "so the khronon is not dragged" does not imply the cosmic frame |

## What the action says, item by item (`kfr1_derive.out`)

- **L1 (DERIVED, residual 0).** The clock's Euler-Lagrange equation is exactly d_t J with
  J = -D.P + (mu_K^2/K)(Phi - chi_t): rule 2's conserved current. The P equation is a = K P - s grad(D.P). The
  acceleration and rate, computed from u = -N d phi, are a_i = d_i(Phi - chi_t) and Q - 1 = chi_t - Phi.
- **L2 (DERIVED).** In Fourier space, (clock equation) = -i omega J~. Here omega is measured in the frame in which the
  clock is at rest at infinity. At linear order a charge can exist only where it is static in that frame. At
  omega != 0 the unique decaying solution is P = 0, J = 0, X = 0, Phi~ = -4 pi G M/k^2,
  chi~ = -4 pi i G M/(omega k^2). This holds for any mu_K, s and K (KA2, the record's G9P1 T1 in the Newtonian limit).
- **L3 (DERIVED).** For static fields the clock equation is empty. The static family chi = t f(x) + g(x) leaves the
  charge a free function of the drift rate f(x): the charge is initial data. Requiring a stationary clock (f = 0, no
  secular drift) selects the record's hedgehog. For mu_K, s symbolic, the static Phi~ is
  -K M (K + s k^2) / (s k^2 (k^2 - mu_K^2) - K mu_K^2). That is the hedgehog at mu_K = 0 (KA1, residual 0). At
  mu_K != 0 it has a real pole, the oscillating static state of JDB1 Case A. The steady O(GM) tilt g(x) is not fixed
  at linear order; this is the record's "the limits beta -> 0+ and w -> 0 do not commute" (X15 README:50).
- **L4 (DERIVED, position space).** For a point mass, with the clock undisturbed upstream:
  delta V_R = -(GM/(w R))(1 + z/r) and delta V_z = GM/(w r). That is, |delta V|/w = (R_A/2r)(cot(theta/2), 1) with
  theta measured from the downstream axis. The clock is focused onto the downstream axis (the record's caustic column,
  V3_FULL_PICTURE:274-275). At w = 229.8 km/s (R_A = 0.0336 AU), with the wind at ecliptic latitude 59.6 deg and
  inclinations <= 7 deg (MVS2 REVIEW:60), the largest |delta V|/w is:

  | planet | largest \|delta V\|/w |
  |---|---|
  | Mercury | 0.098 |
  | Earth | 0.038 |
  | Mars | 0.025 |
  | Jupiter | 0.0073 |
  | Saturn | 0.0040 |

  At every planet the clock moves relative to the Sun at w to within 10 %.
- **F1 (DERIVED).** In perturbed FRW (conformal Newtonian gauge), the clock's acceleration is
  d_i Phi + v_i' + H v_i, with v = -grad chi. This is exactly the dust's geodesic operator (KA3). Where both vanish,
  the velocity difference obeys D' + H D = 0, so D = C/a.
- **E1 and KA4 (DERIVED, exact).** u_[a d_b u_c] = 0 for u = -N d phi with any phi. A rigidly rotating congruence gives
  2 Omega/(Omega^2 R^2 - 1), which is non-zero. In a stationary, axisymmetric host, phi = T(t + f(R, z)) gives
  u_psi = 0. A helical clock t + f + m psi has u_psi/N = -m. Its loop integral is 2 pi m, so it is not a single-valued
  time function (C5 README:20 "global time"), and it would co-move with a flat rotation curve at one radius only.
- **The clock's own sound speed** is the Sun's speed divided by the record's Mach numbers (MVS2 REVIEW:17, :34-35):
  0.834 / 0.895 km/s at mu_K = 0 (L* 24 pc), and 4.9e-5 / 5.3e-5 km/s at P9. F-own needs the Sun's speed relative to
  the clock below these. Frame dragging gives a standing clock an azimuthal speed of about 4 (v_c/c)^2 v_c = 5e-4 km/s
  (an estimate, not graded).
- **Beyond linear order (cited, not re-run).**
  - AC15 S1: global Bernoulli, barotropic Euler. The 2D solve: "the wind sweeps the static hedgehog away" (README:21).
  - AZ37: an exact nonlinear branch, P = 0, Q = 1 with a geodesic clock (README:11-15), "not a determination of the
    actual Galactic initial/boundary conditions".
  - DT2: an isolated stationary clock with no boundary flux has v = 0 (static pooling). An incoming wind is the stated
    exception (moving_clock.md:155-160).
  - MVS2 C6: a hydrostatic, Sun-centred core inside 0.032 / 0.034 AU, if the clock shocks.
  - All are consistent with the words above. None selects the host configuration.

**Known answers and twins.**

| check | role | result |
|---|---|---|
| KA1 | static hedgehog | residual 0 |
| KA2 | moving source: P, J, X = 0, Newtonian Phi | residual 0 |
| KA3 | FRW dust geodesic | residual 0 |
| KA4 | vorticity of a gradient frame, rigid-rotation control | 0 / non-zero |
| T1 | s -> -s | fails KA1 by 16 pi G M/(L*^2 k^4) |
| T2 | chi in place of chi_t in the mu_K term | a moving source acquires P != 0, fails KA2 |
| T3 | Hubble projection dropped | fails F1 by H grad chi |

## Frame used by each gate row (path:line in `INVENTORY.md` section B)

| row | word | FRAME USED by the deciding number | the record's number in the action's frame (F-gal, d1), quoted | effect |
|---|---|---|---|---|
| G1 | PASSES | **own**: C6, "O(ε) and static" (C6 README:103); Q2 1.9e-34, 3.6e-8 of Park, margin >= 2.8e7 (TABLE:40) | moving Sun, mu_K = 0: Cassini <= 0.063 of the line (TABLE:40; MS3 README:47). P9 wake Q_eff 8.50e-33 / 9.77e-33 s^-2 = 1.6e-6 / 1.9e-6 of Park (MVS2 REVIEW:37; mu_K-free). Core <= 5.1e-3 / 5.9e-3 as a lopsided upper bound (MVS1 RESULT:12-14; MVS2 M2) | word stays; margin 2.8e7 -> about 16 |
| G2 | FAILS | **own**: V3S-REST, gamma_v - 1 = 8.1e-6 (TABLE:41; CQ2 :13) | V3S-MOVE gamma_r = 1 exactly (CQ2 :15) | FAILS either way |
| G3 | PASSES | **own**: static O(GM) (V3W README:20); Mars 0.173 of its bound from the hedgehog at rest (C6 README:45) | moving Sun, mu_K = 0: Mars <= 0.617 (TABLE:42; MS3 README:42, worst cell V 220, alt, L* 24.6). PPN gamma = 1 exactly at linear order (G9P1 T1). At P9 with mu_K in the operator: MOTION NOT TESTED, bracket 3e-5 / 4e-5 to 43 / 49 (MVS2 REVIEW:58-62) | **unsettling, stated plainly:** in the action's frame the margin goes from 5.8 to 1.6. MVS2 S5 estimates that MS3's worst cell reaches the line near L* 19 pc (below the adopted 25 pc). The P9 motion is untested |
| G6 | PASSES | **own**: each cluster a Plummer sphere at rest in its own clock (D10 README:8-9); floor 21.68 / 22.85 pc | moving through the Milky Way's clock: boost not carried, sigma excess <= 4.4e-4 (MVS1 RESULT:15-18) | word stays (Newton fits); the L* floor no longer follows from G6 |
| G9 | PASSES | **none needed** (G9P1 RESULT:119); the published bounds assume the CMB frame (G9P1 RESULT:32-33) | alpha1 = alpha2 = 0 for any w; bounds scale as (369/w)^2 (X15 FROZEN:73), a factor 2.58 looser at 229.8 km/s | none; C8's leaf-tilt line (own) has nothing to act on (G9P1 RESULT:137-138) |
| G12 | PASSES | **galactic**: the law's static Milky Way field inside R_3, with the clock standing around the Galaxy's baryons (rules 4 and 6; FORM6:67) | the same; it is the premise of (d1) | none. Under (d2) the law's field would not be carried at linear order (L2); the record does not grade that (AC15 README:99) |

**The one tension the action exposes.** G12 and every galaxy row read the law with the clock standing in the galaxy
(d1). By E1, such a clock cannot co-rotate. So the Sun, on its orbit, moves through it at about 230 km/s, and F-own
cannot hold at the planets together with the record's own galaxy rows. The only exception is a captured core inside
0.034 AU, which no planet reaches.

Five rows used F-own for their deciding number. One (G9) needs no frame, and one (G12) uses the galactic frame. In
the galactic frame no gate word changes: G1 PASSES, G2 FAILS, G3 PASSES at mu_K = 0, G6 PASSES. G3's margin falls to
1.6 (mu_K = 0), and its P9 motion is not tested.

## The smallest decision that makes the record consistent (PROPOSED, for the owner; nothing adopted)

> **PROPOSED frame convention (KFR1).** "The clock's frame is the frame of the charge it carries. On cosmic average it
> is the cosmic frame. Where the clock falls freely, it moves with the local bulk flow. Inside a slow system's R_3 it
> is that system's rest frame (rules 4 and 6), and a standing clock cannot co-rotate. A body inside a host (a star, a
> planet, a binary, a globular cluster) moves through the host's clock at its velocity relative to the host (the Sun:
> 229.8 km/s). Beyond its accretion radius 2GM/w^2 it carries no static hedgehog. The record's static solutions are
> bounds for a body at rest, not the body's field. A captured core inside R_A is not decided."

What it would change, row by row:

- **G1.** The deciding number becomes the moving Sun's: Cassini <= 0.063 (MS3, mu_K = 0). The P9 wake (1.6e-6 / 1.9e-6
  of Park) goes beside it. PASSES stays.
- **G2.** V3S-MOVE (Newtonian) becomes the branch. FAILS stays.
- **G3.** The deciding numbers become Mars <= 0.617 (MS3, mu_K = 0) and gamma = 1 at linear order. PASSES stays at
  mu_K = 0. The P9 motion with mu_K in the operator reads NOT TESTED until MVS2 section 5's inner-core solve is run.
- **G6.** No boost; PASSES stays. The L* floor (21.68 / 22.85 pc) no longer follows from G6, so L* = 25 pc rests on the
  P9 decision alone.
- **G9.** Unchanged. The bounds are read in the Galactic frame (looser by (369/w)^2); alpha = 0 either way.
- **G12.** Unchanged.
- **Outside the gate table** (information, not re-graded):
  - FN1:25's assertion "the Sun is at rest in the khronon frame" would be withdrawn.
  - QX5 iter c:5 and NA1:52 would read "the cosmic frame on average; the bulk-flow frame locally". In NA1's speed
    |V_flow + V_int|, the V_flow term would drop out.
  - X15 / G9P1's "CMB frame" for the bounds would read "the host's frame".

## Limits

- **Linear parts.** Linear in the source mass and in the Newtonian limit of the metric (O(v^2/c^2) metric terms
  dropped); G9P1 holds the full metric.
- **No background charge.** The linear Minkowski part has none. With rule 6's ambient, the clock has a sound speed (the
  numbers above), and a subsonic body would carry its hedgehog (MVS1's abeam factor 2/(1 + sqrt(1 - Mach^2))). Every
  body considered here is hypersonic.
- **F1** is linear in the bulk flow. It holds where the clock's acceleration vanishes (P = 0, or pressureless charge).
- **E1** assumes a stationary, axisymmetric host and a single-valued time function. A non-axisymmetric or
  non-stationary host can give a potential flow with any local velocity, but not one that follows an orbit.
- **What the action leaves open.** The host's configuration (rules 4 and 6 supply it), a captured core inside R_A, and
  the shock rule.
- **Not done.** No Lean file (optional) was written.

## Files

`FROZEN_CRITERIA.md` (2ed41bbd0e), `INVENTORY.md`, `DEPARTURES.md`, `kfr1_derive.py`, `kfr1_derive.out`,
`kfr1_derive.json`, `RESULT.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
