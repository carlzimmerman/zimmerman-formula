# KFR1 frozen criteria: in which frame is the khronon at rest at the Sun, by the action itself

2026-12-04. Committed alone, before any script, run or number of this lane. Information only: this lane changes no gate
word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10
m/s^2). Rule 6 and P9 (mu_K = 1e9 per Mpc) stay ADOPTED. Cold dark energy is a gravitating field component, never a
particle.

## 0. The question

MVS2 (`closure_2026_12_04/MVS2_moving_sources_independent_review/REVIEW.md`, section 3) lists three statements about
the frame in which the khronon (the clock) is at rest at the Sun, never reconciled for the adopted form:

- **F-own**: the Sun is at rest in its own clock (FN1 owner decision line 25, "asserted, not shown"; V3X README:164).
- **F-gal**: the Sun moves through the Galaxy's clock at its orbital speed (AC15 README:18; JDB1 RESULT:77).
- **F-cos**: the clock's frame is the cosmic (CMB) frame (QX5 iter c FROZEN:5; NA1 FROZEN:52).

What does the action, as the record writes it, say about each; what does it leave undetermined; which frame did each
gate row's deciding number use.

## 1. The action used

The record's linear form of the P sector at beta = 0 (G9P1 `g9p1_direct.py` lines 118-119, as written there):
L_P = P.a - K P^2/2 - s (D.P)^2/2 + (mu_K^2 / 2K) (Q - 1)^2, K = 4 pi G, with the khronon phi = t + chi, its
acceleration a and its rate Q computed from their covariant definitions. s = K L*^2/2 for the raw stiffness (the Pi^6
blend has f''(0) = 0; G9P1 RESULT:118). Matter couples to the metric only (rule 1). This lane writes its own sympy
derivation from that Lagrangian; it does not import G9P1's code.

- **Linear, Minkowski background, Newtonian limit of the metric** (h00 = -2 Phi; the gravity Lagrangian
  -(grad Phi)^2 / (8 pi G) - rho Phi; O(v^2/c^2) metric terms dropped; G9P1 holds the full metric and is the
  cross-check). Fields Phi, chi, P_i with general (t, x) dependence; Fourier (omega, k) with omega measured in the frame
  in which the clock is at rest at infinity.
- **Perturbed FRW**, conformal Newtonian gauge: the acceleration of the clock's congruence u = -N d phi to first order,
  set beside the geodesic equation of pressureless matter.
- **Exact (all orders)**: kinematics of a gradient congruence (vorticity and circulation) for a stationary,
  axisymmetric host.
- **Beyond linear order**: cited from the record's own nonlinear lanes, not re-run (AC15 S1 global Bernoulli; AZ37
  exact geodesic branch; DT2 moving_clock; MS3; MVS2 C6; X15:190-192; JDB1 Case A / B).

## 2. Configurations and the question asked of each

- **(a)** homogeneous FRW.
- **(b)** an isolated static mass at rest in the cosmic frame.
- **(c)** an isolated mass in steady motion at speed w through the cosmic frame.
- **(d)** a mass on an orbit in a static host potential whose own clock configuration is given (two given inputs
  analysed: d1 the host's clock stands in the host frame, as rules 4 and 6 state inside R_3; d2 the host's clock is
  the cosmic frame and the host moves through it).

For each: (i) is there a stationary solution of the action's clock equations in which the clock is at rest with the
mass; (ii) is there one in which it is at rest with the larger system; (iii) which one do boundary conditions at large
distance select, with the boundary conditions written out explicitly (decay of Phi, P, charge at infinity; the clock's
velocity at large distance; no secular drift of chi; single-valued phi). A frame "selected by boundary conditions"
must name them. Where an initial condition (the charge distribution, a captured core, the history of infall) or a
rule decides, say which.

## 3. Known answers, reproduced first (stop rule: if KA1 or KA2 fails, the lane's word is NOT DECIDED (KNOWN ANSWER
FAILED) and nothing below is graded)

- **KA1 (configuration b).** Static source, clock at rest with it, mu_K = 0, s = K L*^2/2: Phi~ = -4 pi G M / k^2 -
  8 pi G M / (L*^2 k^4), i.e. the record's hedgehog Phi = -GM/r + (GM/L*^2) r (A22 eq. 8; X15 S0-5; G9P1 KA2).
  Pass: residual exactly 0 (sympy simplify).
- **KA2 (configuration c).** Source moving at w != 0 through the clock's rest frame (fields of x - w t), mu_K, s, K, w
  symbolic: P = 0, charge J = 0, X = Phi - chi_dot = 0, Phi = the Newtonian potential (G9P1 T1: "P = 0. Every metric
  component equals GR's"). Pass: every residual exactly 0.
- **KA3 (FRW).** The geodesic equation of pressureless matter in conformal Newtonian gauge, v' + H v + grad Phi = 0,
  from the geodesic equation of a congruence u = (1/a)(1 - Phi, v). Pass: residual 0.
- **KA4 (kinematics control).** A rigidly rotating congruence has non-zero vorticity (STANDING.md:820's control);
  a gradient congruence has zero vorticity on all components for generic phi. Pass: both as stated.

## 4. What the derivation must establish (each item gets DERIVED / NOT DERIVED, with residuals)

- **L1.** The clock's equation (Euler-Lagrange in chi) equals d_t J for J = -D.P + (mu_K^2 / K) X, identically
  (rule 2's conserved current), and the P equation reads a = K P - s grad(D.P).
- **L2.** At general (omega, k): omega J~ = 0. So at linear order charge exists only where it is static in the frame
  in which the clock is at rest at infinity; at omega != 0 the solution is KA2's.
- **L3.** At omega = 0 the static system leaves the static part of chi free; no secular drift of chi (a stationary
  clock) is what fixes X = Phi and gives KA1. Stated as a boundary/regularity condition.
- **L4.** The clock's velocity V = -grad chi in configuration c: |delta V| / w in terms of R_A = 2 G M / w^2 at
  planetary radii (position space, point mass), and the downstream axis.
- **F1.** The clock's acceleration in perturbed FRW equals grad(Phi - chi') + H v with v = -grad chi, so where a = 0
  (P = 0, charge-free, or pressureless charge as rule 3 states) the clock's peculiar velocity obeys the same equation as
  pressureless matter in the same Phi; the difference decays as 1/a.
- **E1.** Exact: for a stationary, axisymmetric host and a single-valued phi, the clock's azimuthal covariant velocity
  u_psi = 0, so the clock cannot co-rotate; a star on an orbit with azimuthal speed v_psi moves through the local clock
  at least at v_psi (up to the frame-dragging rate, estimated, not graded).

## 5. Words

**Per statement** (F-own, F-gal, F-cos), one or more of, each with the configuration in which it holds:
- `FOLLOWS FROM THE ACTION` (in configuration ..., at order ..., with boundary conditions ...);
- `CONTRADICTED BY THE ACTION` (in configuration ..., at order ...);
- `NOT DETERMINED BY THE ACTION` (what extra input would decide: a boundary condition, an initial condition, a rule).

**Per gate row** G1, G2, G3, G6, G9, G12: `FRAME USED: own / galactic / cosmic / none needed`, with path:line of the
deciding number, and the numbers the record already holds under each other frame, quoted. A row whose deciding number
used a frame the action contradicts is reported plainly, with the record's number in the action's frame beside it,
whether that steadies or unsettles the row. No gate word is changed here.

**Smallest decision.** One frame convention stated once, written as a PROPOSED line for the owner, with what it would
change row by row. Nothing is adopted here.

## 6. Twins (must fail a known answer)

- **T1.** Stiffness sign flipped (s -> -s) in the static case: must fail KA1.
- **T2.** chi_dot replaced by chi in the mu_K term (the clock equation is then no longer a conservation law): must fail
  KA2 (a moving source acquires P != 0 or J != 0) at mu_K != 0.
- **T3.** The Hubble term u_i (u.d ln N) dropped from the FRW acceleration: F1 must then fail its comparison with KA3.

## 7. Inventory and record reading

INVENTORY.md: every frame statement found (MVS2's list, then grep for "at rest in the khronon frame", "khronon frame",
"cosmic frame", "own clock", "Milky Way's clock", "host frame", "irrotational"), path:line and a short quote; per gate
row the frame its deciding number used.

## 8. Discipline

One process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB; `memory_pressure | tail -1` read before the run,
go at 20 % free or more. No network, no data. Departures in DEPARTURES.md, append-only. Optional Lean only for clean
algebraic statements, with a _MUTATE file that fails. Never "confirms", "supports", "rules out", "closes" or "proves" a
theory.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
