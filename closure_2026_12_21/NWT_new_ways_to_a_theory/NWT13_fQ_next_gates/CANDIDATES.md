# NWT13 CANDIDATES: f(Q) gravity at the next gates (committed alone, before any script or number of this lane)

Spec: `../FROZEN_CRITERIA_NWT8_17.md` (row NWT13, sections 2 and 3), `../AMENDMENT_NWT8_17_A1.md`. Information only; adopts nothing.
kappa = 1/2, 5.41 and L* FITTED. Footings canonical 9.3603e-11 and alt 1.1312e-10 m/s^2, never pooled.

## Record check: a later lane DID take FPP2's cell further

`closure_2026_12_07/FQ1_fq_route/RESULT.md` (1852dbc854): FAILS AT 2 (Cassini), and also at Minkowski strong coupling and at expansion
(item 5b, law lost in the comoving connection). It lists as NOT covered: "connections that follow physical (non-comoving) coordinates
inside bound systems ... the only escape from 5b this lane names". It did not check the connection equations. So:

| gate | on record | left for this lane |
|---|---|---|
| 1 connection equations | not done | run |
| 2 expansion | FAILS (FQ1 5b), one named escape | the escape, as the one rescue attempt |
| 3 moving sources, frames | not done | only if 2 survives |
| 4 strong coupling | Minkowski: FAILS (FQ1 item 3) | only if 2 survives |
| 5 cold share | not done | only if 2 survives |

FQ1's numbers are carried, not claimed as new.

## The exact form

Action (c^4/16 pi G) int sqrt(-g) f(Q) + S_m[g], FQ1's Q and sign; F = f'(Q) = u/(1+u), u = l sqrt(-Q/2), l = c^2/a0. f is solved backwards
from the law: an INPUT. The flat torsion-free connection is Gamma^a_mn = (dx^a/dX^A) d_m d_n X^A with four free functions X^A, all varied.
The connection equation is the divergence of the metric equations once matter is conserved, so a full solution of all ten metric
equations with conserved matter solves it.

## Gate 1 steps
- 1a. Weak static spherical metric in the Cartesian coincident frame, three free functions a, b, c of the coincident radius
  (h_tt, h_rr, h_angular), none assumed equal. Vary all three with F kept as an arbitrary function. PASS if the equations force the
  isotropic solution with equal potentials and the law, uniquely; FAIL if they force F' = 0 or leave the law undetermined.
- 1b. Two bodies: no symmetry. Leading order from FPP2's general Phi(x, y, z); check here that the connection equation holds at that order for
  a generic Phi and a generic F, by Taylor polynomials.
- Control: f = Q gives Newton with equal potentials. A spherical-coordinate "coincident gauge" (Gamma = 0 in r, theta, phi) must FAIL.

## Gate 2 steps (the rescue)
Want: law inside a galaxy, expansion outside (connection comoving with rate H, where Q = -6 H^2/c^2).
- 2a. Metric static to leading order inside the galaxy; X^0 = T(t, r), X^i = R(t, r) n^i arbitrary. Vary the metric (tt, tr, rr, angular) and read
  the terms that multiply dF/dr. With F static these must vanish wherever dF/dr is not zero, up to metric time-derivatives, whose size is printed.
- 2b. Solve those conditions for T and R. Ask whether a connection with a non-zero expansion rate can live where dF/dr is not zero, and what the
  joined solution (law inside, comoving outside) looks like.
- KEPT if nu_eff is within 0.1 dex of nu at y = 0.1 (FQ1's line) for some joined solution; LAW LOST otherwise.
- Controls: for constant F the equations hold for every T, R (then f(Q) is GR); the comoving connection gives Q = -6 H^2.

## What ends it
The breaker is 2: if dF/dr times the expansion rate must vanish, the law (which needs F to vary) and a comoving exterior exclude each other.
Class covered by a fail: static spherical galaxy, spherically symmetric connection. Anything outside it is listed as not covered.
MUTATE: H = 0 (no expansion) must turn the word of gate 2 to LAW KEPT and exit 1.

## Expected, by hand, before any script
Gate 1 passes at leading weak-field order. In gate 2 the tr equation should read dF/dr (r v' - v) = 0 for connection rate v(r), which excludes
v = H. Expected word FAILS AT 2 on both footings (0.9). This was sketched by hand before this commit; no script has been run.
