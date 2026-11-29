# SKA1 FROZEN CRITERIA: a mutation engine over the held-state energy term (Newtonian order, spherical)

Written 2026-11-22 before any SKA1 number. Scratch lane, untracked (commit freeze). Cold dark energy is a gravitating field
component, never a particle. Footings never pooled (gates below are in a0 units and footing-free; Stage B runs both).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.

## 1. Question

SKE1 (same day, AMENDMENTS D1, A2, A3, D2) found the wall: under any count switch, 0.5-2.8 M_b of unconverted cold
charge ("dust") sits inside R_k, and the held charge builds the law around baryons PLUS that dust (RAR +0.11 to +0.23
dex), against SLR1 H8 (extra mass <= 0.19-0.33 M_b). The adopted held energy is E_W = Int r^2 w(s_h) dr, w(s) = -s -
ln(1-s), s_h = S_held(<r)/r^2 (a0 units). SKA1 mutates the LOCAL energy density e(s_h, s_d, y) (s_d = S_dust(<r)/r^2,
y = g_N/a0 from the baryons) and asks: is there a term that passes every gate below?

## 2. Mechanics (how a term acts; fixed before the search)

E = Int r^2 e(s_h, s_d, y) dr. A held shell is pushed outward by r^2 [e(s_h^above, s_d, y) - e(s_h^below, s_d, y)]/dq,
a dust shell by r^2 [e(s_h, s_d^above, y) - e(s_h, s_d^below, y)]/dq (the exact derivative of E, as in STP1). A baryon
tracer feels an extra outward e_y = de/dy, so the observed acceleration is g_obs = y + s_h + s_d - e_y. Held static
equilibrium: e_h(s_h, s_d, y) = y + s_h + s_d.

## 3. Gates (Stage A, on grids; all must hold)

- **G4 reduction:** e(s_h, 0, y) = w(s_h) (|diff| <= 1e-10): the adopted action where there is no dust.
- **G2 cold elsewhere:** e(0, s_d, y) = 0 (|.| <= 1e-12): no held charge -> dust and baryons feel nothing new (cosmic
  background, first infall, Solar System untouched).
- **G1 law on the baryons alone:** for y on 41 log points in [1e-3, 10] and s_d on 8 points in [0, min(3y, 0.3)] with
  s_law(y) - s_d >= 0.02: exactly one root s_h in (0, 1) of the held equilibrium (scanned on 2000 points + bisection), and
  |log10(g_obs / g_law(y))| <= 0.02 dex, g_law = y + s_law(y), s_law = (-y + sqrt(y^2 + 4y))/2.
- **G3 health:** the Hessian of e in (s_h, s_d) is positive definite (min eigenvalue > 0) on s_h in {1e-3 ... 0.95}
  (40 log points), s_d in {0, 1e-3 ... 0.3} (20 points), y grid. Reason: gravity depends only on the total charge, so a
  relative held/dust displacement at fixed total is resisted only by e; a negative direction is a segregation
  instability at the dynamical rate.

## 4. Grammar

e = R + sum_j c_j T_j, roots R0 = w(s_h), R1 = w(s_h + s_d) - w(s_d); up to three corrections from
T1 s_h s_d, T2 s_h s_d^2, T3 s_h^2 s_d, T4 s_d w'(s_h), T5 s_d^2 w''(s_h), T6 s_h s_d y, T7 s_h s_d/(1-s_h),
T8 s_h s_d^2/(1-s_h)^2, T9 s_d (w'(s_h) - s_h), T10 s_h s_d sqrt(y), T11 s_h^2 s_d^2, T12 s_h s_d^2 y;
c_j in {-2, -1, -1/2, 1/2, 1, 2}. Every T_j vanishes when s_h = 0 or s_d = 0, so G4 and G2 hold by construction for both
roots (checked anyway). Gates are evaluated cheapest-first; the first failing gate is recorded.

## 5. Words

- **TERM PASSES ALL (Stage A)** for each e passing G1-G4; each goes to Stage B.
- Stage B (formation, survivors only): SKE1's harness (apo, k 2, sink F1 A 1, N_sh 500) with the term's forces on held AND
  dust shells; KiDS cells 9.4 / 10.45 / 10.7 / 10.9, both footings. Word FORMS ON THE BARYONS if every cell has
  G-STOP and G-HEALTH (SKE1 definitions) and |RAR offset| <= 0.05 dex at r = x_k {0.25, 0.5, 0.7}.
- Engine word: **FOUND** (>= 1 term passes Stage A and Stage B) / **NO TERM PASSES** (none). If none passes Stage A, the
  record of which gate each candidate failed is the result; a symbolic check of the edge condition (det of the Hessian
  at s_h -> 0) is reported beside.
- Post hoc (labelled, never the word): the cheapest relaxation and its price, and a Stage-B run of the R1 root as a
  diagnostic of what the dynamics does with it.

## 6. Limits

Newtonian order, spherical, local energies in the enclosed-field variables only (no gradients, no velocity dependence,
no memory beyond the held/dust label). Baryons are a fixed Plummer potential in Stage B (their reaction is not evolved).
Supply as SKE1 (RRG1 reference). A Stage-A pass is a candidate for a covariant derivation, not a result.
