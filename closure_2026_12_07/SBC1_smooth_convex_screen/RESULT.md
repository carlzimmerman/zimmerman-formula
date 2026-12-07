# SBC1 RESULT: a smooth (C-infinity) rational screen in place of form B's Pi^6 blend

Criteria `FROZEN_CRITERIA.md` (local e4e085940e, origin cba882a998), committed and pushed alone before any script or
number. Departures: D1 (method, before the graded run; local 8ab493499a, origin 0ec35c0829): a boundary-stability rule
for the radial BVP. D2 (post result; local 5a74b6b995): a code defect in control K5 (nan from -inf - -inf). D3 (post
result; local cd8b1d3940, no rerun): with the nan gone, K5 still fails because its frozen known answer was mis-specified
(G meets RTS1's quadratic only as 1 - 1/q^4), so item 6 reads GRADER FAILED as frozen. Run 1 is kept as
`sbc1_run1.out`; the graded outputs are `sbc1.out` / `sbc1.json` (run 2, after D2). Run 2 reproduces every item number
and word of run 1 (diff outside the K5 and exit lines: none).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Cold dark energy is a
gravitating field component, never a particle. **Adopts nothing.** The candidate is the outside model Neon's.

## FINAL WORD: FAILS AT 1 on both scale choices (soft-side Hadamard); item 6 GRADER FAILED (K5, D3)

The candidate: G(Pi) = c_G K L*^2 Pi^6/(b^4 + Pi^4), L* = 25 pc, in place of gamma_L F(Pi). **c_G = 1/4** (decided by
hand before any number: RTS1's large-Pi stiffness is K L*^2 Pi^2/4; Neon's 1/2 doubles it, the same as
L*_eff = 35.36 pc). Scales b1 = rho_DE (RTS1's) and b2 = a0/(K L*) = 2.48e7 / 2.05e7 x rho_DE.

| item | b1 = rho_DE | b2 = a0/(K L*) | deciding numbers |
|---|---|---|---|
| 1a convexity | **HOLDS** | **HOLDS** | G'' = c_G K L*^2 u^4 (30 + 2u^8)/(1+u^4)^3 (Neon's formula, sympy-exact); > 0 for Pi != 0; G(0) = G'(0) = G''(0) = 0; g - q^2/2 -> 0 at c_G = 1/4; leaf functional convex |
| **1b soft side (X3's test)** | **SOFT-SIDE HADAMARD** | **SOFT-SIDE HADAMARD** | c^2 = (s0 + rho_d) gamma_L G''(s0): at rho_d = 0, c^2/(gamma_L b) = -3841/9826, -2, -8672/4913 at s0/b = -1/2, -1, -2. Growth sqrt\|c^2\| k, unbounded in k: sqrt\|c^2\| = 1.71 / 2.06 m/s (b1), 8.5e3 / 9.3e3 m/s (b2) at s0 = -b |
| 1 | **FAILS AT 1** | **FAILS AT 1** | |
| 2 c_T | **PASSES** | **PASSES** | exact eps^2 TT action, both polarizations, generic lapse and P: principal coefficients identically 0, no derivative coupling to h; max \|dv\| at 10 Hz 2.2e-31 / 3.2e-31 vs 7e-16 |
| 3 Minkowski / FRW | **UNCHANGED** | **UNCHANGED** | G'' (0) = 0: GDS1 / X14 dispersion is form B's; form B's rho0 < 0 class (RGR1, CAN1) NOT REMOVED |
| 4 DOF | **3 DOF (DOF1 LEVEL)** | same | Pi (4D, P^0 = 0) equals the 3D slice divergence, orders eps^0-2: identically 0 |
| 5 Solar System | **PASSES (CARRIED EXACTLY)** | **PASSES (BRACKET, NOT A SOLVE)** | b1: q_min 6.37e4 / 4.92e4, eps 1.8e-19 / 5.1e-19, Q2 = 1.65e-34 / 1.40e-34 (RTS1/C6's). b2: r* 1.31 / 1.25 pc (34 / 35 r_M), Q2 in [1.8e-34, 1.13e-30] / [1.7e-34, 1.12e-30] vs pass line 0.9e-27. Mars 0.159, Saturn 0.032 of their bounds (both b) |
| 5a Neon's G'(Pi) = GM/r | HOLDS | HOLDS | w r/GM = 1.000000 / 0.99999 at 1 / 10 AU; for b2 it falls to 1/2 at 4.8e5 / 4.6e5 AU (2.3 pc) |
| 6 SPARC | **GRADER FAILED** (K5; D3). Reading beside: FAILS AT 6 (2 Newtonian points) | **GRADER FAILED** (K5; D3). Reading beside: FAILS AT 6 (1 point) | b1: tercile medians -3e-06 / -4e-05 / -8e-07 dex (identical to RTS1's own blend, which gives the same 2 points); b2: median -9e-13 dex, CamB innermost -2.7e-4 dex at q 0.17 (Neon's "u ~ 0.125, ~2.4e-4" roughly reproduced) |

**Reading of item 6 (D2 / D3, not a word):** the failing points are the innermost radii of DDO 64 (0.100 kpc) and, at b1,
UGC 7577 (0.190 kpc), where the frozen first-order estimator (CAN2 1c, one-sided differences) is outside its range
(|delta g/g| >~ 0.5). RTS1's adopted blend gives the same points: it is form B's 25 pc screen on this estimator,
not something G adds.

## What is new, and what it means

- **New on the record:** an even, C-infinity, globally convex stiffness and the scale b2 = a0/(K L*), graded.
- **Neon got right:** the second derivative formula; convexity; c_T = 1 exactly (as CAN2 found for its screen);
  Minkowski unchanged; the spherical relation G'(Pi) = GM/r inside the screen; Solar-System passes, with b2 putting the
  screen in its q^6 regime outside ~25 AU yet keeping L_eff >= 1.3 pc out to r*.
- **What Neon missed, and kills it:** X3 (2026-10-23, B2-S) showed that any stiffness with F'' > 0 on Pi < 0 makes the
  frozen-coefficient sound speed squared negative there, c^2 = (Pi + rho_d) gamma_L F''(Pi) < 0 at Pi < -rho_d: a
  Hadamard (unbounded-in-k) instability. That is why form B's blend is one-sided (AC21: f = 0 for q <= 0). An even G
  is convex on both sides and so reintroduces exactly that instability. Global convexity of the static leaf functional
  (true) is not hyperbolicity of the dynamics. The record's Pi < 0 regions include the outer globulars'
  external-field lobes (X3, 180-1555 pc); positive dust rho_d > |Pi| would cure it locally (X3's qualifier).
- **The one-sided variant G+ = G Theta(Pi)** (information, 1c) passes 1b but is C^5 at Pi = 0, not C-infinity, and
  c(w) = (5/2) w - (30/13)(...) w^(13/5) + ...: AC21 T1's hypothesis (i) is NOT MET (C^2, not C^3 in w). Its items 2-6
  read as G's wherever Pi >= 0 (Cassini and SPARC are). It would be an AC20/AC21-family member needing its own 3D
  well-posedness lane, not a new route.

So the screen is **not a new route to closure**: it is form B's screen with the one property the record already
showed it cannot have. Rules 5 and 6 are untouched by any screen change.

## Checks

- Controls: K1 (c_G), K2 (X3's symbol: -0.058058 eps gamma_L reproduced), K3 (RTS1 blend hedgehog at Mars
  2.2307e-16, ratio 1.00000), K4 (law at 1 kpc to 1.4e-6), KC (C6's L*^-3 to 0.3 %): PASS. K5 FAILS on both footings
  (L* = 0 part and the non-finite points pass; G vs the blend 1.2e-4 / 1.3e-4 dex against a mis-specified 1e-6): item 6
  GRADER FAILED (D3). The run therefore exits 1, as the script's rule (any control failed) requires.
- MUTATE (`sbc1_MUTATE.out`): M1 c_G = 1/2 fails K1; M2 one-sided G+ flips 1b to HYPERBOLIC ON BOTH SIDES; M3 the
  Christoffel-built |D_i P_j|^2 gives a nonzero principal coefficient (item 2 FAILS LOCALLY); exit 1.
- Lean: `SBC1.lean` exit 0 (word logic on the printed numbers, the c^2 = -2 instance, final word);
  `SBC1_MUTATE.lean` exit 1 (planted "soft side hyperbolic" and "item 1 passes", both refused).
- One thread, nice 15; run 1 612 s, run 2 517 s; MUTATE 3.7 s (items 5 and 6 skipped).
