# NFS1 RESULT: the adopted action's own field equation around a galaxy with neighbours (scratch, untracked, 2026-11-19)

Criteria `FROZEN_CRITERIA.md` sha256 d14de2e10f1deb73...; amendments A1 11e549be... (solver damping 0.3, residual outside
3 sigma of body centres), A2 (SC3 degenerate as frozen, replaced), A3 (task 3 on N = 128 for budget), A4 (K = 16); all
hashes in `criteria.sha256`. kappa = 1/2 FITTED; not theory closed. Footings canonical / alt, never pooled. Adopts nothing.
Nothing here says the data favour the framework. Cold dark energy is a gravitating field component, never a particle.

## Equation solved
`closure_2026_11_06/EQUATIONS_IN_ORDER.md` row 2.5 with mu_K = 0 in galaxies (line 24):
div[mu(|grad psi|/a0) grad psi] = 4 pi G (rho_b - mean), mu(x) = x/(1+x) (row 2.3), lensing phi = psi (row 7.1). The Pi^6
blend stiffness leaves statics unchanged (row 8.3, addendum 11-07); the Lstar floor (>= 22 pc) is far below the grid.
This is form A's static limit (EFR1: the full external-field effect is "FORCED by the action's static limit"). New FFT
Helmholtz solver (`nfs1_core.py`): periodic cube, source mean removed (treatment T1, "law acts on the departure from
the mean"), Gaussian bodies. Stack: the isotropic-LOS lens-centred DeltaSigma needs only the spherical flux mass about
the lens (exact identity), projected with a constant-slope tail beyond 0.42 L.

## Solver checks (main grid L 8 Mpc, N 256, h 31 kpc; both footings identical to 4 decimals)
- SC1 single mass: flux-mass ratio vs exact law 1.000 to 0.5 Mpc, 0.995 at 1.0, 0.985 at 1.5, 0.972 at 1.9 Mpc; max
  dev 0.0335 over [0.094, 2.0] -> FAILS the frozen 3 % (periodic mean removal near L/4); projected DeltaSigma within
  0.29 % to R = 1 Mpc (PASS), 1.5 % at 2.2 Mpc.
- SC2 equal pair at 0.2 Mpc, r 0.8-1.6 Mpc: halo / total-mass law 0.998-0.987 (PASS, 1.7 %); halo / linear sum
  0.703-0.697 (the deep 1/sqrt 2): the equation gives the total-mass far field, not the sum.
- SC4 wrong mu 2x/(1+2x): dev 0.316 / 0.289 -> fails SC1 as required.
- SC3 (A2) Newton: superposition through the pipeline 3e-14 / 1e-14 (PASS); grid vs analytic (a = b in a linear
  theory) 3.1 % / 8.4 % of max|a| -> FAIL of the 3 % gate: a grid-vs-analytic systematic of up to ~0.08 of (a) at the
  outermost radii, carried into s as a systematic.
- All joint solves converged below 1e-4 (13-15 iterations); late-poor task-3 realisations reached 9.3e-4 at worst.

## Task 2: s = (sol - b)/(a - b), increments in units of the isolated law DeltaSigma (canonical; alt identical to 0.001)
| config | d_sol | d_a | d_b | s_stack |
|---|---|---|---|---|
| one equal neighbour 0.2 Mpc | +0.256 | +0.688 | +0.289 | -0.08 |
| 0.5 Mpc | +0.144 | +0.436 | +0.181 | -0.14 |
| 1 Mpc | +0.066 | +0.250 | +0.103 | -0.25 |
| 2 Mpc | -0.006 | +0.077 | +0.015 | -0.35 |
| N 3 (seeds 1-3) | -0.017 / -0.018 / -0.013 | +0.097 / +0.080 / +0.121 | -0.005 / -0.001 / +0.016 | -0.12 / -0.21 / -0.28 |
| N 10 (seeds 11-13) | -0.002 / +0.012 / -0.085 | +0.384 / +0.468 / +0.359 | +0.057 / +0.078 / -0.009 | -0.18 / -0.17 / -0.21 |
Mean s_stack -0.200 (C1 -0.207, C2 -0.195), both footings. Per radius (d = 0.2 Mpc): s -0.67, -0.86, -0.31, -0.17,
-0.05, -0.01, 0.00, +0.01 at R 0.09, 0.15, 0.23, 0.36, 0.57, 0.90, 1.41, 2.22 Mpc: beyond the neighbour the solution
equals the total-field bracket; near R ~ d it falls BELOW it (the neighbour's field cuts the lens's own halo). Full
per-R tables in `nfs1_run_task2.out`. Box / resolution: s_stack C1 d1 -0.254 (main) / -0.238 (N 128) / -0.246 (L 16);
C2 N10 s11 -0.181 / -0.226 / -0.190: moves < 0.05.

## Task 3: SLS1's neighbour excess, deprojected, solved (N 128, K 16; T1)
Frozen deprojection (isotropic, 12 shells 0.02-3 Mpc, nothing beyond 3 Mpc) turns the projected deficit into 3D holes
of -0.6e11 (1.3-2 Mpc) and -1.7e11 (2-3 Mpc) per early lens (-2.9e11 in 2-3 Mpc for poor halves).
- Early all: d_sol -0.120 +- 0.060, d_a -0.072 +- 0.105, d_b -0.019 +- 0.073 (N 256 K 4: -0.231 / -0.232 / -0.147, +-0.11):
  a and b not separated, s_stack meaningless (+1.9 / +0.99). Early A after neighbours: sol 2.01 (alt 1.83).
- Late all: d_sol -0.244, d_a -0.304, d_b -0.149; A after: sol 1.68 (alt 1.54).
- Rich / poor (early): predicted sol 1.818, b 1.831, a 4.73 vs observed 1.665 +- 0.1375: residual 0.916 +- 0.076 ->
  REPRODUCES by the frozen rule, but bracket (b) does the same and (a) overshoots 2.8x: the call is carried by the
  deprojected deficit holes at 1.3-3 Mpc, not by the field equation's handling of neighbours. Late: sol 1.83 vs
  observed 1.008 +- 0.26 (fails, ungraded).
- POST HOC sensitivity (shells beyond 1.3 Mpc dropped, `nfs1_task3_N128_K16_rmax1.301.out`): early d_sol +0.095,
  d_a +0.245, d_b +0.103 (SLS1's projected (a): +0.171); rich / poor sol 1.340, b 1.350, a 1.986; residual 1.242 +-
  0.103 (PARTLY). Late rich / poor sol 1.31.
- So the task-3 verdict depends wholly on where the measured projected deficit sits in 3D (real holes near the lens
  vs a selection effect along the line of sight). In every variant the solution tracks (b) within the noise.
- T3 (ungraded): letting the law act on the cosmic mean baryons inside 3 Mpc gives d +0.12 on average but +1.8 at 3 Mpc:
  the mean must be removed (as form B's cosmology does) or the outer profile is wrecked.

## Verdicts (canonical / alt)
- Neighbour handling: TOTAL FIELD / TOTAL FIELD (s_stack -0.20 / -0.20, every configuration -0.08 to -0.35; box and
  resolution move it < 0.05). Not object by object; slightly below the summed-field bracket.
- Environment trend: frozen rule reads REPRODUCES / REPRODUCES (residual 0.916 +- 0.076), flagged NOT ROBUST: (b)
  gives the same, the inner-only post-hoc variant gives PARTLY (1.24 +- 0.10), and the answer is set by the 3D placement
  of the deficit, not by the equation. On SLS1's own projected brackets (b ~ 0), s = -0.20 predicts rich / poor about
  (1 - 0.105)/(1 + 0.034) = 0.87: DOES NOT REPRODUCE; the observed 1.665 +- 0.1375 needs s = 0.82 +- 0.15 there.

## Design constraint
If the environment trend is the neighbours' own extra gravity (SLS1's surviving reading), the adopted field equation
cannot carry it: its non-linearity merges neighbours into the total field (s -0.20, need about 0.8, a gap of ~6 sigma
on SLS1's projected brackets). A second rule must make each galaxy's halo an additive, object-carried source:
each galaxy keeps its own conserved halo charge, gravitating as mass and adding linearly through Poisson, with no
merging by the J(Y) non-linearity and no external-field cut of the lens's own halo near a neighbour. In the six rules
this is rules 2, 4 and 5 read literally ("the halo is the charge itself and gravitates and lenses as mass"; "a halo is
made of the charge its region brought"): the charge, not the field non-linearity, would set lensing beyond ~0.2 Mpc of
a neighbour. Form B (no external field effect) is already closer to this than form A. Not graded; not adopted.

## Assumptions leaned on
Periodic mean-removed box (T1); Gaussian bodies (sigma 47 kpc main); isotropic-LOS stack identity; per-ln R stack
weights instead of SLS1's per-lens g_bar weights; constant-slope tail beyond 3.36 Mpc (L 8); isotropic deprojection with
nothing beyond 3 Mpc; neighbour masses from SLS1's catalogue (flux-limited, uncorrected); one lens mass per type.

## Not run / not verified
SLS1's exact fit weights; an isolated-boundary solver (vacuum limit only via the L 16 box test); task 3 at N 256 beyond
K = 4 for one group; any treatment of the deficit as a line-of-sight selection effect in 3D. Wall time: checks 12 s
(plus ~1 min before the A2 fix), task 2 1622 s, tests 409 s, task 3 568 s, N 256 headline 211 s, post hoc 383 s.
