# QW7_HYDROSTATIC_FLUID: REPORT

Criteria: `FROZEN_CRITERIA.md`, committed alone before any script or number (local 3568deb278, pushed 82ee9a26dd).
Departures D1-D5 are in `DEPARTURES.md`. qwen_4_push wave 2026-12-12. kappa = 1/2, 5.41 and L* are FITTED. The
footings are never pooled. This lane adopts nothing and changes no gate word.

## Word: **NEW ASSUMPTION; FAIL** (both footings, not fragile)

**The mechanism.** A minority isothermal fluid (p = c_s^2 rho) sits in hydrostatic equilibrium in each system's
law potential, with rho = rho_inf exp(-dPhi / c_s^2). It gravitates Newtonianly and is self-gravitating. It adds
central mass that switches on smoothly with potential depth.

**The fit.** Fitted on X-COP, it wants:
- c_s = 649 km/s (canonical) / 676 km/s (alt);
- eps = 1, the edge of the frozen box: a cosmic density equal to the critical density, 3.4 x Omega_m.

At that density 427/652 G13a clusters and all 7 X-COP clusters have **no equilibrium** (the Bonnor-Ebert branch).
The fluid then sits on the SIS cap 2 c_s^2 r / G: extended, not central. That is the outward-mass failure again.

| id | regime | canonical | alt |
|---|---|---|---|
| H1 | X-COP (fitted) | **FAIL** mean +0.082, rms 0.115 | PASS +0.050 / 0.095 (on the line) |
| H2 | G13a, 15 keys x 4 cells | **FAIL** 8-9/15: overshoots. G-OUT-M3 -2.43 / -2.62 / -2.70 / -2.87, G-OUT-all -3.93 .. -4.13, plus M2, Mall, T1-T2 | **FAIL** 8/15: G-OUT-M3 -3.75 .. -4.16, G-OUT-all -4.65 .. -4.90 |
| H3 | SLACS Chabrier | **FAIL** z -4.32, UNDER (the fluid adds dB <= 7e-4: v_Phi ~ 580 km/s is below c_s) | **FAIL** z -3.96 |
| H4 | SPARC G10a | PASS 0.054090 (law 0.054087) | PASS 0.053724 |
| H5 | KiDS RAR | FAIL as frozen (point masses, D5); PASS with finite profiles (d chi2 -11.5) | FAIL frozen; PASS D5 (-9.4) |
| H6 | Ly-alpha | **FAIL** f = eps / Om = 3.36 (line 0.01) | **FAIL** 3.36 |
| H7 | BBN | PASS (w = 4.7e-6, Delta N_eff = 0) | PASS (5.1e-6) |
| H8 | MW K_z | FAIL as frozen (point mass, 507 Msun/pc^2, D5); PASS with a finite profile (~3e-4) | FAIL frozen; PASS D5 |

**Why it fails.**
- The fluid gathers in proportion to exp(depth / c_s^2), so its amount rises steeply with cluster mass. Once its
  reservoir is large enough to fill X-COP, the most massive clusters go unstable and overfill. This is CCC1's
  overshoot of the outer stack G-OUT-all, now with a smooth switch-on instead of a step.
- Galaxies and SLACS sit below c_s and get almost nothing. That is why SLACS at Chabrier stays short.
- The reservoir needed is more than all the matter in the universe, which Ly-alpha forbids.

**P-LYA (information only).** With eps held at the Ly-alpha cap (0.002976):
- c_s 507 / 528 km/s;
- X-COP FAILS: +0.179 / 0.197 and +0.145 / 0.167;
- G13a: 11-12/15. G-OUT-M3 is +2.44 / +2.19 / +2.14 / +1.93 (canonical) and +1.47 / +1.26 / +1.15 / +0.98 (alt),
  against the base +4.41 / +4.07. MID-T3 and MID-b stay over, and alt G-OUT-all reaches -2.29 .. -2.48.
- SLACS unchanged.

This is the honest best case: legal in cosmology, it moves the top cluster tercile about halfway and fixes nothing
else.

## Twins and controls

| item | result |
|---|---|
| KA1 deep-MOND test fluid | PASS, max rel 1.38e-5 (D1) |
| KA2 isothermal Lane-Emden to SIS | PASS, mean ratio 0.994 |
| K0 (CCC1 loaders, SLACS, SPARC, KiDS, X-COP law 0.4675 / 0.4345, G13a base +4.408134 / +4.073681, G13a law = MMR1, K-zero G13a 0) | all PASS |
| T1 eps -> 1e-12 | BITES: X-COP returns to the law alone (+0.467 / +0.434), FAIL |
| T2 c_s / 3 | BITES (KiDS, MW as frozen). Under the D5 profiles it is not re-graded |
| TF bracket (no self-gravity) | H1 -0.75 / -0.76; G13a 2/15, Z of order -1e16: the test fluid diverges in deep wells. It also fails, so no H2-H5 flip: **not fragile** |

## Status in (A)

NEW ASSUMPTION. The hydrostatics follow from Euler's equation; the fluid, c_s and eps are put in by hand. Like
(A)'s own held carrier (n = 1), this n = infinity member is densest where the potential is deepest. Neither member
puts the right amount of mass in massive centres without overfilling the outer cluster stack.

## Files

- `hsf_solver.py`: the solver.
- `hsf_main.py` with `hsf_main.out` / `.json`: H1, H3-H8, twins, TF bracket, P-LYA.
- `hsf_clusters.py` with `hsf_clusters.out` / `.json`: H2.
- `hsf_galaxy_fix.py` with `.out` / `.json`: D5.
- `run_*.txt`: captures.
