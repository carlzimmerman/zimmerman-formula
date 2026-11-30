# SSG1 FROZEN CRITERIA: does a galaxy of individually screened stars sum to the a0 law? (2026-11-30)

Frozen before any script or number of this lane. Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Not theory closed. Cold dark energy is a gravitating field component, never a particle. Nothing here says the data
favour the framework or LCDM.

## Question

QX17C (closure_2026_11_06/QX17C_fd_spherical_solver/, RESULT.md "Isolated point Sun, far field") finds that an
isolated point Sun recovers only 0.71 (canonical) / 0.67 (alt) of the law at 10^3 L_* and calls granularity open;
PAPER70 (qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex, line 103) repeats it. SSG1 asks:
does a population of N individually screened point masses (a spherical, bulge-like system; a disc of stars) give, at
1, 3, 10, 30 kpc, the coarse-grained field of the smooth law (the g(g_N) SPARC uses), or a deficit like the lone
star's?

## Inputs (paths)

- Weak-field static equation, scaled exactly as QX17C (qx17c.py docstring, `residual`): s = r/L_*, Y = K|P|/a0,
  (1/2) d F'(Z)/ds = fW(Y) - G, fW(Y) = Y/(1 - Y), G = g_N + Y (spherical), Z = div Y in L_* units; raw stiffness
  F'(Z) = Z (QX17C), adopted blend F'(Z) = Z_b f'(Z/Z_b) (PAPER70 line 62; f from
  action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json, built as CQB1 S1 builds it).
- Three-dimensional form used here (same equation, no new term): fW(|Y|) Yhat = G + (1/2) grad F'(chi), chi = div Y,
  div G = rho + chi, curl G = 0. With psi defined by grad psi = fW(|Y|) Yhat, Y = grad psi / (1 + |grad psi|) and
  lap psi - chi - (1/2) lap F'(chi) = rho (raw branch). The (1 + gamma_L Pi) factor and P.A inside Pi are dropped
  (relative size ~ 1e-13 and ~ 1e-7 at galactic radii; stated in RESULT as a limit), and mu_K = 0 as in QX17C.
- Footings: canonical a0 9.3603e-11, L_* 21.7 pc; alt a0 1.1312e-10, L_* 22.9 pc (QX17C's FOOT). b = rho_DE =
  a0^2 / (kappa^2 c^2 G) on each footing (CQB1 U1), Z_b = 4 pi G rho_DE L_* / a0.
- Reference systems (this lane's, fixed now): S, a Hernquist stellar sphere M = 5e10 Msun, a = 1 kpc; D, an
  exponential disc M_d = 5e10 Msun, R_d = 3 kpc, sech^2 half-thickness z_0 = 0.3 kpc (midplane rho = Sigma / (2 z_0)),
  field set from the spherical-equivalent enclosed mass (a stated approximation). Stars of 0.5 Msun (primary) and
  1 Msun (reported). The smooth background phantom rho_ph from the spherical law.

## Method

1. **Analytic (linear response about the galaxy's own field).** Linearise about the local background grad psi = x0.
   The Fourier symbol of the screened response is chi/rho = m / (1 - m + q^2 m / 2) (q in 1/L_*), m = c^2/(1+x0)^2 +
   (1-c^2)/(1+x0), c the cosine to the field (the record's C6 / CQ2 kernel). Its q -> 0 limit is the unscreened law's.
   So each star's phantom is moved to a cloud of size lambda ~ L_*/sqrt(2 x0 (x0+2)) to L_*/sqrt(2 x0), not removed.
   The mean field departs from the smooth law only at second order in the stellar fluctuation of grad psi: the
   prediction PT2 = (1/2) d2Y : <eta eta>, with <eta eta> from the Poisson power n M^2 through the symbol.
2. **Scales.** Star spacing n^(-1/3) vs lambda vs L_*; the lone star's recovery radius r_rec = L_*^2 / (2 r_M),
   r_M = sqrt(G M / a0); the volume fraction of each star's "Newtonian bubble" r_eq = sqrt(G M / g_gal); the star's
   hedgehog |grad psi| <= G M / (nu L_*^2) against x0; the margin Pi / b of the blend at each radius.
3. **Numerical, reduced problem.** A periodic 3D cell (a patch of the galaxy) with uniform mean grad psi = x0, the
   coarse density subtracted (patch Jeans step), Poisson-placed point stars (CIC), solved fully nonlinearly
   (FFT-preconditioned iteration, raw or blend F'). Readout per patch: g0 = x0 - <Y> (mean Newtonian field; the uniform
   mode of Y counted as longitudinal, as in the smooth law in a uniform field), and
   **R = |x0| / G_law(|g0|)**, G_law(g) = [g + sqrt(g^2 + 4 g)] / 2 (a0 units). R = 1 is the smooth law.
   Patches at 1, 3, 10, 30 kpc of S and D, both footings, real stellar masses. Plus a boosted-granule series (granule
   mass 0.5 Msun x 10^k at fixed rho) to give the solver a measurable second-order signal and test PT2.
4. **Spherical solver** (QX17C's discretisation, rewritten here with F' general) for the lone-star known answer and,
   recorded, the lone Sun under the adopted blend.

## Readout

R at 1, 3, 10, 30 kpc for S and D, per footing, at real stellar masses (0.5 Msun primary), from the 3D patch (and PT2
beside it).

## Verdict words (per footing)

- **SUMS TO THE LAW** iff |R - 1| <= 1e-3 at all 8 (system, radius) points, the solves converge (relative residual
  <= 1e-10 of the source scale; R changes by <= 1e-4 under the grid and box checks), and KA1-KA4 pass.
- **DEFICIT (line)** iff R < 1 - 1e-3 at any point under the same conditions; the line is printed.
- **EXCESS (line)** iff R > 1 + 1e-3 at any point, likewise.
- **NOT EVALUABLE** iff a known answer fails or a solve does not converge.

## Known answers

- **KA1 (lone star).** The spherical solver in raw mode reproduces QX17C's isolated-Sun g/g_lawS at 10^3 L_*, 0.71 /
  0.67, within 0.01, and its six-point table within 2 % relative.
- **KA2 (N = 1, linear).** One light star in the 3D cell: the converged nonlinear chi agrees with the record's linear
  kernel (the symbol above, evaluated on the same grid) to 1e-3 relative in L2.
- **KA3 (unscreened / smooth limit).** A cell with no stars gives R = 1 to 1e-12, screened and unscreened; a cell with
  one long-wavelength density mode (wavelength >= 10 lambda) gives a screened response equal to the unscreened law's
  to 2 % (the (q lambda)^2 correction).
- **KA4 (PT2).** In the boosted series, wherever 1e-5 <= |R - 1| <= 1e-2, the numerical R - 1 agrees with PT2 within
  20 %.

## Wrong twins (must bite)

- **MT1 (linear superposition of lone-star fields).** Sum, linearly, the isolated screened single-star field of KA1
  (the lone star's g(d) profile) over the stars of S and of D, and read the ratio to the smooth law at 1, 3, 10, 30
  kpc. It must differ from 1 by more than 10 % at every radius (bites).
- **MT2 (solver twin, Y linearised).** Replace Y(grad psi) by its linearisation about x0 in the 3D cell. The boosted
  series must lose its second-order signal (|R - 1| < 1e-9) and so fail KA4 (bites).

## Recorded, not gated

The lone Sun under the adopted blend (spherical, both footings) at 1, 3, 10, 30, 100, 1000 L_*; the margin
min(Pi)/b in each patch; star counts per lambda^3; 1 Msun stars.

## Priors (stated before any number)

Hand estimates made while reading (no script): stars are perturbations on the galaxy's own field (hedgehog ~ 3e-6 a0
per Msun against x0 ~ 0.1-10); Pi/b ~ 1e4 at the Sun (CQB1 found 4.9e4-6.4e4), so the blend is the raw quadratic
branch in galaxies; lambda ~ 5-40 pc against star spacing 0.3-20 pc; expected |R - 1| ~ 1e-8 to 1e-5, sign a
deficit (Y is concave). Expected words: SUMS TO THE LAW on both footings. A second expectation, from the same reading:
QX17C ran the raw stiffness (its criteria predate the blend's adoption by a day), and under the blend the lone Sun's
screening switches off beyond about 5 kpc, where its phantom density falls below rho_DE; that is recorded, not gated.

## What had been seen

The lead session's brief for this lane; QX17C's FROZEN_CRITERIA, RESULT, qx17c.py and qx17c.out; neon_push
START_HERE.md and 01_THEORY.md; PAPER70 lines 62, 101-103, 112-115, 134; CQB1 RESULT lines 1-80 and cqb1.py lines
170-330; CQ2's cq2.py header and Route F kernel; the blend's form.json. No number of this lane.

## Compute

At most 4 processes, one thread each (OMP etc. = 1), nice 10, RSS < 1 GB each (3D cells <= 160^3), preemptible
(checkpoint per completed patch, SIGTERM handler), df -h / checked before each launch (stop under 20 GiB). Lean 4
certificate (SSG1.lean) for the algebraic cores with a MUTATE twin (SSG1_MUTATE.lean) that must fail, compiled as SLP1.
