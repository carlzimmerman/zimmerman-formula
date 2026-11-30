# SSG1: does a galaxy of individually screened stars sum to the a0 law? (2026-11-30)

**WORD [canonical]: SUMS TO THE LAW.** The largest |R - 1| over the 8 points (sphere S and disc D at 1, 3, 10 and 30 kpc) is 6.4e-9. The line was 1e-3.

**WORD [alt]: SUMS TO THE LAW.** The largest |R - 1| is 6.8e-9. The line was 1e-3.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Not theory closed. Adopts nothing. Cold dark energy is a gravitating
field component, never a particle. Nothing here says the data favour the framework or LCDM.

Criteria: `FROZEN_CRITERIA.md`, commit b257d549f9 (sha256 96400558…, 2026-11-30T01:41:07Z), committed alone before any
script. Every known answer passes and both twins bite. Every real-star solve converged (residual <= 1e-10), and the grid
and box checks move R by at most 3.6e-9 against a line of 1e-4.

## The answer, and why

A star inside a galaxy is not a lone star. It sits in the galaxy's own field x0 = g/a0, which is 0.29 to 20 at
1-30 kpc. Linearised about that field, the screened response of the phantom to a density mode is
chi/rho = m / (1 - m + q^2 m / 2). This is the record's C6 / CQ2 kernel, with m = (1 - c^2)/(1 + x0) + c^2/(1 + x0)^2.

At q -> 0 that response is exactly the law's (Lean `response_q0`). At finite q it is smaller (Lean `screened_le_law`).
So screening does not remove any star's phantom. It moves it into a cloud of size lambda, and the cloud carries the
law's total (Lean `yukawa_total`). Here lambda = L* / sqrt(2 x0 (x0 + 2)) along the field and L* / sqrt(2 x0) across it
(Lean `lam_par`, `lam_perp`), which is 0.7 to 30 pc.

Since the response is linear, the coarse-grained field is the smooth law at first order, exactly. The only correction
is second order in each star's fluctuation of grad psi. Its sign is a deficit, because Y = x/(1+x) is concave (Lean
`Y_concave_pair`, `Y_transverse_le`). Its size is tiny, because a star's hedgehog is G M / (nu L*^2), only 7e-6 to
3e-5 of x0.

The lone star (QX17C) is the exception. With no background field, its own field x(r) goes to 0, and its cloud size
L*/sqrt(2 x(r)) grows as sqrt(r). It recovers the law only beyond r_rec = L*^2 / (2 r_M), which is about 6 kpc for the
Sun and 8.6 / 10.6 kpc for a 0.5 Msun star (Lean `lone_recovery_product`, `lone_recovery_scaling`). That is why it reads
0.71 / 0.67 at 22 kpc. In a galaxy, the background field takes over from the star's own field beyond
r_eq = sqrt(G M / g), which is 0.006 to 0.05 pc. So no star in a galaxy is ever in the lone-star regime at the radii
that matter.

The screened regions are not small cores. Each lambda^3 holds 0.2 to 1,350 stars, so the regions overlap entirely. That
does no harm, because the blend sits on its quadratic (linear-operator) branch throughout: the smallest Pi/b in any patch
is 4.0e3 (the 30 kpc disc, alt) to 1.1e6, so F' = Pi exactly. "Raw minus blend" is 0 in every patch.

## Numbers (stars of 0.5 Msun, blend stiffness, periodic patch 128^3, box 16 lambda_perp)

R = |x0| / G_law(|x0 - <Y>|). R = 1 is the smooth law SPARC uses.

| footing | system | r / kpc | x0 | rho* (Msun/pc^3) | spacing / pc | lambda par / perp (pc) | stars per lambda^3 | min Pi/b | **R - 1** | PT2, same grid | PT2, infinite medium | R - 1, 1 Msun stars |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| canonical | S | 1 | 19.57 | 0.995 | 0.80 | 0.75 / 3.5 | 83 | 1.1e6 | -8.0e-11 | -8.0e-11 | -1.1e-10 | -2.0e-10 |
| canonical | S | 3 | 5.50 | 0.041 | 2.3 | 2.4 / 6.5 | 23 | 3.0e5 | -9.3e-11 | -9.3e-11 | -1.2e-10 | -1.4e-10 |
| canonical | S | 10 | 1.15 | 6.0e-4 | 9.4 | 8.1 / 14 | 3.5 | 4.6e4 | -7.5e-11 | -7.5e-11 | -1.1e-10 | -1.4e-10 |
| canonical | S | 30 | 0.32 | 8.9e-6 | 38 | 18 / 27 | 0.36 | 5.7e3 | -4.5e-11 | -4.5e-11 | -7.3e-11 | -1.2e-10 |
| canonical | D | 1 | 4.13 | 1.06 | 0.78 | 3.1 / 7.6 | 910 | 9.0e5 | -3.7e-9 | -3.7e-9 | -6.2e-9 | -8.6e-9 |
| canonical | D | 3 | 2.93 | 0.54 | 0.97 | 4.0 / 9.0 | 780 | 2.3e5 | -4.0e-9 | -4.0e-9 | -7.8e-9 | -1.2e-8 |
| canonical | D | 10 | 1.17 | 0.053 | 2.1 | 8.0 / 14 | 301 | 2.9e4 | -6.4e-9 | -6.4e-9 | -9.1e-9 | -1.2e-8 |
| canonical | D | 30 | 0.33 | 6.7e-5 | 20 | 17 / 27 | 2.5 | 5.2e3 | -3.4e-10 | -3.4e-10 | -4.9e-10 | -5.7e-10 |
| alt | S | 1 | 16.35 | 0.995 | 0.80 | 0.94 / 4.0 | 128 | 9.1e5 | -7.0e-11 | -7.0e-11 | -1.1e-10 | -1.5e-10 |
| alt | S | 3 | 4.68 | 0.041 | 2.3 | 2.9 / 7.5 | 35 | 2.4e5 | -7.9e-11 | -7.9e-11 | -1.1e-10 | -1.5e-10 |
| alt | S | 10 | 1.01 | 6.0e-4 | 9.4 | 9.3 / 16 | 5.0 | 3.5e4 | -6.2e-11 | -6.2e-11 | -1.0e-10 | -1.3e-10 |
| alt | S | 30 | 0.29 | 8.9e-6 | 38 | 20 / 30 | 0.49 | 4.3e3 | -4.2e-11 | -4.2e-11 | -6.7e-11 | -7.9e-11 |
| alt | D | 1 | 3.53 | 1.06 | 0.78 | 3.7 / 8.6 | 1,350 | 7.3e5 | -5.3e-9 | -5.3e-9 | -6.1e-9 | -7.3e-9 |
| alt | D | 3 | 2.53 | 0.54 | 0.97 | 4.8 / 10 | 1,150 | 1.9e5 | -4.7e-9 | -4.7e-9 | -7.5e-9 | -9.3e-9 |
| alt | D | 10 | 1.03 | 0.053 | 2.1 | 9.2 / 16 | 428 | 2.5e4 | -6.8e-9 | -6.8e-9 | -8.5e-9 | -9.1e-9 |
| alt | D | 30 | 0.30 | 6.7e-5 | 20 | 20 / 30 | 3.5 | 4.0e3 | -3.0e-10 | -3.0e-10 | -4.5e-10 | -6.8e-10 |

The full table, with the grid and box changes, is in `ssg1_summary.out`. The grid change (N 96) is at most 2.4e-11 and
the box change (24 lambda) at most 3.6e-9.

The infinite-medium PT2 is 1.2 to 2 times the patch value. The patch leaves out fluctuations larger than its box, which
is the estimate made before the run. Either is about six orders of magnitude inside the line.

The shift is linear in the stellar mass at fixed density (Lean `variance_scaling`). The boosted granules show this from
0.5 to 5e4 Msun: R - 1 reaches about -6e-4 only for granules of 5e4 Msun. Clumping into star clusters is therefore still
far inside 1e-3 at these densities. This is a reading of the boosted series, not a graded row (see AMENDMENTS).

## Known answers (all PASS)

- **KA1, lone star.** In QX17C's mode, the spherical solver reproduces the isolated Sun at 10^3 L*: 0.7072 / 0.6690
  against QX17C's 0.7072 / 0.6690. The largest relative difference over the six-point table is 2.4e-6 / 2.2e-6. The raw
  (max(Pi, 0)) mode is identical, since Z > 0 everywhere.
- **KA2, N = 1.** For one light star in the 3D cell, the nonlinear chi matches the record's linear kernel to 5.5e-9
  (L2, relative).
- **KA3a.** A cell with no stars gives |R - 1| <= 4.4e-16, screened and unscreened.
- **KA3b.** For a long-wavelength mode (60 lambda), the screened response over the unscreened response is 0.9892 at
  x0 0.3, 1 and 5, as 1/(1 + (q lambda)^2) predicts. The line was 2 %.
- **KA4.** The boosted series on validation patches (x0 0.3, 1, 4, 20) gives 9 converged points with |R - 1| between
  1e-5 and 1e-2. On each, the numerical R - 1 matches PT2 to at most 0.6 %. The line was 20 %.

## Twins (both BITE)

- **MT1, linear superposition of lone-star fields.** Summing each star's isolated phantom field linearly over S and D
  gives 2.3e3 to 3.0e5 times the law (canonical, raw) and 86 to 1.8e5 (alt). Linear superposition is not the law. A
  galaxy does not see the sum of lone-star fields, so the lone star's 0.71 cannot be "summed" into a galaxy deficit.
  (The blend rows of MT1 use lone-star profiles that are not grid-converged; see Limits. The raw rows bite on their own.)
- **MT2, Y linearised.** |R - 1| = 0 to round-off at every boosted point (line 1e-9), where the true Y gives up to 0.18.
  So KA4 cannot pass under MT2.

## Recorded, not gated

- **The lone Sun under the adopted blend has no number.** QX17C ran the raw stiffness: its criteria are dated
  2026-11-06, and the blend was adopted 2026-11-07. So 0.71 / 0.67 is the raw-stiffness number, not the adopted action's.
  In that raw solution, the lone Sun's Pi falls below b = rho_DE at 3.0 kpc (140 L*) canonical and 2.1 kpc (91 L*) alt.
  Beyond those radii the blend's screening switches off.
  - The spherical Newton solver with the blend gives no grid-converged lone-Sun solution at four grid densities.
    `ssg1_sph_blend_probe.out` shows Newton residuals from 1e-12 to 0.9, negative Y, and min Z down to -2e5 b.
  - At 10^3 L* the converged grids read 1.000 (canonical npd 500, alt npd 2000), but neighbouring grids disagree. No
    lone-Sun number under the blend is claimed.
- **Memory.** Each 3D process had a peak memory footprint of 0.23-0.32 GB (`/usr/bin/time -l`). macOS's "maximum
  resident set size" reads 0.8-2.6 GB for the same processes. A live `footprint` reading was 62 MB while ps showed
  1.6 GB, so that figure counts reclaimable pages.

## Said plainly

The single-star deficit does not carry over to galaxies.

A lone Sun reaches only 0.71 of the law at 22 kpc. Nothing else's field is there, so its own screening reaches out
about 6 kpc before the law takes over. In a galaxy, every star sits in the galaxy's field, which is near a0 at kpc
radii. That shrinks each star's screening cloud to 1-30 pc and keeps its effect small. Inside the cloud the star's
phantom is spread out, not deleted, and the cloud carries the law's full amount.

So the field between and around the stars, averaged over a few tens of parsecs, is the smooth law sourced by the
averaged density. The leftover is a deficit of about 1e-10 (sphere) to 7e-9 (disc), on both footings.

The open line QX17C and PAPER70 (line 103) left can be closed for the static weak-field equation. Granularity does not
spoil the law at 1-30 kpc in this action. Separately, QX17C's 0.71 / 0.67 belongs to the raw stiffness, not the adopted
blend.

## Limits

- **Equations.** These are the static weak-field equations of QX17C with mu_K = 0. The factor (1 + gamma_L Pi) and P.A
  inside Pi are dropped; their sizes are about 1e-13 and 1e-7 at these radii. No GR, no time dependence, no stellar
  motions.
- **Reference systems.** The patches use the frozen reference systems only. The field is set from the spherical-equivalent
  enclosed mass, and the disc's local medium is treated as a 3D patch. The disc's half-thickness (300 pc) is 10 to 400
  times lambda; a stellar layer thinner than lambda is not tested. Gas is smooth and adds nothing granular.
- **Patch.** The patch's uniform Y is counted as longitudinal, as in the smooth law in a uniform field. Fluctuations
  larger than the box are missing; the PT2 for an infinite medium bounds them (a factor 2 at most).
- **Negative phantom regions.** Where the smooth phantom falls below b (sign changes of a flattened system's phantom),
  the blend unscreens. The stars are then unscreened law sources, which this lane did not compute. None of the 16
  patches is in such a region (min Pi/b >= 4.0e3).
- **Outside this lane.** Non-radial stability (the blend's open limit) is not touched here. Neither are the joint
  (rule 6) or any data.
- **Lean.** It certifies the algebra the lane uses, not the physics, and no number or label.

## Files

- `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`: the criteria, committed alone (b257d549f9).
- `ssg1_common.py`: constants, the blend from form.json and the reference systems.
- `ssg1_sph.py`: KA1, the lone-star profiles and MT1. Outputs `ssg1_sph.json`, `ssg1_sph.out`; logs `run_sph.log`,
  `run_sph_time.txt`.
- `ssg1_sph_blend_probe.py`, `ssg1_sph_blend_probe.out`: the lone Sun under the blend, grid study.
- `ssg1_patch.py`: the 3D patch solver and the tasks canonical, alt, ka and mt2. Outputs `ssg1_patch_*.json`,
  `ssg1_patch_*.out`; logs `run_patch_*.log`, `run_patch_*_time.txt`.
- `ssg1_summary.py`, `ssg1_summary.out`, `ssg1_summary.json`: the verdict rule applied.
- `SSG1.lean`, `compile.txt`: 15 theorems; exit 0, no error, no sorry.
- `SSG1_MUTATE.lean`, `compile_MUTATE.txt`: every statement falsified; exit 1, an error inside each of the 15 theorems.
- `attempt1_roundoff_floor/`: the first launch, stopped. See AMENDMENTS.
- `AMENDMENTS.md`, `run_commands.txt`.

Wall time: about 12.5 minutes for the four 3D processes running in parallel (743 s the longest). The spherical part took
25 s, the blend probe about 1 minute and Lean about 1 minute.
