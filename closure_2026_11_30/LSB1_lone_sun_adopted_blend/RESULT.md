# LSB1: the lone Sun under the ADOPTED Pi^6 blend (2026-11-30)

**WORD AS FROZEN [canonical] and [alt]: the word CONVERGED does not stand as frozen, because known answer KA2 FAILS.**
Every convergence rule holds (C1-C5), and the independent shooting agrees. But one frozen known answer, KA2, fails.
It is not a solver failure. The premise frozen into KA2 was wrong (see below and AMENDMENTS A1). NO CONVERGED SOLUTION
does not apply either, since that word needs C1-C4 to fail. So no frozen word stands.

**POST HOC reading (AMENDMENTS A1), not a frozen word:** CONVERGED: RATIO **0.99984** (canonical) / **0.99996** (alt)
at 10^3 L*.

**UNIQUE (convex).** The discrete equations are the gradient of a convex energy. That gradient identity was checked
on a corrected rerun of KA4 (AMENDMENTS D2). The Lean algebra compiles with exit 0.

**SOLAR SYSTEM LINES PASS** on both footings: planets, Cassini, and Oort S1, S2 and S3. The adopted values are the same
as the raw ones.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Not theory closed. Adopts nothing. Cold dark energy is a gravitating
field component, never a particle. Nothing here says the data favour the framework or LCDM.

Criteria: `FROZEN_CRITERIA.md`, commit a61670c4bb (sha256 01a3fc5f..., 2026-11-30T02:31:39Z), committed alone before
any script.

## The ratio table (g / g_lawS; s_out 1e7 pc, npd 4000; raw = QX17C's stiffness, same solver)

| point | canonical adopted | canonical raw | alt adopted | alt raw |
|---|---|---|---|---|
| 10 L* | 0.017652 | 0.01772 | 0.015201 | 0.01531 |
| 10^2 L* | 0.149107 | 0.15640 | 0.116358 | 0.13713 |
| **10^3 L*** | **0.999845** | 0.70720 | **0.999963** | 0.66887 |
| 10^4 L* | 1.000000 | 0.97145 | 1.000000 | 0.96679 |
| 1 kpc | 0.075625 | 0.07716 | 0.061710 | 0.06372 |
| 3 kpc | 0.187576 | 0.20647 | 0.137109 | 0.17384 |
| 10 kpc | 0.590027 | 0.49241 | 0.660766 | 0.43547 |

L* = 21.7 pc (canonical) and 22.9 pc (alt). So 10^3 L* is 21.7 / 22.9 kpc.

## What the field looks like, and why

- **Inside about 2-3 kpc.** The phantom density Pi is above b = rho_DE, so the blend is exactly the raw quadratic there.
  The Solar-System hedgehog is untouched: a0 Y = G M / L*^2 to 1e-6 at 10 AU.
- **Where Pi falls below b.** This happens at 127.5 L* (2.77 kpc) canonical and 82.6 L* (1.89 kpc) alt. The raw
  solution's crossing reproduces SSG1's figures: 3.02 / 2.07 kpc against 3.0 / 2.1. From there the stiffness F'' falls
  through the blend layer, and on the pure-power branch (Pi < b/2) as (Pi/b)^4. The pure-power branch starts at
  4.30 / 3.08 kpc.
- **The local screening length goes to 0.** lambda^2 = F''/(2 V''). So the field leaves screening much faster than in
  the raw solution:
  - the 10-90 % rise of the ratio spans ln-width 2.33 / 2.00, against 3.86 / 3.86 raw;
  - the rise runs from 65 to 668 L* (canonical) and 78 to 575 L* (alt).
- **Two consequences.**
  - Between about 1.5 and 5 kpc, the adopted field is a little more screened than the raw one. For example, at 3 kpc it
    is 0.188 against 0.206, and 0.137 against 0.174.
  - Beyond about 7 kpc it is much closer to the law: 0.59 / 0.66 against 0.49 / 0.44 at 10 kpc, and 0.9998 / 1.0000
    against 0.71 / 0.67 at 10^3 L*.
  - The law is met to 1e-7 beyond 49 / 42 kpc, where the solution's own Pi < b/100.
- **Y and Pi stay positive.** Y >= 0 and Pi > 0 everywhere: min Y is 3.2e-9 / 2.4e-9, and min Pi/b is 2.4e-7 / 1.8e-7.

**Sharpness (T3; POST HOC detail in A2).**
- The field is smooth. The largest |d ln(g/g_lawS)/d ln s| is 1.33 (at 398 L*) and 1.45 (at 294 L*), grid-converged.
  The raw value is 0.97.
- There is one sharp feature, and it is in the phantom density, not the field. At Pi of about 0.9 b, the blend's f''
  has a deep minimum (0.0057 at q = 0.908). Pi therefore drops through q 0.88-0.93 over about 2e-4 in ln s
  (about 0.6 pc).
- This happens at 2.87 kpc (canonical) and 1.97 kpc (alt).
- The step is narrower than the grid spacing, so the raw second derivative of ln g does not converge: 53 / 82 / 123 at
  npd 1000 / 2000 / 4000. Averaged over 0.05 in ln s, it is 6.7 on every grid.
- It is a finite-width step, not a discontinuity: f'' > 0 there, and the problem stays strictly convex.

**Uniqueness.**
- The node equations are exactly the gradient of E = sum h sm2 F(Z)/2 + sum H s^2 V(Y), with
  V(Y) = U(|Y|) - Y^2/2 - gN Y.
- V'' = |Y|(2 - |Y|)/(1 - |Y|)^2 >= 0, strict for Y != 0 (Lean `Vpp_nonneg`, `Vpp_pos`). F is convex: the record's
  C^4 convex blend, with f'' >= 0.0057 > 0 on the layer.
- So E is convex, and any solution is its unique minimiser.
- The direct start converges to the same solution as the continuation from raw, to 4.9e-13 / 4.0e-11.

**Why SSG1 found no converged solution.** There are two reasons.
- The plain damped Newton does not converge from a direct start, even with the right W (residual 1.0 after 399
  iterations here too).
- SSG1's code uses Wp = Y/(1 - Y). That differs from the action's isotropic Y/(1 - |Y|) for Y < 0 (Lean
  `nonodd_differs`). Off-solution iterates that go negative then see a non-convex potential.

MT3 shows this. With the non-odd W, the direct plain Newton fails on most grids, with negative Y (down to -3e-5) and
wrong ratios (1.10 or 0.0000 at 10^3 L*). The continuation from raw converges with that same W to the same solution,
because the true solution has Y > 0 everywhere. So SSG1's 1.000 on its converged grids was right. Its other grids were
off-solution iterates, not other solutions.

## Convergence (all hold, both footings)

| rule | canonical | alt | line |
|---|---|---|---|
| C1 Newton, max scaled residual over the 12-run ladder | 8.3e-11 | 9.6e-11 | 1e-10 |
| C1b 50-digit mpmath residual on the double solution (5,940 nodes) | 1.9e-12 | 2.2e-12 | 1e-10 |
| C2 grid (npd 2000 -> 4000), max over T1 | 1.0e-6 | 1.1e-6 | 1e-4 |
| C3 outer edge (1e5 / 1e6 / 1e7 pc), max over T1 | 3.4e-7 | 1.6e-7 | 1e-4 |
| C4 direct start vs continuation (LM globalisation, D1) | 4.9e-13 | 4.0e-11 | 1e-6 |
| C5 mpmath shooting (dps 40) vs M1 | reaches 1140 L*; max 2.6e-5 over its profile; 10^3 L* 0.999845 vs 0.999845 | reaches 976 L* (not 10^3 L*); max 2.6e-5 | 1e-4 |

At the table points, the C5 differences are 3e-6 to 9.4e-5 (canonical) and 2e-6 to 6.4e-5 (alt). They include the
log-interpolation of M2's thinned profile. The dps 80 reruns reach 10^3 L* (0.999845 / 0.999963, equal to M1's to 1e-6)
but are not graded (D1).

Cancellation is handled in three ways:
- Wp - Y is computed as Y|Y|/(1 - |Y|) directly;
- V'' as |Y|(2 - |Y|)/(1 - |Y|)^2;
- V by its series.

The 50-digit re-evaluation shows no round-off floor.

## Solar System lines (lone spherical Sun; the record's values reused; identical raw and adopted)

| line | canonical | alt | bound |
|---|---|---|---|
| Earth, a0 Y at 1 AU | 2.961e-16 (0.034) | 2.659e-16 (0.031) | 8.7e-15 m/s^2 |
| Mars, 1.524 AU | 2.961e-16 (0.211) | 2.659e-16 (0.190) | 1.4e-15 m/s^2 |
| Saturn, 9.58 AU | 2.961e-16 (0.042) | 2.659e-16 (0.038) | 7.0e-15 m/s^2 |
| Cassini Q_eff (l = 2) at 9.58 AU | 0 by symmetry (radial gradient 1.9e-35 s^-2, info) | 0 (1.7e-35) | 5.2e-27 s^-2 |
| Oort S3 (VNT1), max over 1e4-1e5 AU | 4.99e-4 | 4.48e-4 | PASS <= 1e-3 |
| Oort S1, S2 (non-central) | 0 by symmetry | 0 | 1e-3 |

The anomaly is the constant hedgehog G M / L*^2, which matches VNT1's 2.97e-16 / 2.67e-16. S3 matches VNT1's
5.00e-4 / 4.50e-4. Mars is the tightest, at 0.21 / 0.19 of its line.

The lone Sun has no Galactic field. So the record's l = 2 Cassini and non-central Oort gates, which come from the
external field, are trivially 0 here. They are graded in MS3 / VNT1 for the Sun in the Galaxy.

## Known answers

- **KA1 PASS.** The raw limit (theta = 0) reproduces QX17C: 0.7072 / 0.6690 at 10^3 L*, with six-point max rel
  2.4e-6 / 2.2e-6.
- **KA2 FAIL as frozen.** Beyond the law's own Z_S < b/10 (713 / 586 L*), |ratio - 1| reaches 5.4e-2 / 8.5e-2, against
  a line of 1e-3. While Y catches up, the solution's own Pi stays above the law's: 0.156 b against 0.100 b at 713 L*.
  So the stiffness is not yet off where KA2 assumed. Independent shooting agrees there to 2.6e-5. POST HOC (A1): beyond
  the solution's own Pi < b/100, the deviation is 1e-7.
- **KA3 PASS.** a0 Y / (G M / L*^2) at 10 AU = 1.000000, raw and adopted.
- **KA4.** In-run FAIL (rel 1.0 / 2.2), from a faulty check with one coarse step; D2 explains it. The corrected rerun,
  with Richardson-extrapolated random directions, gives **PASS**: 3.8e-8 / 1.0e-7, line 1e-6.

## Twins

- **MT1 BITES (b = 0, raw).** 0.7072 / 0.6689 against 0.9998 / 1.0000 at 10^3 L*.
- **MT2 BITES (concave F).** It does not converge (LM residual 8.6e-3 / 1.1e-2). The second variation along an
  oscillating direction is negative (-1.2e-13 / -6.4e-14, against +1.2e-13 / +6.4e-14 for the adopted F). The energy
  loses convexity.
- **MT3 (diagnostic).** The non-odd W reproduces SSG1's failure mode under a direct start, as described above.
- **Lean MUTATE:** exit 1, with an error inside each of the 12 theorems.

## Said plainly

Under the stiffness the owner adopted, the lone Sun is screened out to about 2-3 kpc, exactly as before. Then its
screening switches off over a few kpc, and its field rejoins the a0 law by about 20 kpc (0.93 at 15 kpc). At 10^3 L* (22 kpc) it is
at 0.9998 (canonical) or 1.0000 (alt) of the law, not 0.71 / 0.67. That old figure belongs to the raw stiffness.

The solution exists and is unique, because the energy is convex. It converges on every grid and edge tested, and an
independent arbitrary-precision shooting agrees with it.

SSG1's trouble came from its solver path and from a sign-blind W term, not from the problem.

The switch-off leaves one narrow step, a sub-parsec drop of the dark-energy field's Pi near 0.9 b at 2-3 kpc, where
the blend is nearly flat. The field itself stays smooth.

The Solar System sees only the hedgehog G M / L*^2, unchanged, and it passes every line the record uses.

One frozen known answer failed, because its premise was wrong. So the frozen word does not stand, and the 0.9998 /
1.0000 is a POST HOC reading.

## Limits

- **Equations.** Static weak field, mu_K = 0, spherical, isolated (no Galactic field), uniform-ball Sun. No GR, no
  time dependence, no motion. Non-radial (l >= 1) stability is not touched (the blend's open limit).
- **The odd W.** It is the action's (PAPER70 W(K|P|)). The QX17C / SSG1 code form differs only for Y < 0, which the
  solution never reaches.
- **M2.** It uses a sharp-edged ball against M1's tanh edge, which matters only near R_sun. It reaches 976 L* on alt.
  The raw M2 runs are not a valid test (D1).
- **The step at Pi ~ 0.9 b** is not resolved by the grid. Its width (about 2e-4 in ln s) is an estimate from
  Phi'/F''. The ratios are integrals and do not depend on it at the 1e-6 level.
- **Lean** certifies the algebra the lane uses (cancellation-free forms, the sign of V'', W's oddness, the law root, the
  quadratic and power branches, the hedgehog, the S3 identity). It does not certify the convexity of the blend's
  pieces, the solver, or any number or label.

## Files

- `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`: the criteria, committed alone (a61670c4bb).
- `lsb1_core.py`: the solver core (blend from SSG1 / AC21 form.json, odd W, energy, Newton, LM).
- `lsb1_run.py`, `lsb1_run.out`, `lsb1_run.json`, `run_main_time.txt`: M1, M1', T1-T4, KA1-KA4, Solar System, MT1-MT3.
- `lsb1_shoot.py`, `shoot_dps40/`, `shoot_dps80/`, `run_shoot.out`, `run_shoot80.out`, `run_shoot*_time.txt`: M2.
- `lsb1_compare.py`, `lsb1_run_helpers.py`, `lsb1_compare_shoot_dps40.*` (C5, graded), `lsb1_compare_shoot_dps80.*`
  (recorded).
- `lsb1_ka4.py`, `lsb1_ka4.out`, `lsb1_ka4.json`: the KA4 rerun (D2).
- `lsb1_posthoc.py`, `lsb1_posthoc.out`, `lsb1_posthoc.json`: POST HOC A1-A3.
- `LSB1.lean`, `compile.txt`: 12 theorems, exit 0. `LSB1_MUTATE.lean`, `compile_MUTATE.txt`: exit 1, 12 errors.
- `AMENDMENTS.md`, `run_commands.txt`.

Compute: the main run took 1802 s (0.37 GB maximum RSS). M2 took 103 + 327 + 69 + 66 s at dps 40, and 1384 + 155 s at
dps 80. Everything ran on one thread at nice 10, at most 2 processes.
