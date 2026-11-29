# CLA4 RESULT: is CLA3's fall of the delivered dwarf charge with softening two-body relaxation or physics? (2026-11-22)

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing file
edited (CLA3's scripts copied and changed here; CLA3's runs, draws and grade json read only). Criteria `FROZEN_CRITERIA.md`,
sha256 09dc0208979fedef4dcc84dbe4f4e6ca0879229e5589a4b27c50ae8e6bff104a, frozen 2026-11-22T19:12:04Z, before any production
run. Amendments A1, A2 before any graded number; A3 POST HOC (run order only). Not blind (CLA3 read in full). Cold dark
energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2,
never pooled (all log ratios below agree between footings to 1e-4 dex; absolute D differ).

## 1. Words

**Lane word: NO VERDICT on both footings** (KA-S fails), and behind it **NOT DECIDED**.

| | canonical | alt |
|---|---|---|
| primary word (frozen rules 2-6) | NOT DECIDED | NOT DECIDED |
| known answers | KA1-KA3 pass; **KA-S FAIL** (smooth control falls -11 % with softening under the exact kernel); KA-K FAIL (continuum only) | same |
| MUTATE MU-R (applicable) | formally "bites" (NOT DECIDED -> NOT DECIDED (FALL NOT REPRODUCED)), but the injected heating did **not** read RELAXATION ARTEFACT: the twin did not show the rules can see relaxation | same |
| continuum D at 9.4 / 9.0 | NOT AVAILABLE (E4, N2a never ran: budget) | NOT AVAILABLE |

**Plainly.** The fall is real for this code and is not two-body relaxation in the way relaxation would have to work, but
the frozen test could not call it PHYSICAL either.
- With the exact kernel and the field fixed so rung 2 is the rung-0 field plus finer modes, the fall from (eps_c, N_g 44) to
  (eps_c / 2.25, N_g 58) is still there: -17.7 % over six seeds (sigma 0.037 dex); -28 % on CLA3's three ladder seeds.
- At fixed softening and the identical field, 4x more particles moves D by +0.6 % (mean, sigma 0.026 dex). The median
  is -5.5 %: five of six seeds move down by 0.5-7 %, one (seed 16) goes up by 35 %. If relaxation made the fall, 4x N had
  to undo at least three quarters of it (+16 % or more). The 95 % upper bound on the N response is +11 %. So the frozen
  PHYSICAL line (below +7.6 %, half of relaxation's minimum) is missed because of seed 16. Relaxation as the whole cause is
  disfavoured: the N-response point estimate is 3 % of the fall (phi +0.03).
- At z 0.3, 4x N lowers D by a further 14-17 %, the opposite of relaxation.
- Going finer in softening (eps_c / 3.375, two seeds) lowers D another 7.5 % at z 0 (-12 % at z 0.3). The trend has not
  stopped.
- New and important: the **smooth control S also falls** (-10 / -12 % for k 2 / 3 at z 0) when the softening shrinks
  under the exact kernel. CLA3 (old kernel) saw S flat. So "the fall comes only from the clumps" no longer holds. Part of
  the softening dependence belongs to the collapse with a central baryon point itself. KA-S was frozen to catch exactly
  this, and it is why the lane reads NO VERDICT.
- Two-body relaxation is small where D is set. r_conv (relaxation time = age) is 4-12 kpc in every run against R_3 =
  32-38 kpc. In the isolated equilibrium halo at the rung-2 particle mass, M(<R_3) moves +1.2 % in 12.8 Gyr. Its energy
  diffusion does scale as 1/N (ratio 3.95), but it does not move the mass at R_3.

Two numerical defects in CLA3 were found and removed. Neither is relaxation (section 4).
- CLA3's frequency map re-drew the +-7, +-14, +-28 modes at N_g 58.
- CLA3's float32 force kernel had 0.2-0.8 % errors, because the halos sit 300-440 kpc from the origin.
The fall survives both fixes.

## 2. N-ladder and softening ladder (log M_b 9.4, z 0, each run at its own mass; canonical D_2 / D_3, alt in brackets)

| seed (own log M_b) | R0: eps_c, N_g 44 (m_p 1.45e7) | R2: eps_c / 2.25, N_g 58 (6.3e6) | N2b: eps_c / 2.25, N_g 92 (1.6e6) | E3: eps_c / 3.375, N_g 66 | R2/R0 (lbar) | N2b/R2 (lbar) |
|---|---|---|---|---|---|---|
| 0 (9.36) | 0.772 / 0.763 (0.701 / 0.692) | 0.656 / 0.597 (0.596 / 0.541) | 0.601 / 0.564 (0.545 / 0.511) | 0.596 / 0.534 | -18.5 % | -7.0 % |
| 8 (9.51) | 0.883 / 0.891 (0.801 / 0.808) | 0.702 / 0.641 (0.637 / 0.582) | 0.660 / 0.610 (0.599 / 0.553) | 0.659 / 0.615 | -24.3 % | -5.4 % |
| 16 (9.47) | 1.262 / 1.234 (1.146 / 1.120) | 0.767 / 0.739 (0.696 / 0.671) | 1.055 / 0.983 (0.958 / 0.892) | - | -39.7 % | +35.3 % |
| 19 (9.48) | 1.003 / 1.008 (0.911 / 0.914) | 0.816 / 0.783 (0.740 / 0.710) | 0.777 / 0.732 (0.706 / 0.664) | - | -20.5 % | -5.6 % |
| 21 (9.53) | 1.007 / 1.024 (0.914 / 0.929) | 0.974 / 0.964 (0.884 / 0.875) | 0.967 / 0.962 (0.878 / 0.873) | - | -4.5 % | -0.5 % |
| 23 (9.56) | 0.840 / 0.898 (0.763 / 0.815) | 0.934 / 0.980 (0.848 / 0.889) | 0.859 / 0.919 (0.779 / 0.834) | - | +10.1 % | -7.2 % |
| geometric mean | 0.949 / 0.959 (0.861 / 0.870) | 0.800 / 0.771 (0.726 / 0.699) | 0.804 / 0.776 (0.730 / 0.704) | 0.627 / 0.573 (2 seeds) | **-17.7 %** | **+0.6 %** |

Primary statistic (z 0, mean of k 2 and 3, six seeds), identical on both footings:
- Delta_eps = -0.0845 dex (sigma 0.0365); Delta_N = +0.0027 dex (sigma 0.0261); phi = +0.03.
- Relaxation line: Delta_N - 1.645 sigma = -0.040, so it is not > 0.
- Physical line: Delta_N + 1.645 sigma = +0.046, which is not < 0.0317. -> **NOT DECIDED**.

Per cell (reported, same rules):
- z 0 k 2: fall -15.7 %, N x 4 +0.5 % (NOT DECIDED).
- z 0 k 3: fall -19.6 %, N x 4 +0.7 % (NOT DECIDED).
- z 0.3 k 2: fall -6.1 %, N x 4 -14.2 %.
- z 0.3 k 3: fall -7.0 %, N x 4 -16.7 %. Both z 0.3 cells read FALL NOT REPRODUCED (seed 16 rises +15 % there).

On CLA3's three ladder seeds alone, the step R2 -> E3 (eps / 1.5 more) is -7.5 % at z 0 and -12 % at z 0.3.
Crossed fractions f_k stay at 0.83-0.99, except where seed 23 (a merger-caught centre) has f near 0.
Not run (budget, section 6): R1, N1b, F0, N2a, E4, M, R2c3, 9.0, and the unheated S N x 4.

## 3. Relaxation diagnostics

- **r_conv (t_relax = age), z 0:** 9.9-11.6 kpc at R0; 7.0-10.5 at R2; 4.1-6.9 at N2b. The Power et al. (2003) radius
  (kappa 0.6) is 2.7-8.0 kpc. R_3 is 32-38 kpc and R_2 41-48 kpc. **The region that sets D_k is outside r_conv in every
  run**, by a factor of 3 to 9.
- **Isolated equilibrium Hernquist halo**, evolved 13.8 Gyr. Changes are from 1 Gyr to 13.8 Gyr, for particles inside R_3
  at 1 Gyr:

  | run | particle mass / softening | M(<R_3) | M(<10 kpc) | M(<2 eps) | rms dE/abs(E) | rms dL/L |
  |---|---|---|---|---|---|---|
  | I0 | rung 0 | -0.27 % | -1.0 % | -18 % | 0.072 | 0.26 |
  | I2 | rung 2 | +1.18 % | -2.7 % | -30 % | 0.062 | 0.19 |
  | I2x4 | rung-2 mass / 4 | -0.14 % | +1.9 % | -2.8 % | 0.031 | 0.10 |

  - The I2 / I2x4 ratio of the mean dE^2 is 3.95. That is the 1/N signature of relaxation, and it is measurable.
  - Relaxation flattens the centre inside 2 eps (about 1.6 kpc) at rung-2 mass, but it does not move the mass at R_3.
  - The isolated check (|dM3(I2)| <= 0.03) passes.
  - Clumps of 272 / 1088 particles: dM -5.5 % / -1.2 %, energy diffusion 0.28 / 0.19 (dE^2 ratio 1.7). Small clumps are
    strongly collisional at this mass. This is the one route left for relaxation to act, during assembly. The N-ladder
    measures its net effect on D and finds it does not raise D.

## 4. Known answers, CLA3 defects found, MUTATE

| check | result |
|---|---|
| KA1-KA3 (setup copy identical to cla3_setup.json) | PASS |
| KA-K: new-kernel R0 vs CLA3 R0, lbar z 0 | FAIL: mean +0.092 dex. Seeds 0, 8, 19, 21 are within 0.01 dex; seed 16 is +0.099 and seed 23 +0.468 (merger timing is chaotic). Used only for the continuum |
| KA-S: S (58, eps_c / 2.25) - S (44, eps_c), lbar z 0, limit 0.03 dex | **FAIL: -0.051 dex** (D_2 0.479 -> 0.430, D_3 0.473 -> 0.417 canonical). Lane NO VERDICT |
| CLA3 frequency map (pre-freeze) | at N_g 58, frequencies +-7, +-14, +-28 took the noise of +-6, +-13, +-27, so CLA3's rung 2 was partly a different realisation. With the fix (map "fix"), R2's dR_rand is 0.4499 vs R0's 0.4500 (CLA3's rung 2: 0.416). The fixed-field fall is larger, not smaller (-28 % vs CLA3's -10 to -27 % on the same seeds) |
| CLA3 kernel error (A1, cla4_forcecheck.out) | median relative force error 0.2-0.3 % at eps_c and 0.3-0.8 % at eps_c / 2.25 inside 33 kpc (p99 up to 2.7 %). The halo centres are 315-443 kpc from the origin. The fused kernel has 7e-7 |
| MU-R (heated S, A = 1) | SH0 -> SH2 -7.1 %, SH2 -> SH2N +0.3 % -> NOT DECIDED (FALL NOT REPRODUCED). The heating lowered S by 6-8 % at R0 but produced no N recovery. The twin was too weak to emulate relaxation. It changed the word only formally, so it does not show the rules would detect relaxation. Stated plainly: no RELAXATION-ARTEFACT known answer exists in this lane |
| MU-P (N2b := R2) | NOT DECIDED (unchanged). Not applicable |

## 5. Continuum value

NOT AVAILABLE by the frozen rule. It needs R2, N2a, N2b, E3 and E4 on at least three seeds. Only E3 ran, on two seeds.
Reported only, not graded: at 9.4 the six-seed geometric mean at the finest complete rung (R2 = N2b, own masses, median
log M_b 9.48, above the target) is 0.80 / 0.77 canonical (0.73 / 0.70 alt) for k 2 / 3 at z 0. The two E3 seeds sit
0.63 / 0.57. Scaled to the exact mass, CLA3's rung-0 fit (0.786 / 0.790 canonical) times the R0 -> R2 -> E3 steps gives
about 0.60 / 0.58 canonical (0.54 / 0.52 alt). Every finer softening lowers D. No rung is converged. Nothing here points
to a continuum above 0.794: the band is not cleared at any available resolution, but no bound can be stated. 9.0 was not
run.

## 6. Compute (logs/spent.json, logs/nbody.log, every job)

- **Driver jobs:** 32 jobs, one at a time, nice 19, under `caffeinate -i`: **12,468 s of GPU wall (3.46 h)**. By group:
  - H R0 758 s; H R2 1,683 s; H N2b 7,405 s (1,085-1,456 s each).
  - H E3 892 s.
  - S 235 + 329 s; SH2N 1,007 s.
  - Isolated runs 159 s.
- The total includes two runs stopped by SIGTERM and resumed: 286 s and 30 s (A2, A3).
- **Pre-freeze:** kernel timing about 1 min; step-rate timing 4 x 75 s on throwaway seed 999; heating smoke test 50 s;
  isolated smoke a few seconds. All on the GPU, all outputs deleted, about 0.12 h.
- **CPU:** IC checks, the force check and the grader took a few minutes each.
- **Lane total:** about 3.6 h of GPU. The 12,000 s no-start limit stopped the driver after seed 8 E3.
- runs/ is 234 MB, with no checkpoints left.

## 7. Files (all in this folder)

- Criteria and amendments: FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md (A1-A3).
- Setup: cla4_setup.py -> cla4_setup.json / .out.
- Simulation code: cla4_kernel.py (fused MLX Metal force and potential kernels), cla4_nbody.py (CLA3 copy: kernel,
  modes, map, MU-R heating), cla4_drive.py, cla4_isolated.py.
- Grading: cla4_grade.py -> cla4_grade.out / .json.
- Checks: cla4_forcecheck.py -> .out; timing_kernel.py -> .out; timing_runs.sh -> .out; ic_check.py -> .out.
- logs/: nbody.log, drive.out, status.txt, spent.json, drive_start.txt, grade.log, timing_*.log, smoke_heat.log.
- runs/: 25 cosmological runs and 5 isolated runs.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
