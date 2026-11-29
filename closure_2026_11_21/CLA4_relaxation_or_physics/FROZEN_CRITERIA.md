# CLA4 frozen criteria: is CLA3's fall of the delivered dwarf charge with softening two-body relaxation or physics? (2026-11-22)

Frozen before any production run of this lane and before any production number. Never edited after hashing
(FROZEN_SHA256.txt); changes go in AMENDMENTS.md, written before graded numbers and disclosed (marked POST HOC if written
after). Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed or pushed; nothing downloaded;
no existing file edited (CLA3's scripts are copied into this folder and only the copies change; CLA3's run files, grade
json and draws are read, never written). Cold dark energy is a gravitating field component, never a particle. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

**Disclosure (not blind).** I read CLA3 in full (criteria, amendments, RESULT, grade and P1 outputs, all scripts,
draws.json) and CLA2's RESULT. Known before freezing: CLA3's 9.4 softening ladder (seeds 0, 8, 16; eps_c N_g 44 ->
eps_c / 1.5 N_g 50 -> eps_c / 2.25 N_g 58) moved D at z 0 by -9 / -9 % (k 2) and -10 / -13 % (k 3) per step, per seed
rung 2 / rung 0 -10 to -27 %; S did not move (+0.4 / +2 %). Pre-freeze checks that produced no D value (files in this folder):
- `timing_kernel.out`: a fused MLX Metal direct-sum kernel (`cla4_kernel.py`, pairwise differences) is 14-18x faster than
  CLA3's torch kernel and more accurate: on a clustered cloud offset 300 kpc from the origin the torch kernel (expansion
  |xi|^2 - 2 xi.xj + |xj|^2 in float32) has median relative force error 3.1e-4 and p99 1.0e-2; the fused kernel 7e-7 / 2e-6.
- `ic_check.out` and a debug check: **CLA3's frequency-to-noise map `(fftfreq(Ng) * Ng).astype(int) % 64` truncates some
  float frequencies: at N_g 58 the frequencies +-7, +-14, +-28 take the white noise of +-6, +-13, +-27** (none at N_g 44 or
  50). So CLA3's rung 2 is not the rung-0 field plus higher modes: modes with a component 7 or 14 (wavelength 450 and 225
  kpc comoving, R_L = 892 kpc) were re-drawn. The S control has no noise and is unaffected. With the map fixed (rint) or
  the modes of a smaller grid kept (section 1), a larger N_g reproduces the base displacement field to 1e-15.
- `timing_runs.out`: step rates on a throwaway seed (999, never graded, files deleted).
**Hand estimate (before any number).** Textbook two-body relaxation cannot make CLA3's fall: along CLA3's ladder N rose
x2.29 while ln(b_max / eps) rose only ~1.25x, so relaxation per particle fell. Expected word: PHYSICAL or NOT DECIDED
(55 %), the fall not reproduced with the fixed map / kernel (15 %), MIXED (20 %), RELAXATION ARTEFACT (10 %).

## 0. What is kept from CLA3

Everything in CLA3 FROZEN_CRITERIA.md sections 0 and 1.1 (cosmology, IC recipe, offset-corrected input mass 9.224 for
T 9.4 (8.824 for 9.0), constraint, baryon point, centre, pericentre counting, KDK step rule, z_i 50, outputs z 0.3 and 0);
D_k = 59.49 F(y_k) / X(x_k) with F = C(< R_k) / C(< r_ta) (particles only), R_k and demand from the RRG1 rows at the run's
own mass; f_k as CLA3; every run graded at its own mass. Known answers KA1-KA3 re-run from a copy of the setup
(cla4_setup.py -> cla4_setup.json, identical to cla3_setup.json). Band floor 0.794. CLA3's rung-0 local fit at the exact
mass (cla3_grade.json "fits": D_fit, sig_fit per footing, T, z, k) is the base of the continuum value (section 4).

## 1. Code changes (copy cla4_nbody.py; nothing else changes)

(a) Force: the fused kernel `cla4_kernel.py` (same Plummer softening, same physical floor eps_c / 2, float32).
(b) `modes` argument: the linear field keeps only the Fourier modes of the N_g = modes grid (P(k) set to 0 outside; same
white noise per frequency, same phases), so N_g > modes samples the identical field with lighter particles (particle mass
x (modes / N_g)^3). (c) `map`: "c3" = CLA3's astype(int) map (exact CLA3 replay), "fix" = rint map (identical to c3 at
N_g 44 and 50). (d) MU-R twin heating (section 5), off in every graded run.

## 2. Runs (log M_b 9.4, input 9.224; seeds = CLA3's ladder seeds 0, 8, 16; then 19, 21, 23 = the remaining in-window
9.4 draws with |log M_b(z 0) - 9.4| <= 0.15 in draw order)

| id | N_g | softening | modes | map | role |
|---|---|---|---|---|---|
| R0 | 44 | eps_c | 44 | - | rung 0 replay (new kernel) |
| R1 | 50 | eps_c / 1.5 | 50 | - | rung 1 replay |
| R2c3 | 58 | eps_c / 2.25 | 58 | c3 | CLA3 rung 2 exact replay (new kernel) |
| R2 | 58 | eps_c / 2.25 | 58 | fix | rung 2 on the rung-0-consistent field: **base of the N-ladder** |
| N2a | 73 | eps_c / 2.25 | 58 | fix | N x 1.99 at fixed softening and field |
| N2b | 92 | eps_c / 2.25 | 58 | fix | **N x 3.99 at fixed softening and field** |
| N1b | 80 | eps_c / 1.5 | 50 | - | N x 4.1 at rung-1 softening (field of R1) |
| E3 | 66 | eps_c / 3.375 | 58 | fix | finer softening, field of R2 (N x 1.47) |
| E4 | 76 | eps_c / 5.0625 | 58 | fix | finer softening, field of R2 (N x 2.24) |
| M | 58 | eps_c / 2.25 | 44 | fix | modes 44 -> 58 step at fixed softening and N |
| F0 | 44 | eps_c / 2.25 | 44 | - | softening / 2.25 at FIXED particle mass (R0's) |

Order (one GPU job at a time, nice -n 19, under `caffeinate -i`, resumable): (i) R0, R2, N2b for seeds 0, 8, 16;
(ii) S twins (section 5); (iii) isolated diagnostics (section 3); (iv) R0, R2, N2b for seeds 19, 21, 23; (v) for seeds 0,
8, 16: E3, E4, R2c3, N2a, R1, N1b, M, F0 (in that order, seed-major within each id); (vi) reported only if budget remains:
T 9.0 seeds 1, 2, 5 R0 / R2 / N2b. Budget: no job starts once the summed wall of this lane's jobs exceeds 12,000 s. runs/
kept < 2 GB.

## 3. Relaxation diagnostics

- **r_conv per run (z 0 and 0.3)**, about the run's centre: t_relax(r) = N(<r) / (8 ln N(<r)) x 2 pi r / V_c(r)
  (N = particles, V_c from particles + baryon point); **r_conv = the largest r with t_relax(r) < t_age(z)** (relaxation time
  = age). Reported also: Power et al. (2003) r_P03 with kappa(r) = (sqrt(200) / 8) (N / ln N) (rho_bar(<r) / rho_crit(z))^-1/2
  >= 0.6. Statement: whether R_3 (and R_2) lie outside r_conv in every R2 and N2b run at z 0.
- **Isolated equilibrium halo** (`cla4_isolated.py`): a Hernquist sphere drawn from its exact isotropic distribution
  function, M(< r_ta = 466 kpc) = 1.95e11 Msun, scale fixed by F(R_3 = 33.2 kpc) = 0.222 (the ladder seeds' mean halo at
  D ~ 0.79), truncated at 2 r_ta, evolved 13.8 Gyr in isolation with the same kernel and step rule. Configs: I0 (rung-0
  particle mass, eps 1.784 kpc), I2 (rung-2 particle mass, eps 0.793 kpc), I2x4 (rung-2 mass / 4, eps 0.793); clump C2 /
  C2x4 (300 / 1200 particles of rung-2 mass / 4 x lighter, scale a_h (M / M_h)^(1/3)). Measured: dM3 = M(<R_3, 13.8 Gyr) /
  M(<R_3, 1 Gyr) - 1; energy diffusion rms(E(13.8) - E(1 Gyr)) / |mean E(1 Gyr)| and angular-momentum diffusion
  rms(L(13.8) - L(1)) / mean L(1) for particles inside R_3 at 1 Gyr; the I2 / I2x4 ratio of the mean squared energy change
  (relaxation predicts ~4). **Isolated check passes** if |dM3(I2)| <= 0.03.

## 4. Statistics, words and the continuum value

l = log10 D_k per run at its own mass. **Primary statistic**: z 0, the mean over k 2 and 3 of l (lbar); per seed with R0,
R2 and N2b complete (at least 3 seeds, else NOT DECIDED):
- fall Delta_eps = mean_s [lbar(R2) - lbar(R0)], sigma_eps = sd_s / sqrt(n);
- N response Delta_N = mean_s [lbar(N2b) - lbar(R2)], sigma_N = sd_s / sqrt(n) (ddof 1); phi = Delta_N / (-Delta_eps).
If the fall were wholly relaxation (artefact proportional to particle mass), x4 N removes >= 3/4 of it: phi >= 0.75.
Physics predicts phi = 0. **Words (per footing; precedence top to bottom):**
1. **NO VERDICT**: KA1-KA3 fail, or the applicable MUTATE twin does not change the word (section 5).
2. **NOT DECIDED (FALL NOT REPRODUCED)**: -Delta_eps < max(0.02, 1.645 sigma_eps): the corrected field with the exact
   kernel does not fall; then CLA3's fall was a property of its map / kernel, not relaxation and not physics.
3. **RELAXATION ARTEFACT**: Delta_N - 1.645 sigma_N > 0 and phi >= 0.5.
4. **MIXED**: Delta_N - 1.645 sigma_N > 0 and phi < 0.5 (significant partial recovery with N).
5. **PHYSICAL**: Delta_N + 1.645 sigma_N < 0.375 (-Delta_eps) (x4 N undoes less than half of relaxation's minimum
   prediction, at 95 %), AND R_3 lies outside r_conv in every R2 and N2b run at z 0, AND the isolated check passes. If the
   N test passes but a supporting check fails: **NOT DECIDED (CHECKS DISAGREE)**.
6. **NOT DECIDED**: anything else.
Reported with the same rules (no word): each of the four cells (z 0, 0.3 x k 2, 3) separately; the rung-1 N test (R1 ->
N1b against R0 -> R1); the fixed-mass softening step F0 - R0; the map step R2c3 - R2; the modes step R2 - M.

**Continuum value at 9.4 (per footing, z, k).** Modes-58 configs X in {R2, N2a, N2b, E3, E4} with x = eps / eps_c
(0.4444, 0.4444, 0.4444, 0.2963, 0.1975) and y = particle mass / R2's (1, 0.5016, 0.2506, 0.6787, 0.4445 from the N_g
ratios cubed); per seed delta_s(X) = l_s(X) - l_s(R2), mean over seeds with all five complete (>= 3 seeds, else
NOT AVAILABLE). Model A: delta = a (x - 0.4444) + b (y - 1) (least squares over the five configs); C58 = -0.4444 a - b
(x -> 0, y -> 0). Model B: the same in sqrt(x). Model C: b from {R2, N2a, N2b} only, then a from E3, E4 after removing the
b term. sigma_sys = max |C58(B or C) - C58(A)|. **C = L_R2 + C58(A)** with L_R2 = mean_s [l(R2) - l(R0)]; sigma_stat =
(p84 - p16) / 2 of C over 2000 bootstrap resamples of the seeds (numpy default_rng(20261122)); sigma_modes = 0.5 |mean_s
[l(R2) - l(M)]| (0 if M missing, stated); sigma_K = |mean_s [l(R0, new kernel) - l(R0, CLA3 file)]|.
**D_cont = D_fit(CLA3) x 10^C**, sigma_tot^2 = sig_fit^2 + sigma_stat^2 + sigma_sys^2 + sigma_modes^2 + sigma_K^2;
one-sided 95 %: D_up / D_lo = D_cont 10^(+- 1.645 sigma_tot). 9.0 uses 9.4's C and its sigmas (assumption, as CLA3).
**Converging** (per cell): |delta(E4) - delta(E3)| <= max(0.02, 0.6 |delta(E3) - delta(R2)|) on the seed means.
**Mass word** per footing and dwarf mass over its four cells: **NOT CONVERGED** if any cell is not converging; else
**CLEARS 0.794** if D_lo >= 0.794 in all four; **SHORT** if some D_up < 0.794 (cells named); else **BORDERLINE**.

## 5. Known answers and MUTATE twins

- KA1-KA3 (setup copy). **KA-K** (kernel, reported, feeds sigma_K): |mean_s [lbar(R0 new) - lbar(R0 CLA3)]| <= 0.04 dex;
  if it fails the continuum value is reported as "kernel-dependent" and the mass word is NOT DECIDED.
- **KA-S** (smooth control is stable under the new kernel): S at (N_g 44, eps_c) vs (58, eps_c / 2.25): |lbar change|
  <= 0.03 dex at z 0. Fails -> lane NO VERDICT.
- **MU-R (relaxation injected; applicable unless the word is RELAXATION ARTEFACT or MIXED):** the S control with an
  injected N-dependent heating (cla4_nbody.py heat A = 1): every step each particle gets an isotropic random velocity kick
  with <dv^2> = D(r) dt, D(r) = A 8 pi G^2 m_p rho(r) 3 / sigma(r) x (eps_c(rung 0) / eps_c)^2 from 40 log radial bins about
  the centre (recomputed every 5 steps; zero where rho < 200 rho_m or fewer than 20 particles): the Chandrasekhar
  diffusion rate with ln Lambda = 3, made to grow as the softening shrinks. Runs SH0 (44, eps_c), SH2 (58, eps_c / 2.25),
  SH2N (92, eps_c / 2.25, modes 58); unheated S0, S2, S2N alike (S2N feeds the S N-response, reported). The twin's word uses
  rules 2-6 on (SH0, SH2, SH2N) with the H ladder's sigma_eps and sigma_N (PHYSICAL: the N test alone). It bites if its
  word differs from the lane word; reported whether it reads RELAXATION ARTEFACT.
- **MU-P (applicable if the word is RELAXATION ARTEFACT or MIXED):** every N2b value replaced by the same seed's R2 value
  (Delta_N = 0, sigma_N kept); bites if the word changes.

## 6. Output

draws/run list in runs.json, cla4_grade.out / .json, RESULT.md (lane word first; N-ladder and softening-ladder tables, D
per cell per footing; r_conv; isolated diagnostic; continuum D with bound per dwarf mass and whether it clears 0.794;
MUTATE; known answers; amendments; compute tally from all stage logs; files). It ends "Adopts nothing. kappa = 1/2 FITTED;
not theory closed."
