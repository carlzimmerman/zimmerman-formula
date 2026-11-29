# CLA3 frozen criteria: does clumpy assembly deliver the law's inner held charge for DWARFS, at their exact mass, resolved? (2026-11-22)

Frozen before any physics run of this lane and before any production number. Never edited after hashing
(FROZEN_SHA256.txt); changes go in AMENDMENTS.md, written before graded numbers and disclosed (marked POST HOC if
written after). Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed or pushed;
nothing downloaded; no existing file edited (CLA2's scripts are copied into this folder and only the copies change;
CLA2's run files are read, never written). Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

**Disclosure (not blind).** I read CLA2 in full (criteria, A1-A5, P1, RESULT, grade and P1 outputs, all scripts,
draws.json) and CLA1's RESULT. Known before freezing: CLA2's dwarf (9.4) own-mass fit over 16 runs gave D 0.73-0.75
canonical / 0.66-0.68 alt at z 0 (0.80-0.81 / 0.72-0.74 at z 0.3), slope d log D / d log M_b +0.6 to +0.73, residual
scatter 0.05-0.11 dex; softening / 1.5 moved F by -8 to -13 % (mean of two seeds; one seed -16 to -21 %, one ~0);
N x 1.95 moved F by -1 to +8 %; the 9.4 median NFW slope over [0.08, 0.15] r_200m was -2.33 with c 13-20.
One number computed from CLA2 before freezing (section 1.1): the production mass offset.
**Hand estimate:** resolved dwarf D at z 0 about 0.65-0.80 canonical, so the expected word is DWARFS SHORT or
BORDERLINE (65 %); residual scatter 0.05-0.09 dex (SCATTER TOO LARGE, 60 %). The rules below, not the estimate,
set the words.

## 0. What is kept from CLA2 (its FROZEN_CRITERIA.md sections 0-1, A1, A2)

Isolated-patch collisionless N-body, direct sum on the Apple GPU (torch MPS, float32, Plummer softening, physical
floor eps_c / 2), z_i 50 -> outputs z 0.3 and 0; KD1 canonical background, CLASS P(k), law off (dust phase), so one set
of runs serves both footings; particles carry the total matter; baryon point at the tracked centre (FLD1 ramp from
z 10 over 1 Gyr); Hoffman-Ribak constraint delta_TH(R_L) = delta_ta,lin(z 0); H = constrained random field, S = the
constraint's mean profile only; shrinking-sphere centre (A2 start rule); pericentre counting with 5 % hysteresis
inside r_200m; KDK, dt = min(0.3 sqrt(eps_phys / a_99), 0.02 t, 10 Myr); checkpoint every 100 steps and on SIGTERM.
r_ta(sim) from the collapse-ODE turnaround density; M_b(run, z) = (1 - FB) M_ta(sim) / 59.49 (FB 0.1571);
R_k and demand X(x_k) from the RRG1 rows interpolated in log M_b at the run's own mass (CLA2 section 1.2);
D_k = 59.49 F(y_k) / X(x_k), F(y) = C(< y r_ta) / C(< r_ta) (particle mass, baryon point excluded); f_k = crossed
fraction (n_peri >= k) of the charge inside R_k. Band floor 0.794. CLA2's A2 linear pre-screen of each draw (top-hat
delta_TH(< f R_L) >= delta_ta,lin at f = 0.25, 0.35, 0.5, 0.7, 0.85, < at 1.15), computed on the production grid of
the run's input mass. Known answers KA1-KA3 (bookkeeping, collapse ODE, sigma_8) re-run from a copy of cla2_setup.py.

## 1. The four fixes

### 1.1 Mass targeting (primary: own-mass local fit; reported only: offset-corrected gate)

- **Draw generation (offset correction).** Measured from CLA2's draws.json only: over CLA2's 15 log M_b 9.4 first
  production runs with lambda = 0 and N(<r_ta) >= 1000, the median of log M_b(run, z 0) - 9.4 is **Delta = +0.176 dex**
  (mean +0.164, sd 0.161). Each CLA3 H draw for target T (9.4 or 9.0) is set up with the box, patch, constraint radius
  and softening of input mass T - 0.176 (9.224 and 8.824; 9.0 uses 9.4's offset: CLA2 has no 9.0 H run). The baryon
  point is M_b = 10^T. Fresh RNG streams default_rng([3, seed, round(100 T)]); no CLA2 draw is reused.
- **Primary grading: every run at its own mass, local fit.** At each dwarf target T, every H run with N(<r_ta, z 0) >= 1000
  and |log M_b(run, z 0) - T| <= 0.35 is graded at its own mass. Per (footing, z, k): ordinary least squares of
  log10 D_k against log M_b(run, z) - T over those runs; the **cell value D_fit = 10^intercept** (D at exactly T).
  sigma_fit = (p84 - p16) / 2 of the intercept over 4000 bootstrap resamples of the runs (numpy default_rng(20261122)).
  The cell's f_k = the same fit applied to f_k (reported). Runs outside the window are listed, not graded.
- **Reported only (the other method):** the offset-corrected gate: median own-mass D_k over runs with
  |log M_b(run, z 0) - T| <= 0.10 (CLA2's gate), with its count; and the plain median over the window.
- Also reported only: a pooled fit at 9.4 with CLA2's 16 runs added.

### 1.2 Seeds and draws

Quotas of graded (in-window) H runs: log M_b 9.4: at least 8 (target 10); 9.0: at least 6 (target 8). Pre-screened
draws s = 0, 1, 2, ... in order, one production run per passing draw, none dropped for any reason but the window and
N >= 1000; at most 24 production runs per mass. Every draw (pre-screen profile, pass/fail, run mass, N, wall) goes to
draws.json. S controls: one per dwarf mass at input mass = T (no RNG: the S initial conditions are deterministic and
identical to CLA2's S runs at 9.4 and 9.0, so CLA2's two S files are read, not re-run; stated in RESULT). S is graded
at its own mass (single run, no fit).

### 1.3 Resolution ladder (log M_b 9.4)

- Rungs (softening per mass in comoving kpc, eps_c = d_44 / 40 with d_44 = L_box / 44 of the input mass, CLA2's eps):
  rung 0 = eps_c at N_g 44 (the production run); rung 1 = eps_c / 1.5 at N_g 50 (N x 1.47); rung 2 = eps_c / 2.25 at
  N_g 58 (N x 2.29). N scales as eps^-1 so that per-particle discreteness noise shrinks along the ladder with the
  softening (CLA2's N x 1.95 pair at fixed eps moved F by -1 to +8 %, smaller than its softening trend). The higher
  N_g adds only higher-k modes; the shared modes keep the same white noise (CLA2's 64^3 field).
- Seeds: the first three 9.4 production runs in draw order with |log M_b(run, z 0) - 9.4| <= 0.15 (if fewer than three,
  the three closest to 9.4 in the window).
- Measure per seed, per (footing, z, k): each rung graded at its own mass; l_r = log10(D_k(rung r) / D_k(rung 0)).
  L_r = mean over seeds of l_r (L_0 = 0). Steps: s_1 = L_1, s_2 = L_2 - L_1; fractional step = 10^s - 1.
- **Frozen rule for the resolved correction C (log10, per cell):**
  - |10^s_2 - 1| > 0.10 -> the cell is **NOT RESOLVED**.
  - else if s_1 and s_2 have the same sign and |10^s_2 - 1| <= 0.05 -> finest rung: C = L_2, sigma_sys = |s_2|.
  - else Richardson: if s_1, s_2 same sign and |s_2| < |s_1|, p = log(|s_1| / |s_2|) / log 1.5 clamped to [0.5, 3];
    otherwise p = 1. C = L_2 + s_2 / (1.5^p - 1); sigma_sys = |C - L_2|.
  - sigma_lad = sd (ddof 1) over seeds of l_2 / sqrt(n_seeds).
- **Resolved D** at T: log10 D_res = log10 D_fit + C. 9.0 uses the 9.4 ladder's C, sigma_lad and sigma_sys for the same
  (footing, z, k) (same eps / r_ta by construction; stated as an assumption). sigma_tot^2 = sigma_fit^2 + sigma_lad^2
  + sigma_sys^2. **Bound for the word:** one-sided 95 %: D_up = D_res 10^(1.645 sigma_tot) (D_lo likewise reported).
- Fewer than three completed ladder seeds -> NOT RESOLVED. Per-seed steps and the Poisson error of F at the finest
  rung are reported. Also reported: CLA2's fixed-y measure (F of the variant at the base run's y_k).

### 1.4 KA4 for dwarfs (fixed before any number)

CLA2's absolute window [-2.3, -1.3] for the log density slope over [0.08, 0.15] r_200m assumed c ~ 10; for NFW the
slope there is -(1 + 3x) / (1 + x) at x = c r / r_200m, about -2.2 at c 13 and -2.4 at c 20 (dwarf concentrations), so
it cannot test NFW-likeness of dwarfs. Fixed rule (per graded H run, z 0, rung 0): slope measured by a line fit to
log rho in 5 log bins over [max(0.08 r_200m, 4 eps_phys), 0.15 r_200m] (bins with particles; >= 3 bins); the expected
slope = the same fit applied to the NFW density with the run's own fitted c in the same bins; Delta_gamma = measured -
expected. **Per mass: median Delta_gamma within +-0.30.** Unchanged from CLA2: every graded run's NFW fit rms
log10 residual over [4 eps_phys, r_200m] <= 0.05; per mass median c / Duffy+08 within a factor 1.6.

## 2. Known answers (any failure -> lane NO VERDICT; numbers still reported)

KA1 bookkeeping, KA2 collapse ODE, KA3 sigma_8 in [0.78, 0.84] (all as CLA2); KA4 as 1.4 (both dwarf masses);
**KA6 (mass coverage):** at each dwarf mass the fit window holds at least the minimum quota (8 / 6) of graded runs with
at least 2 runs on each side of T (the fit interpolates).

## 3. Words (per footing, never pooled)

Dwarf cells: log M_b 9.4 and 9.0 x z 0, 0.3 x k 2, 3 (eight cells). Precedence top to bottom:

1. **NO VERDICT**: a known answer fails, or the applicable MUTATE twin does not change the word.
2. **NOT RESOLVED**: any 9.4 ladder cell is NOT RESOLVED (1.3), or fewer than three ladder seeds.
3. **DWARFS DELIVERED**: D_res >= 0.794 in all eight dwarf cells (the fit is the frozen stand-in for the "median" at the
   exact mass). If additionally some cell's fitted f_k < 0.794 the word reads "DWARFS DELIVERED (AMOUNT), TOO LITTLE CROSSED".
4. **DWARFS SHORT**: some dwarf cell with D_up < 0.794 (the cells are named).
5. **DWARFS BORDERLINE (NOT DECIDED)**: anything else (some D_res < 0.794 but no D_up below it).

The amount word under 3-5 is always computed and reported, also when 1 or 2 overrides it.

**Scatter word** (z 0, k 2 and 3, both dwarf masses: four cells per footing): sigma = (p84 - p16) / 2 of the residuals
of log10 D_k about the local fit (rung 0; numpy linear percentiles). **SCATTER WITHIN THE LAW'S TIGHTNESS** if
sigma <= 0.054 dex (SPARC RAR rms, covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md line 28) in all four;
else **SCATTER TOO LARGE (x dex vs 0.054)**, x the largest; **NOT MEASURED** if a mass is below its minimum quota.
Reported: rms, z 0.3, the implied scatter of log10 (1 + 59.49 F(y_k)).

## 4. MUTATE twins (same rules)

- **MU1** (applicable if the amount word is DWARFS SHORT or DWARFS BORDERLINE): supply x 2.5 (D_res, D_up x 2.5).
- **MU2** (applicable if DWARFS DELIVERED): the S control in place of H: D_res(S) = D_S(own mass) 10^C, sigma_tot^2 =
  sigma_lad^2 + sigma_sys^2.
- The applicable twin must change the word, else NO VERDICT. Both are always reported.

## 5. Compute and output

One GPU job at a time, nice -n 19, the driver under `caffeinate -i`, resumable (finished runs are files; checkpoints).
Budget ~3.5 h GPU: the driver starts no job after 12,000 s of its wall. Order: 9.4 production to 8 in-window runs ->
ladder (3 seeds x rungs 1, 2) -> 9.0 production to 6 -> 9.4 to 10 -> 9.0 to 8 -> (reported only) S 9.4 at rung 2.
If the budget runs short, 9.0 runs are dropped last-in-first-out before the ladder. runs/ kept < 2 GB.
Files: draws.json, cla3_grade.out / .json, RESULT.md (words first; D medians per mass / z / k for H and S; resolved D
and bound; ladder table; scatter; MUTATE; known answers; amendments; compute tally from all stage logs); it ends
"Adopts nothing. kappa = 1/2 FITTED; not theory closed."
