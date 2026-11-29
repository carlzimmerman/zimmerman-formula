# CLA2 frozen criteria: clumpy assembly, clean rerun of CLA1 (2026-11-21)

Frozen before any physics run of this lane and before any graded number. Never edited after hashing
(FROZEN_SHA256.txt); changes go in AMENDMENTS.md, marked POST HOC if written after numbers. Scratch lane, untracked
(commit freeze); nothing committed or pushed; nothing downloaded; no existing file edited (CLA1's three scripts were
copied into this folder and only the copies are changed). Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

**Disclosure (not blind).** I read CLA1 in full (RESULT, criteria, amendments, setup / nbody / grade / P1 scripts and
outputs): D_k(H) 0.71-1.64 canonical (0.64-1.49 alt), D_k(S) 0.41-0.84, f_k(H) 0.88-0.95; P1 own-mass D 0.70-1.80
(9.4 group: 0.70-1.00; seed 9.4 s0 at log M_b 8.79, seed 10.7 s2 at 9.62 with 427 particles); convergence: N_g 52
moved F by -2.7 to -12.9 %, eps x 2 by -10.5 to -14.9 % (larger softening lowers F). Before freezing I ran two things:
(i) a timing of the force kernel on random points (timing_kernel.out: 0.035 s per force at N 25,000, 0.080 at 34,000,
0.132 at 43,500, 0.215 at 55,500, 0.50 at 85,000; no physics); (ii) a linear-theory check on CLA1's six seen draws
(scratch, not kept): the spherical prediction from the constrained linear profile gave log M_b 9.39 for the 9.4 s0 draw
that formed an 8.79 halo, so a linear predictor cannot serve as the mass gate; hence the pilot gate below.
**Hand estimate:** with halos at their own mass and a finer softening, the dwarf (9.0-9.4) cells sit at 0.75-0.95
(borderline), 10.45 at 1.0-1.35, 10.9 at 1.1-1.5; f_k 0.85-0.95. Expected amount word "STILL SHORT" or
"OVERSUPPLIED" (60 %); scatter of log D_k at fixed mass 0.08-0.15 dex, so "SCATTER TOO LARGE" (70 %). The rules below,
not the estimate, set the words.

## 0. What is the same as CLA1

Physics and statistic are CLA1's (its FROZEN_CRITERIA.md sections 0-1 and amendment A2): isolated-sphere collisionless
N-body of one Lagrangian patch, direct sum on the Apple GPU (torch MPS, float32, Plummer softening), physical
coordinates with Hubble flow and Lambda, z_i 50 -> outputs z 0.3 and 0; KD1 canonical background and CLASS P(k) (law
off: the dust phase of candidate C*, so one set of runs serves both footings, which differ only in the demand);
particles carry the total matter; baryon point M_b,target at the tracked centre, FLD1 ramp from z 10 over 1 Gyr;
Hoffman-Ribak constraint delta_TH(R_L) = delta_ta,lin(z 0) at the box centre; H = constrained random field, S = the
constraint's mean profile only; shrinking-sphere centre; pericentre counting with 5 % hysteresis inside r_200m;
kick-drift-kick, dt = min(0.3 sqrt(eps_phys / a_99), 0.02 t, 10 Myr), eps_phys = max(eps_c a, eps_c / 2); checkpoint
every 100 steps and on SIGTERM; nice -n 19; one run at a time. D_k = 59.49 F(y_k) / X(x_k), F(y) = C(< y r_ta) / C(< r_ta)
(particle mass; baryon point excluded), f_k = crossed fraction (n_peri >= k) of the charge inside y_k r_ta;
band [0.794, 1.26].

## 1. What changes (each CLA1 defect fixed)

1. **Turnaround density from the collapse ODE.** r_ta(sim) is where the mean enclosed density (particles + baryon
   point) equals rho_ta(z) = Delta_ta^ODE(z) rho_m(z), with Delta_ta^ODE from this lane's spherical-collapse ODE in the
   KD1 background (CLA1's ODE), not the reference's interpolation 5.55 + 6.26 (1 - Om(z)) / (1 - Om).
   M_b(run, z) = (1 - FB) M_ta(sim) / 59.49 (FB 0.1571, the reference's), as CLA1.
2. **Each halo graded at its own mass.** For a halo at log M_b(run, z), R_k (kpc) and the demand X(x_k) come from the
   RRG1 rows (rrg1_budget.json, grid 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2) interpolated in log M_b (log R_k and the
   demand linear in log M_b); y_k = R_k / r_ta(sim). D_k = 59.49 F(y_k) / X(x_k); f_k at the same radius.
3. **Mass gate, every draw recorded.** For each mass, draws s = 0, 1, 2, ... (fresh RNG streams
   default_rng([2, s, round(100 log M_b)]); CLA1's draws are not reused) are taken in order:
   - pilot: the same draw at N_g 24 (same white-noise modes); gate |log M_b(pilot, z 0) - target| <= 0.08 dex;
   - a draw passing the pilot gate gets a production run; production gate |log M_b(run, z 0) - target| <= 0.10 dex
     and N(< r_ta) >= 1000.
   - Every production run passing the gate is graded; none is dropped for any other reason. Draws stop when the
     mass has its quota of gate-passing production runs or after 16 draws. Every pilot and production result
     (pass or fail) is listed in the output (draws.json). Production runs failing the gate are reported at their own
     mass in a separate table (no word).
   - Quotas (H): log M_b 9.4: 5; 10.45: 5; 9.0: 3; 10.9: 2. One S run per mass (no gate; its own mass is used).
4. **Resolution.** Softening is fixed per mass in comoving kpc, independent of N: eps_c = d_44 / 40 with
   d_44 = L_box / 44. Base N_g 44 (~3.4e4 particles in the patch; the largest grid whose projected plan fits the
   ~3 h budget from timing_kernel.out plus CLA1's per-step overhead). Convergence pairs at the DWARF mass 9.4, on the
   first three gate-passing 9.4 seeds:
   - N pair: N_g 55 (1.95 x N) at the same eps_c vs base;
   - softening pair: eps_c / 1.5 at N_g 44 vs base.
   - Measure: at R_2 and R_3 (z 0 and 0.3; y_k of the base run), r_F = F(variant) / F(base) - 1 per seed; the
     **mean over seeds** of r_F must satisfy |mean r_F| <= 0.10 in every (z, k) for both pairs, and the mean |f_k
     difference| <= 0.10. Per-seed values reported. Failure -> **NOT RESOLVED**, reported with the sign of mean r_F
     for each pair (which way F moves as resolution improves: more particles, smaller softening).
   - If the wall budget forces it, the third seed's pair is dropped (two seeds); stated in RESULT.
5. **KA5 restated as a finding.** The 3D replica of RTN1's device (CLA1's kind R, log M_b 10.45 canonical, A 11.3) is
   re-run with this lane's code if the budget allows (else CLA1's R run is re-read); its D_k / RTN1 ratio is reported,
   not gated.

## 2. Known answers (gates; any failure -> lane NO VERDICT, numbers still reported)

- **KA1 (bookkeeping):** as CLA1 (RRG1 rows give rho_ta / rho_m = 11.81 / 10.10 to 0.5 %; R_2 / R_fold 0.682,
  R_3 / R_fold 0.535 to +-0.005).
- **KA2 (collapse ODE):** the ODE with Om = 1 gives Delta_ta = (3 pi / 4)^2 = 5.5517 to 0.2 %; the KD1 z 0 value
  equals CLA1's 11.763 to 0.2 % (and z 0.3 CLA1's 8.520 to 0.2 %).
- **KA3 (spectrum):** sigma_8 in [0.78, 0.84].
- **KA4 (NFW-like halos, z 0, graded H runs):** per run rms log10 residual of an NFW fit to M(<r) over
  [4 eps_phys, r_200m] <= 0.05; per mass the median c_200m / Duffy+08 within a factor 1.6; median slope over
  [0.08, 0.15] r_200m (bins with particles only) in [-2.3, -1.3].
- **KA6 (mass gate):** each of 9.0, 9.4, 10.45 has at least one gate-passing H run (10.9 optional).

## 3. Cells and words (per footing)

Cells: log M_b 9.0, 9.4, 10.45, 10.9 (10.9 only if it has a gate-passing run) x z 0, 0.3 x k 2, 3. Cell value =
median over the mass's gate-passing H runs of the own-mass D_k and f_k (S: its single run). Dwarf cells = log M_b <= 9.4.
Precedence top to bottom:

1. **NO VERDICT**: a known answer fails, or the applicable MUTATE twin does not change the word.
2. **NOT RESOLVED**: section 1.4 fails.
3. **HIERARCHICAL ASSEMBLY DELIVERS**: every cell's D_k in [0.794, 1.26] and every f_k >= 0.794.
4. **DELIVERS EXCEPT DWARFS**: every non-dwarf cell in band with f_k >= 0.794, and the only cells outside the band
   are dwarf cells below 0.794.
5. **OVERSUPPLIED**: no cell below 0.794, some cell above 1.26.
6. **DELIVERS AMOUNT BUT TOO LITTLE CROSSED**: every D_k in band, some f_k < 0.794.
7. **STILL SHORT**: anything else with a cell below 0.794.

The amount word under 3-7 is always computed and reported, also when 1 or 2 overrides it.

**Scatter word** (z 0, masses with >= 5 gate-passing runs, i.e. 9.4 and 10.45, k 2 and 3: four cells per footing):
sigma = (p84 - p16) / 2 of log10 D_k over the runs (numpy linear percentiles). Compared with the a0 law's observed
tightness, the record's SPARC RAR rms 0.054 dex (covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md line 28,
lane P4; observed scatter including measurement error, so a generous ceiling for an intrinsic scatter):
**SCATTER WITHIN THE LAW'S TIGHTNESS** if sigma <= 0.054 in all four cells; else **SCATTER TOO LARGE (x dex vs
0.054)**, x = the largest sigma. Reported: rms of log10 D_k, the z 0.3 cells, and the implied scatter of log10 g at R_k
(log10 of (1 + 59.49 F(y_k)) per run, i.e. baryon point plus charge inside R_k, in units of M_b). If fewer than 5 runs pass at 9.4 or 10.45,
the scatter word is NOT MEASURED.

## 4. MUTATE twins (graded with the same rules)

- **MU1** (applicable if the main amount word is STILL SHORT or DELIVERS EXCEPT DWARFS): supply x 2.5 (D -> 2.5 D).
- **MU2** (applicable if the main amount word is HIERARCHICAL ASSEMBLY DELIVERS, OVERSUPPLIED or DELIVERS AMOUNT BUT
  TOO LITTLE CROSSED): the S control in place of H.
- Reported: k -> 5 crossed fraction; the reference-rho_ta (interpolation) variant of the z 0.3 cells; every graded word
  per single seed.

## 5. Output

draws.json (every draw), cla2_grade.out / .json, RESULT.md (words first; D_k medians per mass H and S; f_k; scatter;
convergence numbers and direction; replica ratio; known answers; MUTATE; compute used); it ends "Adopts nothing.
kappa = 1/2 FITTED; not theory closed."
