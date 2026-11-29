# CLA1 frozen criteria: does hierarchical (clumpy) assembly of law-off cold dust deliver the a0 law's demand inside R_k, and has that charge crossed k times? (2026-11-21)

Frozen before any physics script of this lane exists and before any graded number is computed. The only computation
before freezing was a timing test of a GPU direct-sum force kernel on random points (0.18 s per force evaluation at
N = 50,000; no physics). Never edited after hashing (FROZEN_SHA256.txt); changes go in AMENDMENTS.md, marked POST HOC
if written after numbers. Scratch lane, untracked (commit freeze); nothing committed or pushed; nothing downloaded; no
existing file edited. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

**Disclosure (not blind).** Before freezing I read RTN1 RESULT and rtn1_grade.py (law-off spherical D_k 0.12-0.32 at
F_b 0.0909; its A = 11.3 canonical log M_b 10.45 cells: D = 0.2656 / 0.2443 / 0.1822 / 0.1882 at z 0 k 2 / z 0 k 3 /
z 0.3 k 2 / z 0.3 k 3), XCF1 RESULT (f_k 0.02-0.05 in the seed-only spherical device), the RRG1 rows
(rrg1_budget.json: R_k_kpc, x_k, x_ta, X_s = 59.49, demand = X(x_k), C_R_k; reference D 0.708-1.423), SRH1's halo()
(reference = NFW of total mass M_ta = X_s M_b / (1 - FB) out to r_ta, Duffy c, Delta_ta(z) = 5.55 + 6.26 (1 - Om(z)) /
(1 - Om)), FLD1's shell equation and initial state, KD1's footing cosmology, and the CFG596 / CFG359 / CFG504 / CFG520 /
CFG628 READMEs. **Hand estimate:** an N-body halo is NFW-like with Duffy-like concentration, so the hierarchical D_k
should land near the reference's 0.7-1.4; the log M_b 9.4 cells (reference 0.71-0.91) may fall under 0.794 and the
10.9 z 0.3 cells (reference 1.27-1.42) may exceed 1.26. Expected word "STILL SHORT" or "OVERSUPPLIED" (60 %); f_k
expected 0.5-0.9. The rules below, not the estimate, set the words.

## 0. Method choice and why

1. **Record runs are not adequate.** CFG596 (PM, L 100 Mpc/h, 1024^3, mesh 0.098 Mpc/h = 145 kpc), CFG504 / CFG520 /
   CFG506 (PM 512^3 at L 200 Mpc/h, cell 0.39 Mpc/h = 580 kpc; halo catalogues keep M_ta, r_ta, M200m, r200m only),
   CFG359 (PM, cell >= 0.5 Mpc/h), CFG628 (no simulation), real_research/aest_3d_nbody (an AeST field prototype, no
   cosmological dust halo). Every PM force resolution is 1-20 times LARGER than R_k (27-134 kpc), and no record run
   tracks per-particle pericentre counts. None can answer either question.
2. **New experiment (the cheapest honest one).** An isolated-sphere "zoom-like" collisionless N-body of one Lagrangian
   patch, direct summation on the Apple GPU (torch MPS, float32, Plummer softening), physical coordinates with the
   Hubble flow and the Lambda term, from z_i = 50 to z = 0, outputs at z = 0.3 and z = 0. Direct sum is exact up to
   softening, needs no tree or mesh code, and at N ~ 4e4 costs ~0.13 s per step (timed), so a run is ~4-6 min.
   - Cosmology: KD1 canonical footing background (h 0.67408, omega_b 0.022358, omega_d 0.12094, n_s 0.96742,
     A_s 2.13737e-9). Law off in every run (C*'s dust phase), so the dust is the same on both footings; the footings
     differ only in the demand X(x_k) and x_k (RRG1 rows). One set of runs serves both footings (disclosed).
   - Spectrum: linear matter P(k, z = 0) from CLASS (classy, local) with those parameters, cold dark energy treated
     as pressureless dust (law off). Labelled "LCDM-like, framework CMB-fit primordial spectrum".
   - Particles carry the total matter density (cold + diffuse baryons), like the reference NFW (total mass M_ta; cold
     charge = (1 - FB) of it; FB cancels in every ratio graded here). A central baryon point of mass M_b,target =
     (1 - FB) M_ta,target / 59.49, Plummer softening equal to the particle softening, sits at the tracked main centre,
     its mass ramped by FLD1's smoothstep over 1 Gyr from z = 10.
   - Initial conditions: Gaussian field on an N_g^3 grid in a periodic box L_box = 2.2 R_patch, R_patch = 1.6 R_L,
     R_L = (3 M_ta,target / (4 pi rho_m0))^(1/3); a Hoffman-Ribak constraint at the box centre sets the top-hat linear
     overdensity at R_L to delta_ta,lin(z = 0) (the linear value at which a shell turns around at z = 0, from this
     lane's spherical-collapse ODE in the KD1 background); Zel'dovich positions and growing-mode velocities at z = 50;
     the sphere |q| < R_patch is kept. Softening comoving eps = d / 40 (d = L_box / N_g). Same white-noise modes at
     every N_g (taken from one k-space draw on the 64^3 grid), so resolution runs share their large-scale modes.
   - **Hierarchical (H):** the constrained random field (all small-scale power to the grid Nyquist).
   - **Smooth spherical control (S):** the constraint's mean profile only (delta = xi_dR(r) delta_t / sigma_R^2), no
     fluctuations: the same patch, mass and collapse time with the small-scale fluctuations removed.
   - **Seed-patch replica (R):** RTN1's own device in 3D: cold dust only (density Om_d), uniform baryon background
     gravity, the central baryon point (eps 1 kpc, FLD1's ramp) at log M_b 10.45 canonical, z_i = 10, Hubble flow,
     CSD1's S-cos patch delta_i = min(A M_b / M_X, 0.3) with A = 11.3 applied as r -> r (1 - delta/3),
     v = H r (1 - delta/3) (CSD1's insertion text), particles on a grid inside a sphere of dust mass 250 M_b.
   - Time step: kick-drift-kick leapfrog, global dt = min(0.3 sqrt(eps_phys / max|a|), 0.02 t, 10 Myr).
     Checkpoint every 100 steps and on SIGTERM (resumable), nice -n 19, one run at a time.
3. **Mass coverage.** Two mass groups: M_ta,target = 70.58 x 10^9.4 (log M_b 9.4) and 70.58 x 10^10.7 (log M_b
   10.7); 70.58 = 59.49 / (1 - FB) with FB = 0.1571 (the reference's). Three random seeds per group (H), one S run
   per group, one R run. Base resolution N_g = 48 (~4.3e4 particles in the patch).
4. **Convergence runs** (group 10.7, seed 0): N_g = 60 (~8.5e4) and softening x 2 at N_g = 48; N_g = 36 reported only.

## 1. What is measured (per run, at the outputs z = 0.3 and z = 0)

- **Centre:** shrinking sphere (start from the previous centre, radius 0.25 of the patch's current mean radius,
  shrink x 0.85 until fewer than 200 particles), updated every 5 steps and at each output.
- **r_ta(sim):** the radius about the centre where the mean enclosed density (particles + baryon point) equals the
  reference's physical turnaround density rho_ta(z) = 3 M_ta / (4 pi r_ta^3) taken from the RRG1 rows (KA1 checks it
  equals Delta_ta(z) rho_m(z) of the reference). M_ta(sim) = mass inside r_ta(sim); M_b(run, z) = (1 - FB) M_ta(sim) / 59.49
  (the reference retention: cold charge inside r_ta = 59.49 M_b, F_b = 0.0909).
- **F(y) = C(< y r_ta) / C(< r_ta)** (particle mass only; the baryon point excluded), and **F_k^x(y)** = the same
  counting only particles with n_peri >= k.
- **Pericentre count n_peri:** per particle, about the main centre, hysteresis on the radius: a particle in the
  "descending" state with running minimum r_min switches to "ascending" and counts one pericentre when
  r > max(1.05 r_min, r_min + eps_phys); it is counted only if r_min < r_200m(main, t) at that time (r_200m from the
  centre's profile every 5 steps; 0 before a halo exists). Ascending switches to descending when r < min(0.95 r_max,
  r_max - eps_phys). All particles start ascending (Hubble flow). "Turned around" = ever entered descending.
- **Cells (per footing):** log M_b 9.4, 10.45, 10.7, 10.9; z 0 and 0.3; k 2 and 3 (16 per footing). From the RRG1 row:
  y_k = x_k / x_ta, demand X(x_k) = (sqrt(1 + 4 x_k^2) - 1) / 2.
  - Per group and output: F(y_k) and f_k = F_k^x(y_k) / F(y_k), median over the 3 seeds.
  - Cell value: linear interpolation in log M_b between the two groups' median log M_b(run, z), constant beyond them.
  - **D_k = 59.49 F(y_k) / X(x_k)**; **f_k** = crossed fraction inside R_k; reported D_k^x = D_k f_k (charge inside R_k
    that has crossed >= k times, vs demand).
  - The same for S (one run per group) gives D_k(spherical) and f_k(spherical).
- Note fixed by arithmetic, not by the run: at F_b = 1 (closed box) the cold charge inside r_ta is 5.41 M_b, below the
  smallest demand in any cell (7.38 M_b), so no assembly can deliver at F_b = 1. This lane grades the reference
  retention (59.49 M_b), the most favourable the record allows.

## 2. Known answers (all must pass, else the lane word is NO VERDICT; numbers still reported)

- **KA1 (bookkeeping):** from the RRG1 rows, rho_ta / rho_m(z) (CFG556 Om 0.3138, h 0.6736) = Delta_ta(z) of the
  reference (11.81 at z 0, 10.10 at z 0.3) to 0.5 %; and RRG1's R_k / XJ1's stored R_fold (canonical 10.45, z 0) =
  0.682 (k 2) and 0.535 (k 3) to +-0.005.
- **KA2 (spherical collapse):** this lane's ODE (KD1 background) gives Delta_ta at z 0 and 0.3 within 10 % of the
  reference's 11.81 / 10.10.
- **KA3 (spectrum):** sigma_8 of the CLASS P(k) in [0.78, 0.84].
- **KA4 (NFW-like hierarchical halos, z 0):** per H run, an NFW fit to M(<r) over [4 eps_phys, r_200m] has rms
  log10 residual <= 0.05; the per-group median c_200m is within a factor 1.6 of Duffy+08 (200m, full sample:
  10.14 (M_200m / 2e12 h^-1 Msun)^-0.081); the median logarithmic density slope over [0.08, 0.15] r_200m lies in
  [-2.3, -1.3].
- **KA5 (spherical device reproduced):** the replica R gives a turned-around dust mass within 15 % of RTN1 / CSD1's
  59.32 M_b, and each of its four D_k (dust mass inside RRG1's canonical 10.45 R_k over X(x_k), as RTN1 computes it)
  within a factor 2 of RTN1's A = 11.3 values 0.2656 / 0.2443 / 0.1822 / 0.1882 (z 0 k 2 / z 0 k 3 / z 0.3 k 2 / z 0.3 k 3).
  The factor 2 allows for 1D independent shells with a reflecting 0.3 kpc wall versus 3D orbits with
  radial-orbit instability and softening.

## 3. Convergence (group 10.7, seed 0; base N_g 48, eps = d/40)

At the four (z, k) radii y_k r_ta (y_k of the 10.7 row): |F(N_g 60) / F(N_g 48) - 1| <= 0.10 and
|F(eps x 2) / F(base) - 1| <= 0.10, and |f_k| differences <= 0.10 absolute in both comparisons. Any failure ->
**NOT RESOLVED** (overrides the amount words). N_g 36 is reported only.

## 4. Words (per footing, on the 16 cells, H medians; precedence top to bottom)

1. **NO VERDICT** if any known answer fails or the applicable MUTATE twin does not change the word.
2. **NOT RESOLVED** if section 3 fails.
3. **STILL SHORT** if D_k < 0.794 in any cell.
4. **OVERSUPPLIED** if no cell is below 0.794 but some cell exceeds 1.26.
5. **DELIVERS AMOUNT BUT TOO LITTLE CROSSED** if every D_k is in [0.794, 1.26] and f_k < 0.794 in some cell.
6. **HIERARCHICAL ASSEMBLY DELIVERS** if every D_k is in [0.794, 1.26] and f_k >= 0.794 in every cell.

Reported, no word: the same rules per single seed (how many seeds give each word); D_k^x graded with rules 3-4; the
S control's words; the cells failing; dwarfs not graded.

## 5. MUTATE twins (graded with the same rules; the applicable one must change the word)

- **MU1** (applicable if the main word is OVERSUPPLIED, DELIVERS AMOUNT BUT TOO LITTLE CROSSED or HIERARCHICAL
  ASSEMBLY DELIVERS): the smooth spherical control S in place of H.
- **MU2** (applicable if the main word is STILL SHORT): the H supply x 2.5 (F -> 2.5 F).
- **MU3** (reported): k -> 5 for the crossed fraction.

## 6. Output

RESULT.md, words first, D_k(H) vs D_k(S) per cell, f_k, convergence, known answers, MUTATE, compute used; it ends
"Adopts nothing. kappa = 1/2 FITTED; not theory closed."
