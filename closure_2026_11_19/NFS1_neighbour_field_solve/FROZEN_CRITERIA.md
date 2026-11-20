# NFS1 FROZEN CRITERIA: what the adopted action's own static field equation gives for a galaxy with neighbours

2026-11-19. Scratch lane, untracked. Written before any graded number. kappa = 1/2 FITTED; not theory closed. Footings
canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10 m/s^2), never pooled. Adopts nothing; relabels nothing. The cold
component is "cold dark energy", never a particle.

## Seen before freezing (disclosure)
SLS1's numbers as quoted in the brief and in `../SLS1_second_law_lensing_search/RESULT.md` / `sls1_grade.out`: early
lens-only 1.766 +- 0.063 (alt 1.611), late 1.270 +- 0.207 (alt 1.161); rich / poor 2.244 / 1.348 (ratio 1.665 +- 0.110);
bracket (a) d = +0.171 early, +0.029 late; (a) rich / poor d = +0.5255 / -0.1690 (early), +0.2446 / -0.1361 (late),
predicted ratio 1.836; bracket (b) d about 0. The record rows read: `closure_2026_11_06/EQUATIONS_IN_ORDER.md` rows 2.3,
2.5, 7.1, 8.3, and line 24 (mu_K = 0 in galaxies); EFR1 RESULT (full AQUAL/QUMOND EFE is "FORCED by the action's static
limit (form A)"; form B runs without it). No 3D multi-body solve of this equation was run or seen before freezing; FFT
timings only.

## The equation solved
Row 2.5 of `closure_2026_11_06/EQUATIONS_IN_ORDER.md` with mu_K = 0 (line 24, "mu_K = 0 in galaxies"):
    div[ mu(|grad psi| / a0) grad psi ] = 4 pi G (rho_b - rho_b_mean),   mu(x) = x / (1 + x)   (row 2.3)
lensing potential phi = psi (row 7.1), so the lensing density is rho_eff = laplacian(psi) / (4 pi G). The Pi^6-blend
stiffness leaves the statics unchanged (row 8.3, addendum 2026-11-07: "the static source and the Poisson limit are
unchanged"); the Lstar floor (>= 22 pc) acts only inside Lstar of a source and is below the grid by 10^3: neither enters
at 0.03-3 Mpc. Isolated spherical solution = the law g^2 / (a0 + g) = g_N (row 4.1).

## Solver
FFT Helmholtz iteration on a periodic cube (new code; the record's AQUAL solvers EFN1/QX4 are single-centre spherical
grids and cannot hold several bodies at arbitrary positions). With g the field (g = -grad psi), find curl-free g with
mu(|g|/a0) g = g_N + c, div c = 0:  g_0 = P_L[nu(|g_N|) g_N];  repeat  w = g_N + P_T[mu(|g|) g],  g <- (1-beta) g +
beta P_L[nu(|w|) w];  stop when rms|P_L[mu(|g|)g] - g_N| / rms|g_N| < 1e-4 (cap 200 iterations; damping beta 0.7). nu is
the exact inverse of mu (law S root, row 4.2). Bodies are Gaussian clouds, sigma = max(1.5 h, 15 kpc), deposited
analytically in Fourier space (no mass-assignment kernel).
Boundary condition / mean treatment T1 (primary): periodic, source rho_b minus its box mean ("the law acts on the
departure from the mean"; form B's cosmology carries the mean through the cold component). The vacuum (isolated) limit
is probed by doubling the box at fixed configuration.

## Stack statistic (isotropic lines of sight, exact)
For a lens at the origin, the lens-centred, azimuthally averaged projected mass inside R, averaged over isotropic lines
of sight, equals int rho_eff K(R,|x|) d^3x with K = 1 (r < R), 1 - sqrt(1 - R^2/r^2) (r > R). So only the spherical
flux mass M(<r) = int_{|x|<r} rho_eff about the lens is needed: computed spectrally (top-hat sphere window, exact for the
band-limited field) on 400 log radii from 2 h to r_out = 0.42 L, extended beyond r_out with the mean slope dM/dr over
[0.7, 1] r_out (analytic tail, |K| integral exact). DeltaSigma(R) = M_cyl(R)/(pi R^2) - Sigma(R).
Reported radii: R in [R_lo, 3 Mpc], R_lo = max(30 kpc, 3 h); 24 log bins.
Increments: X_inc(R) = DeltaSigma_X(R) - DeltaSigma_lone(R), with lone = the lens alone in the same box and grid.
- solution: the joint solve.
- bracket (a) LINEAR: sum over neighbours of the neighbour-alone solve (same box, grid; flux about the lens centre).
- bracket (b) SUMMED FIELD: law applied to the lens-centred spherically averaged total baryon mass M_b(<r) (lens plus
  neighbours as shells at their 3D distances, Gaussian clouds integrated exactly), isolated, analytic; same tail rule.
- s(R) = (sol_inc - b_inc) / (a_inc - b_inc), reported where |a_inc - b_inc| > 5 % of |a_inc| + |b_inc| (else "--").
- Stack weighting: SLS1's fit weights are per-lens g_bar bins; for a deep-regime profile (DeltaSigma ~ 1/R) and shape-
  noise-limited annuli the inverse-variance amplitude fit weights equal per ln R. So the stack neighbour term is
  d_X = mean over ln R in [R_lo, 3 Mpc] of X_inc / DeltaSigma_law,lone, and s_stack = (d_sol - d_b) / (d_a - d_b). This
  replaces SLS1's exact weights (an assumption, stated).

## Configurations
Lens M_b = 8e10 Msun (log 10.9) at the box centre. Neighbour direction for single neighbours: unit (1,2,3)/sqrt(14).
- C1: one equal neighbour at d = 0.2, 0.5, 1, 2 Mpc (3D).
- C2: N = 3 and N = 10 neighbours, log M_b uniform in [9.5, 11.2], positions uniform in volume in 1 < r < 3 Mpc,
  3 seeds each (seeds 1-3 for N=3, 11-13 for N=10).
Grids: main L = 8 Mpc, N = 256 (h = 31.25 kpc). Resolution test: L = 8, N = 128. Box test: L = 16, N = 256. The box
and resolution tests are run on C1 d = 1 Mpc and C2 N = 10 seed 11 (both footings), and on the task-3 headline (early
all, one footing pair) if budget allows.

## Solver checks (graded first; both footings; main grid)
- SC1 single point mass (lens alone): flux mass ratio M(<r) / M_b vs exact (1 + sqrt(1 + 4 x^2)) / 2 (x = r / r_M,
  r_M = sqrt(G M_b / a0)) within 3 % for r in [3 h, L/4]; projected DeltaSigma vs the exact law projection (SLS1's
  law_profile construction, infinite halo) within 5 % for R in [R_lo, L/8]. (Periodic mean subtraction is expected to
  bend the far field; that is why the windows stop at L/4 and L/8.)
- SC2 two equal masses (each 8e10) at separation 0.2 Mpc, flux about their midpoint: at r = 4-8 separations (0.8-1.6
  Mpc), M_eff halo part (M - 2 M_b) within 5 % of the total-mass law (sqrt(2) x one body's halo), and NOT within 5 % of
  the linear sum (2 x one body's halo).
- SC3 linear control (mu = 1, Newton) through the same pipeline on C1 d = 1 and C2 N = 10 seed 11: s_stack = 1 within
  1e-3, and |s(R) - 1| < 1e-3 at every reported R.
- SC4 mutation: mu_wrong(x) = 2x / (1 + 2x) (the law with a0 / 2) must FAIL SC1 (> 3 % somewhere in its window).
- SC5 convergence: every joint solve reaches the 1e-4 residual; else the run is flagged and not graded.

## Task 3 (the data's neighbour field)
From `../SLS1_second_law_lensing_search/sls1_nb.npz`, W 230, excess histograms ex230 (real minus mean of bg1, bg2) per
lens, for early and late, all / rich (envh 1) / poor (envh 0). Projected excess mass in 12 log s bins from 20 kpc to 3
Mpc; deprojected isotropically to 3D shells with the same edges (inverse of the K kernel, outermost first; nothing
beyond 3 Mpc: assumption). Monte Carlo realisation: in each shell j, n_j ~ Poisson(|dM_j| / m_bar_j) bodies of sign
sgn(dM_j) (negative = a hole in the mean, allowed under T1), masses drawn from that shell's |excess| mass histogram,
positions uniform in the shell, isotropic. m_bar_j is the histogram mean. Lens mass = the type's host-free median
(early 10^10.907, late 10^10.832 Msun). K = 8 realisations per (type, env half, footing) on the main grid; same
realisations for solution, (a) and (b). Report d_sol, d_a, d_b, s_stack, and:
- early amplitude after neighbours: A = 1.766 / (1 + d) (canonical; alt 1.611 / (1 + d)), for d_sol and, calibrated to
  SLS1's own (a), d_cal = s_stack x 0.171 (W230 raw) [d_b taken as SLS1's -0.0096];
- predicted rich / poor ratio (1 + d_rich) / (1 + d_poor) for sol, a, b, against observed 1.665 +- 0.110 (x1.25 =
  +- 0.1375). REPRODUCES if the observed ratio divided by the predicted ratio... is read as: the law-only residual
  ratio R_res = 1.665 / pred within 2 sigma of 1 (sigma 0.1375 / pred): REPRODUCES; residual ratio moved from 1.665 at
  least half way toward 1 in log but not within 2 sigma: PARTLY REPRODUCES; else DOES NOT REPRODUCE.
- Mean-treatment bracket: T1 as above (excess only, mean removed). T3 (the law acting on lens + the cosmic mean baryon
  density as a lens-centred uniform sphere, Omega_b 0.049, h 0.7, out to 3 Mpc) is evaluated only in the spherical
  summed-field form, as a magnitude, ungraded.

## Verdict lines (per footing, on the main grid)
- From task 2, s_stack averaged over C1 (four d) and C2 (six): OBJECT BY OBJECT if s >= 0.7; TOTAL FIELD if s <= 0.3;
  BETWEEN otherwise. Also reported per configuration. Verdict holds only if the box and resolution tests move s_stack
  by < 0.1; else NO VERDICT (resolution).
- Environment trend: REPRODUCES / PARTLY REPRODUCES / DOES NOT REPRODUCE per the task-3 rule above. If task 3 is not
  run, "NOT RUN".
- Design constraint (if DOES NOT / PARTLY): stated with its number (the share of bracket (a) the data need vs what the
  equation gives).

## Mutation arms
SC3 (Newton through the pipeline: s = 1) and SC4 (wrong mu fails SC1). If SC3 fails, nothing is graded.

## Budget rules
4 threads, < 6 GB, grids <= 256^3, no field snapshots kept (JSON summaries only), checkpoint per configuration (JSON per
finished solve; reruns skip finished ones), SIGTERM exits cleanly.
