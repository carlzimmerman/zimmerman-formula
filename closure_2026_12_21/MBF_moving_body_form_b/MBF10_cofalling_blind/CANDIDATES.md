# MBF10 co-falling start, blind lane (part A, phase 1): candidates, derivation and plan (before any number)

2026-12-22. Blind lane of `FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md` (5db076a1ab), part A, phase 1 (the plunge,
axisymmetric). Read: that addendum's header, A2, A3, A4 and L only; `covariant_push_2026_10_22/V3_FULL_PICTURE.md`
lines 25-60; `FROZEN_CRITERIA.md` section 1; the hosted addendum's H2, H3, H5a and the H5 Observables; and the folder
`MBF6_hosted_blind/` (code base, CANDIDATES, RESULT, DEPARTURES, outputs; last commit 054df8d7e6). Nothing else of the
moving-body record was opened. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, run separately, never pooled. The charge is cold dark
energy, a gravitating field component, never a particle. Nothing here says the data favour the framework.

## 1. Equations (as MBF6, from V3 lines 47 and 53-56, mu_K = 0)

- Charge (khronon dust) elements move with Dv/Dt = -grad(phi - Xi); continuity d_t rho_tau + div(rho_tau v) = 0.
- Hold: div[(1 - mu(|grad Xi|/a0)) grad Xi] = 4 pi G rho_tau (inverted for Xi each step, MBF6's eps = 1e-4
  regularisation). Poisson: lap phi = 4 pi G (rho_b + rho_tau). Baryons: D v_b/Dt = -grad phi.
- Host: its held field enters through the outer boundary, Xi -> -g_ext z (host towards +z); its two forces on the charge
  cancel (phi_host = Xi_host + C); it pulls the baryons at g_ext along +z.
- Body frame: the body accelerates at A z_hat; every charge element gets -A z_hat in this frame, the baryons do not.
- MS and SS-HJ readings as MBF6 (MS: one Xi from the summed charge; SS-HJ: cells whose particles' velocity spread
  exceeds 0.3 sqrt(g r) get (v_min + v_max)/2). Stream off on the mesh. Stream on, as information only: MBF6's analytic
  carry-over (MS: the stream's share of Q is 4e-4 or less; SS-HJ: Hopf-Lax sweep of the body's clock in 4 r/w), which
  does not depend on how the charge started; not re-run.
- Code units as MBF6: a0 = 1, G M_b = 1, length r_M = sqrt(G M_b/a0), time T = sqrt(r_M/a0), charge q in M_b.

## 2. Back-reaction (every run, every start)

Momentum bookkeeping (MBF6 RESULT 1.5): the host pulls only the baryons; the field forces of the charge on itself
cancel in the continuum. With a held core of charge q_h (MBF6's core, r < r_fz, rigid with the body; plus, in the
optional relaxation, D's charge) the body obeys

    (1 + q_h) A = x_e - F_ext/M_b + [P(t) - P_0] + [F_h(t) - F_h,0],

- P(t): the Newtonian pull (z) of all the box's charge on the baryons, baryon-weighted (MBF6's pull weights, extended to
  all cells);
- F_h(t): the host-frame field force -grad(phi - Xi) (z) on the held charge (zero for a held state; needed for a co-falling
  one, whose core charge is pushed forward by the field);
- P_0, F_h,0: the same two numbers for the static EFE-held state on the same grid at t = 0, i.e. the grid's static
  self-pull, which is zero in the continuum (Bekenstein-Milgrom). Subtracted in every run and reported;
- F_ext: the holding force of S-SLOW (zero otherwise). For S-FORM1 and S-FORM2 the baryon mass and weights follow M_b(t)
  and the baryon density on the grid.

For S-REL this differs from MBF6's formula only by the core's field-force term. Diagnostic: total momentum
(baryons + held charge + particles, host frame) against the integral of M_b g_ext dt; its largest relative drift is
reported per run.

## 3. The co-falling start S-COF, derived from A2 and the action

**Radii.** r_t,law: the radius where the body's isolated law field equals g_ext, law_g(G M(<r)/r^2) = g_ext with the
simple-mu law, i.e. G M(<r)/r^2 = g_ext^2/(g_ext + a0) (eps-corrected in the code). r_t = sqrt(G M_b/g_ext).
The cell edge nearest R is not used; R is kept exact (section 3, construction).

**mu_e = mu(x_e) = x_e/(1 + x_e)**, x_e = g_ext/a0; the code uses 1 - mu_e = k_hold(x_e) = (1 + eps x_e)/(1 + x_e), the
hold coefficient of its own operator (difference 1e-4).

**Orientation and normalisation of the layer, derived.** sigma(theta) = -3 (1 - mu_e) g_ext cos(theta)/(4 pi G), theta
measured from +z, the direction of g_ext (towards the host). So the layer is negative on the host side, positive on the
far side. Two requirements fix the sign, and both give the same one:
1. Hold. A layer sigma_0 cos(theta) on the sphere R, in a hold operator of coefficient (1 - mu_e), gives inside D the
   uniform potential Xi_L = -4 pi G sigma_0 z/(3(1 - mu_e)) = +g_ext z, which cancels the host's Xi_host = -g_ext z.
   Inside D the charge then feels the host's pull on phi (+g_ext) but not the host's holding gradient: it is pulled
   along with the baryons. Outside D the layer gives the dipole g_ext R^3 cos(theta)/r^2 in Xi.
2. Momentum. Through Poisson the same layer gives inside D phi_L = (1 - mu_e) g_ext z, i.e. it pulls the baryons
   backwards by (1 - mu_e) g_ext. So A = mu_e g_ext, and the charge inside D feels mu_e g_ext - A = 0 in the falling
   frame. At R = r_t,law, M_b(<R) + M_D = R^2 g_ext/G and G M_b(<R)/R^2 = g_ext mu_e, so
   M_D/(M_b(<R) + M_D) = 1 - mu_e exactly: the layer's pull gives A = M_b g_ext/(M_b + M_D), A2's initial fall rate.
   (For a Plummer body the baryons outside R feel the layer's dipole instead; at R = r_t the identity does not hold and
   the frozen rate and the layer's pull differ; that difference is part of the residual.)
Both statements use a uniform, isotropic hold coefficient near R; the real operator is anisotropic and the field just
outside R varies with theta, so the constructed state is not exact. Its residual is measured.

**Construction on MBF6's grid (per system, footing and R).**
- Cells wholly inside R: the isolated held charge, spherical (uniform in cos theta), shell by shell from
  Q_iso(<r) = r^2 (g_law - g_N)/G (MBF6's `q_iso`); the inner boundary keeps MBF6's isolated inner flux.
- The cell containing R: the isolated charge between its inner edge and R, plus the static EFE charge of that cell times
  (r_out^3 - R^3)/(r_out^3 - r_in^3).
- Cells wholly outside R: the static EFE-held charge (MBF6's `static_efe`, unchanged).
- The layer: ring charges q_j = sigma_0 2 pi R^2 (cos^2 theta_j,lo - cos^2 theta_j,hi)/2 (exact ring integrals, net zero),
  spread over the two cells whose centres bracket R in ln r (linear weights; total kept), carried by separate particles
  that sit at the cell centres, so that their deposit is exact (no frozen correction for the layer).
- MBF6's held core (cells r < r_fz) holds whatever charge the start puts there (for S-COF the isolated charge).
- Velocities: every element at rest relative to the host at t = 0, as the body (D's charge moves with the baryons from
  then on only if the forces make it). Initial fall rate A(0) = M_b g_ext/(M_b + M_D) (A2), M_D = Q_iso(<R) (the layer
  has no net charge). From the first force evaluation on, the back-reaction of section 2 decides A; its value at t = 0 is
  reported beside A2's.
- **Residual at release:** at t = 0, with A(0) as above, a_res = -grad(phi - Xi) - A(0) z_hat on the charge inside D
  (excluding the two layer cells): the charge-weighted mean z-component and the |q|-weighted rms of |a_res|, over r < R
  and over r < R/2, each as a fraction of g_ext; also the same just outside D (information).
- **Optional relaxation** (P6 below): D's charge and the layer held rigid with the baryons for one plunge t_f, the body
  falling by section 2, the outside free; then release. If run, the S-COF word is taken from whichever of the two starts
  (as constructed, relaxed) has the smaller rms residual at release; the other is reported beside it. If not run, the word
  is from the start as constructed.

**R choices.** R = r_t,law (primary) and R = r_t (variant), for the wide binary and Pal 4.

## 4. The other starts

- **S-REL (control):** MBF6's start (static EFE-held charge, released from rest), with the back-reaction of section 2.
  Compared with MBF6 by the lead (f_EFE, r_s, t_f at the compared points); reported here with MBF6's numbers beside it.
- **S-SLOW:** S-REL's state, body held by F_ext = M_b g_ext (1 - t/T_r) for t < T_r, 0 after; T_r = 10 plunge t_f (30
  not affordable); run to T_r + 5 t_f.
- **S-FORM1:** M_b(t) = M_b min(1, t/T_g), T_g = 10 plunge t_f, free fall from t = 0. The box starts with the host's
  standing charge only: uniform density rho_G (MBF6's Milky Way phantom density at the place, per footing) as particles at
  rest relative to the host, plus the same in the core cells. The force on that charge at t = 0 (its own uniform field,
  which in the host is balanced by the host's large-scale field) is subtracted as a frozen correction, so that it starts
  held. Run to T_g + 5 t_f. Charge is conserved (continuity; the SS merge conserves it too), so the body's charge can only
  be gathered host charge: the bound rho_G (4 pi/3) r^3/Q_EFE(<r) times the focusing is stated beside the run.
- **S-FORM2 (Pal 4):** a Plummer sphere of fixed mass, scale a(t) = a_f [10 - 9 min(1, t/T_c)] (from 10 r_h to r_h,
  homologous, linear in time), T_c = 10 plunge t_f, free fall from t = 0; (i) the box with the host's standing charge only,
  as S-FORM1; (ii) the diffuse cloud's static EFE-held charge (MBF6's `static_efe` at scale 10 a_f). Run to T_c + 5 t_f.
- **p1:** S-COF (R = r_t,law) with the charge inside D (not the layer, not the held core) displaced rigidly by 0.1 R along
  the push, i.e. by -0.1 R z_hat (away from the host).
- **p2:** S-COF (R = r_t,law) with g_ext raised for one pulse and then lowered. Wide binary: +20 per cent for one plunge
  t_f (A2). Pal 4: MBF5's peri column is not open to this lane, so the factor and the duration are derived here: deep-law
  scaling x proportional to 1/r, x_peri/x_e = 104.1/65 = 1.60 (H3's law-orbit pericentre 65 kpc); one pericentre crossing
  time t_peri = r_peri/v_peri, with v_peri from energy conservation in the law's logarithmic far field,
  v_peri^2 = w^2 + 2 v_c^2 ln(104.1/65), w = 152 km/s, v_c = (G M_MW a0)^(1/4) with MBF6's Milky Way baryons
  (6.9e10 Msun), per footing. The pulse starts at t = 1 plunge t_f.

## 5. Systems, inputs, cores, grids (as MBF6, stated)

- Wide binary: 1.5 Msun point mass at the Sun, g_ext = 1.778e-10 m/s^2 (x_e = 1.8995 canonical, 1.5718 alt); graded
  10 kAU; also 5, 20 and 30 kAU (30 for A4). Bare law, the screen moved below 200 AU (no screen in the box: the grid starts
  at 0.01 r_M, about 100 AU, inside the held core). Grid 0.01-1000 r_M, 100 x 48; held core r_fz = 0.2 r_M; particles
  out to 200 r_M.
- Pal 4: 1.53e4 Msun Plummer, 3D half-mass radius r_h = 15.9 pc (a = 12.19 pc), x_e = 0.092 / 0.084; graded r_h, 2 r_h as
  information. Grid 0.01-2000 r_M, 106 x 48; held core r_fz = 0.05 r_M; particles out to 300 r_M.
- **Screen for Pal 4:** MBF6 ran the bare law (no L* stiffness term in its solver), so this lane runs the bare law.
  The L* screen as adopted is NOT run: lines 25-60 give its dispersion but not a static or time-dependent solver form
  this lane could build blind in the time; Pal 4's words are for the bare law only, and that is stated as missing.
- "Core radius" in A3's words = r_fz (0.2 r_M wide binary, 0.05 r_M Pal 4).
- mu_K = 0 only (A2). Both footings separately.

## 6. Observables, as A3, made precise before any number

- f_EFE(r, t) = Q(<r, t)/Q_EFE(<r) (MBF6's Gauss-law share); f_rel(r, t) = Q(<r, t)/Q_COF(<r, 0) (S-COF, p1, p2).
- Radii: a ladder of 120 log steps from 0.05 to 30 r_M, plus R/2, R and the graded radii.
- r_e(t): over the ladder radii between 2 core radii and R (the co-falling state's own region): the smallest ladder radius
  from which f_rel < 0.5 at every ladder radius up to R, refined by linear interpolation in ln r at the crossing; if
  f_rel(R) >= 0.5, r_e is reported as "not below 0.5 at R". dr_e/dt from the change over the last plunge t_f.
  f_rel beyond R (the outer EFE charge, left behind by a falling body) is reported as information.
- a(t)/g_ext; the residual at release (section 3); r_s (first ladder radius where f_EFE < 0.5), t_f.
- **Plunge t_f** (per system and footing): the time at which f_EFE at the graded radius of my own S-REL MS run first falls
  below 0.5 (the time to reach the stripped state). t90 (90 per cent of the change) is reported as information, not used,
  because it drifts with the run length while the state still creeps. Run lengths are set beforehand from MBF6's record
  strip times (wide binary 1.70 T / 2.00 T, Pal 4 39.0 T / 43.0 T, canonical / alt) times 1.1; if my own t_f turns out
  longer, the shortfall is stated (or the run extended where affordable).
- Run lengths: 10 t_f for S-REL, S-COF, p1, p2; T_r/T_g/T_c + 5 t_f for S-SLOW, S-FORM1, S-FORM2. Extension to one orbital
  period P only where affordable; otherwise the length reached is stated.

## 7. Words, as A3 (applied, not changed)

- Per S-COF run: COFALLING-PERSISTS (f_rel >= 0.9 at R/2, at R and at graded radii inside R, at every diagnostic time);
  COFALLING-ERODES-TO-r (f_rel(R) < 0.5 at the end, r_e settled within 10 per cent over the last t_f, r_e* >= 2 core radii;
  reported with r_e* and the rate); COFALLING-UNSTABLE (f_rel < 0.5 at every ladder radius from 2 core radii to R at the
  end). If none applies, the numbers are given and "no frozen word applies" is said.
- Stability (p1, p2 against the unperturbed S-COF of the same reading and footing), on f_rel at R/2 and R: STABLE if
  max |delta f_rel| over the last t_f <= 0.02; MARGINAL if it is <= 0.1 there and never exceeded 0.1 after the
  perturbation's start except by its initial size (p1); UNSTABLE if it grows beyond max(0.1, its initial size) or the
  perturbed run ends with f_rel(R) < 0.5 where the unperturbed one does not. The class is the worse of p1 and p2.
- Formation (S-FORM1; S-FORM2 per bracket): f_EFE at the graded radius at the end: GATHERS >= 0.5, PARTIAL 0.1-0.5,
  EMPTY < 0.1.
- S-REL "STRIPPED" is read as f_EFE < 0.5 at the graded radius at the end (the hosted words beyond H5's observables are not
  open to this lane).
- Lane words per reading and footing: START-DEPENDENT / START-INDEPENDENT-STRIPPED / NOT EVALUABLE as A3. A start not run
  in a reading or footing makes START-INDEPENDENT-STRIPPED NOT EVALUABLE there unless a stated reading-independent bound
  covers it (charge conservation for S-FORM1 and S-FORM2 (i)).
- If a start keeps the law for the wide binary: A4's gamma_pred(r) = 1 + f_EFE(r)(gamma_static - 1) at 10, 20 and 30 kAU
  with A4's bands (canonical [1.1614, 1.1814], alt [1.1917, 1.2267]) and A4's grading against DR4 (1.1375 +- 0.0475,
  1.1575 +- 0.0487; CONSISTENT < 2 sigma, TENSION 2-3, EXCLUDED > 3), flagged POST HOC.

## 8. Controls and the mutation

- Held at rest (A = 0, S-REL's state): max |f_EFE - 1| must stay below 1e-6 (MBF6: 4e-13 / 7e-12).
- S-REL against MBF6's record (the lead compares; here both are printed).
- The layer's exact deposit, the S-COF charge Q_COF(<r) against the formula at every ladder radius, and A(0) of the
  back-reaction against A2's M_b g_ext/(M_b + M_D).
- **MUTATE twin** (env MBF10_MUTATE=1, the same script): the +grad Xi force on the charge is dropped (charge feels -grad phi
  only). It must fail the held-at-rest check (max |f_EFE - 1| > 0.01) or S-REL (f_EFE at the graded radius differs from
  the main run by more than 0.05). Outputs `mbf10_mutate_*`, never sharing a name or case variant with the main ones.

## 9. Numerics and budget

- Code: copies of MBF6's `mbf6_core.py`, `mbf6_dyn.py`, `mbf6_mw_rho.py` into this folder under new names, extended; MBF6's
  files are not edited. The Newton solve of the hold equation may reuse a factorised Jacobian over several steps (chord
  iterations) to the same tolerance; the held-at-rest control and S-REL against MBF6 are the checks. Time step, particle
  lattice (3 x 3 per cell), CIC, the merge threshold, the absorption into the core and the grid are MBF6's.
- Shared machine: at most 3 processes, each nice -n 10, OMP/BLAS threads 1, under 4 GB, about 90 minutes; about 4 hours of
  wall in all.
- Priority (what does not fit is listed as not run; words that need it are NOT EVALUABLE or rest on a stated bound):
  - P0: held-at-rest control, main and MUTATE (wide binary and Pal 4, canonical, short);
  - P1: S-REL MS and S-COF (R = r_t,law) MS, both systems, both footings;
  - P2: S-REL SS-HJ and S-COF (r_t,law) SS-HJ, both systems, both footings;
  - P3: S-COF (R = r_t) MS, both systems, both footings;
  - P4: p1 and p2 on S-COF (r_t,law) MS, canonical, then alt;
  - P5: S-SLOW MS, S-FORM1 MS, S-FORM2 (i), (ii) MS (Pal 4), canonical, then alt;
  - P6: the relaxed S-COF; P3-P5 in SS-HJ.
- Outputs: `mbf10_dyn_<system>_<footing>_<start>_<reading>[_tag].{out,json}`, `mbf10_mutate_*`, `mbf10_tables.out`,
  `RESULT_PHASE1.md`, `DEPARTURES.md`. Large logs stay untracked.
