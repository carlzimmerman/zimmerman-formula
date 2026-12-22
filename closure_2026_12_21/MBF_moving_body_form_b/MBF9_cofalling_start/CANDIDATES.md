# MBF9_cofalling_start (part A, phase 1, open lane): CANDIDATES

Committed alone, before any script or number of this lane. Contract: `../FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md`
Part A (A1-A4) and L; where it is silent, `../FROZEN_CRITERIA_HOSTED_ADDENDUM.md` (H3 inputs, H5a lines) and
`../FROZEN_CRITERIA.md` section 1 hold. Phase 1 only: the radial plunge in MBF5's axisymmetric solver. Phase 2 (circular,
MBF7's 3-D core) is not part of this file.

Information only: adopts nothing, moves no gate word; the rows keep their grading (hosted rows their static grading).
kappa = 1/2, 5.41 and L* are FITTED. The footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) are run separately
and never pooled. The clock's charge is cold dark energy, a gravitating field component, never a particle. Nothing here
says the data favour the framework. mu_K = 0 only (graded); P9 is not evaluated.

## 1. Code

- `mbf9_core.py`, `mbf9_run.py`: copies of MBF5's `mbf5_core.py` / `mbf5_run.py` (MBF5's files are never edited; the
  copies say so in their headers). Scaled units G = M_b = a0 = 1 (length r_M, time t_M), body frame, axisymmetric
  (r, theta) finite volumes, non-linear hold solve and Poisson on one stencil, pressureless charge streams, rigid held
  core inside r_in. Extensions, each switchable and printed in every run record:
  1. **Back-reaction in every run.** a_body(t) = a_drive(t) + [P_b(t) - P_ref], where P_b is MBF5's "selfb" pull: the
     baryon-weighted mean of -d_z phi over the grid baryons, plus the core baryons pulled by the box charge (MBF5
     `mbf5_run.py` lines 133-139, copied). a_drive = g_ext for free fall. P_ref is the grid's static self-pull
     reference: P_b of the start's own static configuration where that configuration is static (S-REL, S-SLOW, S-FORM),
     and P_b of the static EFE state for S-COF (whose t = 0 pull on the baryons is physical, not a grid error). The size
     of P_ref - g_ext (the grid's static self-pull) is reported per system. For S-REL this is MBF5's selfb exactly.
     The core's held charge is carried with the body without entering the momentum budget (as MBF5); its size against
     M_b is printed (the momentum leak M_in a / (M_b g)).
  2. **Stiffness (L* as adopted).** The v3s stiffness as the charge force -gamma_L grad rho_+, gamma_L = 4 pi G L*^2/2
     (MBF3 `mbf3_core.py` lines 259 and 323-326, X8's form), L* = 21.682 / 22.849 pc (canonical / alt, MBF3 line 27).
     Recomputed every step from the current density (not only at field solves); the time step obeys the CFL condition
     with the sound speed sqrt(gamma_L rho_+). The static held states with the stiffness on (EFE and isolated) are found
     by damped relaxation of the line-47 states (friction time 2 t_M, body held at rest, a_body = 0) until the share at
     every graded and fine radius changes by less than 1e-3 per 10 t_M; that state is then S-EFE / the isolated state
     of the L* runs. Held-at-rest check without friction for 10 plunge t_f: f within 0.02, else a departure.
  3. **Time-dependent baryons** (S-FORM): rho_b and the core's baryon mass recomputed at each field solve.
  4. **Constrained relaxation** (S-COF-R variant only): velocity set to 0 in the body frame inside D every step.
- `mbf9_systems.py`: scaled inputs of the systems (H3 numbers as MBF5 mapped them, `mbf5_systems.out`, recomputed by a
  copy of its code), plus R, the plunge t_f, L*/r_M, pericentre pulse factor and duration. MUTATE twin.
- `mbf9_batch.py` (at most 3 processes, nice -n 10, OMP_NUM_THREADS=1, wall cap 90 min each), `mbf9_aggregate.py`
  (observables, words, tables), `runs/*.json` (compacted), `RESULT_PHASE1.md`, `DEPARTURES.md`.

**Grid.** MBF5's "xlo" (dln r = 0.12, 24 theta cells) for every graded run; "lo" (0.08, 32) as a convergence check on
S-COF and S-REL for the wide binary and Pal 4 (bare, canonical, MS). Box 2000 r_M. Cores as MBF5: r_in = 0.3 r_M for the
wide binary (a check at 0.15 r_M on S-COF and S-REL, canonical MS), 0.05 a for the Plummer bodies.

## 2. Systems (H3 inputs, MBF5's mapping)

| system | body | graded r | screen | footings |
|---|---|---|---|---|
| WB | point mass 1.5 Msun, x_e = 1.778e-10 / a0 | 10 kAU (and 5, 20 kAU) | bare law (screen moved below 200 AU) | both |
| Pal 4 | Plummer, a = r_h = 15.9 pc (MBF5's convention), x_e 0.092 / 0.084 | r_h (2 r_h information) | L* as adopted; and bare law | both |
| Pal 3 | Plummer, a = r_h = 20.2 pc, x_e by PAL1's convention (MBF5) | r_h | L* as adopted | both |

Pal 3 with the bare law is run as S-REL only, a second control against MBF5.

**R** (the co-falling sphere D):
- R = r_t,law: the outer radius where the body's own isolated law field (bare: law S of the enclosed baryons, as MBF4;
  L*: the radial pull of the relaxed isolated stiffness state) equals g_ext. Primary. If that field nowhere reaches g_ext
  (expected under L*, MBF4 4a note), D is empty, S-COF(r_t,law) is not constructible and is reported as such.
- R = r_t = sqrt(G M_b / g_ext): run for the wide binary and Pal 4 (both screens); for Pal 3 L* as an extension
  (information) if r_t,law is empty.
- On the grid R is moved to the nearest radial face; that face is reported.

**Plunge t_f** (per system and footing, at the graded radius): the larger of 2.3 sqrt(2 r / g_ext) (part B's scaling)
and MBF5's measured multi-stream t_f at that radius (`MBF5_hosted_numerics/RESULT.md` section 3). Run length: at least
10 t_f after the end of any ramp, pulse or contraction.

## 3. Starts (A2), each with back-reaction

- **S-REL (control):** the static EFE held state, released at t = 0. Control targets (record, MBF5 RESULT section 3,
  effect (ii), whose selfb run equals its fixed run within 0.001 where both exist): f_EFE(10 kAU) = 0.237 / 0.202
  (WB canonical / alt, MS and SS); Pal 4 r_h 0.000 / 0.000; Pal 3 r_h 0.000 / 0.000 (bare); word STRIPPED in each.
  PASS if within 0.05 and the same word; else the part A words of that system, reading and footing are NOT EVALUABLE
  until the term is found. For the L* systems there is no record: S-REL is reported, the held-at-rest check is the
  control.
- **S-COF:** inside D (cells with centres below R) the isolated held charge (line 47 with the body's baryons alone;
  under L* the relaxed isolated stiffness state), and the core's isolated held charge; on D's surface MBF4's layer,
  sigma(theta) = -3 (1 - mu_e) g_ext cos(theta)/(4 pi G), theta from the fall direction (negative on the leading side),
  mu_e = x_e/(1 + x_e), integrated exactly over each theta cell and put half in the last cell inside R and half in the
  first cell outside (total kept per theta cell; the total over the sphere is zero); outside D the static EFE held
  charge. All charge at rest in the body frame at t = 0 (the body starts at rest relative to the host charge).
  a_body(0) = g_ext M_b/(M_b + M_D), M_D = the charge inside R (grid plus core). From the first field solve on, the
  back-reaction sets a_body; its value at t = 0 is printed beside g_ext M_b/(M_b + M_D).
  - **Residual at release:** the force on the charge inside D in the body frame, grad(Xi - phi) - a_body(0) z-hat, as a
    fraction of g_ext: the |rho|-weighted mean z component, the |rho|-weighted rms magnitude, and the same over the two
    layer cells; S-REL's value is printed beside.
  - **S-COF-R (optional, MS, primary R only):** relaxed for 0.25 plunge t_f with the charge inside D held to move with
    the baryons (velocity zero there), a_body = g_ext M_b/(M_b + M_D) during it; then released. Residual reported at
    release.
- **S-SLOW:** S-EFE held by F = M_b g_ext ramped linearly to 0: a_drive = g_ext min(1, t/T_r), T_r = 10 t_f, and 30 t_f
  (MS only).
- **S-FORM1:** M_b(t) = M_b min(1, t/T_g), T_g = 10 t_f (and 30 t_f, MS only); no own charge at t = 0 (the box holds the
  host's uniform standing charge rho_G only, as MBF5); falls freely from t = 0.
- **S-FORM2:** Plummer of fixed mass, scale a(t) = a_f [10 - 9 min(1, t/T_c)], T_c = 10 t_f; a_f = r_h for the
  clusters; for the point-mass wide binary a_f = 0.1 r_M (about 1 kAU; the formation of a star from a cloud core of
  10 kAU), stated as this lane's choice. Brackets (i) no own charge; (ii) the static EFE held charge of the diffuse
  cloud (a = 10 a_f). f_EFE and f_iso at the end are taken against the final body's static states.
- **Perturbations of S-COF (primary R):**
  - p1: the grid charge inside D (layer included, core excluded) displaced rigidly by 0.1 R along the push, i.e.
    toward -z (against the fall), by interpolation in (ln r, theta), its total kept.
  - p2: g_ext raised by x_peri/x_e (MBF5's peri column: Pal 4 0.1386/0.092 and 0.1253/0.084, Pal 3 0.2193/0.0979 and
    0.1977/0.0887) for one pericentre crossing time t_peri = r_peri / V_c(r_peri) (V_c from PAL1's law field of the
    record's Milky Way, as MBF5's systems code), then lowered; wide binary +20 per cent for one plunge t_f. Run to
    t_peri + 10 t_f.

**Readings.** MS (own charge and the host's standing charge as two streams) and SS-HJ (one stream), stream off (body at
rest relative to the host charge at t = 0, falling freely), side by side, never merged. All starts in both readings,
except the 30 t_f variants (MS only). SS with the stream on (information): S-REL and S-COF for Pal 4 bare, canonical, W
from H3, MBF5's pass-through core, 12 t_M. The wide binary with the stream (W about 600) is not run (CFL).

**Run lengths.** 10 plunge t_f after any ramp; a start whose state persists (COFALLING-PERSISTS at 10 t_f) is extended
toward one orbital period where affordable (WB: up to 300 t_M; clusters: up to 2000 t_M), else the length reached is
stated.

## 4. Observables and words (A3, applied mechanically)

- f_EFE(r, t) as MBF5: (g_avg - g_N)/(g_static,EFE,avg - g_N), g the direction-averaged radial pull, against the
  static EFE state of the same body on the same grid (L* runs: the relaxed stiffness state).
- f_rel(r, t) = (g_avg(r, t) - g_N)/(g_avg,COF(r, 0) - g_N), which by Gauss's law is Q(<r, t)/Q_COF(<r, 0).
- r_e(t): the smallest fine radius beyond which f_rel < 0.5 (read out to 5 R); its rate from the last plunge t_f.
- a(t)/g_ext.
- Words, per system, R, reading and footing: COFALLING-PERSISTS / -ERODES-TO-r / -UNSTABLE exactly as A3, with
  2 core radii = 2 r_in; if none applies, "no A3 word" with the numbers. Stability (p1, p2): the change of f_rel at R/2,
  R and the graded radius against the unperturbed S-COF run, STABLE / MARGINAL / UNSTABLE as A3. Formation words at the
  graded radius, per bracket and T. Lane word per reading and footing: START-DEPENDENT / START-INDEPENDENT-STRIPPED /
  NOT EVALUABLE over WB (10 kAU), Pal 4 (r_h; L* and bare given separately) and Pal 3 (r_h, L*), for the systems whose
  static extra pull exceeds 10 per cent of Newton.
- If any start ends with f_EFE >= 0.5 at the wide binary's 10 kAU: gamma_pred(r) = 1 + f_EFE(r) (gamma_static(r) - 1)
  at 10, 20 and 30 kAU with Arm A [1.1614, 1.1814] canonical and [1.1917, 1.2267] alt, graded by H5a against
  1.1375 +- 0.0475 / 1.1575 +- 0.0487, flagged POST HOC, with a(t)/g_ext and its consequences (A4).

## 5. Controls, mutation, analytic note

- Held at rest (a_drive = 0, no back-reaction needed): S-EFE for WB and Pal 4 bare (and the relaxed L* states), f within
  0.02 over 10 t_f.
- S-REL against MBF5 (section 3).
- **Mutation** (env MBF9_MUTATE=1): the +grad Xi force on the charge dropped (MBF5's mutation 1). Run: held at rest and
  S-REL for WB and Pal 4 bare, canonical, MS. It must fail the S-REL control or the held-at-rest check. Outputs
  `*_MUTATE.*`, separate.
- **Analytic note (stated before any number).** Inside D the co-falling charge needs Xi - phi = a z + C_in; outside,
  charge at rest in the host needs Xi - phi = C_out. If Xi and phi are both continuous at r = R, then
  a R cos(theta) + C_in = C_out for every theta, so a = 0. A sharp co-falling sphere with a > 0 therefore needs a jump
  of Xi - phi across its surface, or a shell outside D that is neither held nor at rest. The solver's Xi and phi are
  continuous, so the constructed S-COF must carry a residual force somewhere near R; this is what the residual reports.
  Certified in Lean (`MBF9.lean`, with a mutant twin `MBF9_MUTATE.lean` that drops R != 0 and must fail).

## 6. Budget and rules

At most 3 processes at a time, each nice -n 10, under 4 GB and about 90 min; total wall about 4 hours; own PIDs tracked.
Commits with explicit paths inside this folder; no push. Logs untracked; committed outputs a few MB at most. No home
paths, usernames, emails or URLs in committed files. Departures in `DEPARTURES.md` with reasons; frozen lines never
changed after the fact.
