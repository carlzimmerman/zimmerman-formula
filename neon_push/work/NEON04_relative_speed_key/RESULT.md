This lane adds a new constant: alpha, with the shape of its switch (a function G, a switch speed and a steepness m of
at least 4.4 / 5.1), on top of AEK1's own aether constants.

# NEON04 RESULT: a dust stiffness keyed on the clock's relative speed through the law's frame (2026-11-29)

Written by Claude (Opus 5.5), acting on an idea proposed by Gemini's model "Neon"; this is not Neon's own work.
Criteria `CRITERIA.md`, sha256 c8a28773b576234a2ed896617c545d0fb98e13f7b3d7f00e1996906492a513f4, frozen
2026-11-29T22:43:47Z, before any number of this lane. Not blind (the criteria list what had been seen). A0 is an
implementation note written before the numbers; A1-A3 are POST HOC and kept apart (`AMENDMENTS.md`). Cold dark energy is
a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never
pooled. Adopts nothing; does not touch rule 6 as adopted. Nothing here says the data favour the framework or LCDM.

## 1. Words

| part | canonical | alt |
|---|---|---|
| **Lane, as frozen** | **NO VERDICT** | **NO VERDICT** |
| A, the window (derived web behaviour, D1) | OPEN: r_x = x_gal,min / x_web,max = 11.07, so m >= 4.40 | OPEN: r_x = 8.85, m >= 5.10 |
| B, health, alpha > 0 (the sign the switch needs; graded) | NO VERDICT: N_tr up to 0.37 per transit | NO VERDICT: N_tr up to 0.27 per transit |
| B, health, alpha < 0 (reported) | HEALTH FAILS (gradient / two-stream), 12 of 12 cells | HEALTH FAILS (gradient / two-stream), 12 of 12 cells |
| B, key-off control (AEK1's frame and plain dust) | HEALTH PASSES (N_tr <= 0.041) | HEALTH PASSES (N_tr <= 0.037) |
| D, Neon's disformal form | DISFORMAL FAILS AT ITS ZERO POINT; DISFORMAL BAND TOO NARROW | same |
| S1, settled cold part | NO SETTLED KEEP-OUT (exact, sympy) | same |
| D1, AEK1's frame on the web (sympy) | at C = 2 the frame falls in Phi_N, the cold part in Phi | same |
| known answers KA1-KA7 | all PASS | all PASS |
| twins | MT1a reads KEY WINDOW CLOSED (bites); MT1b reads OPEN, as required; MT2 reads HEALTH FAILS (ghost / gradient / two-stream) (bites) | same |

Priors (frozen) against the outcome: part A OPEN 65 % (came out OPEN); alpha > 0 health NO VERDICT 15 % (NO VERDICT;
two-stream 55 % did not come out as graded); alpha < 0 gradient 70 % (gradient); lane NO VERDICT 10 % (NO VERDICT);
disformal zero point fails 95 % (fails).

**Said plainly.**
- The key does what Neon said at the two ends. It is exactly 0 on FRW. Early perturbations give at most 1.2e-9, which
  is below 1/120 of the softest galaxy's value. In galaxies the clock falls through the standing frame at v_k = 163-579 /
  171-606 km/s, so the key there is 1.5e-7 to 2.0e-6.
- **On the web, AEK1's own equations decide the frame's motion, and they make it follow the cold flow.** With c14 = 0
  the law gives C = 2 on the linear web. Poisson then forces the frame to fall in the Newtonian potential of the matter.
  The cold part falls in the full potential, so the two part only by the velocity the phantom gives the dust.
  - With that kick capped at the Newtonian velocity, the web's median relative speed is 39-49 km/s (canonical) and
    41-57 km/s (alt). The softest galaxy has 163 / 171 km/s.
  - The window is open by a factor 11.1 / 8.8 in the key. Across that factor the switch must cut mu^2 by 3.9e4 / 6.7e4,
    so f must fall at least as fast as x^-4.4 / x^-5.1 (v^-8.8 / v^-10.2).
- **The open window is fragile.** It holds only in the most favourable reading.
  - If the frame stayed in the cosmic frame, the web's median speed is 329-485 km/s and the window is closed in 8 of
    12 cells on each footing.
  - If the phantom's kick is not capped at forest scales, it is 308-558 km/s, again closed in 8 of 12.
  - The cap is needed because at the frame speed the softest cell needs, AEK1's law is already on at forest scales
    (R_v = 1 at k_h = 1.5-1.9 h/Mpc at z 2-3). That is AEK1's own failure at its strict web line.
- **Health.** There is no ghost anywhere: the key does not enter the kinetic matrix.
  - alpha < 0 is ill-posed wherever the soft dust is hot (beta^2 > 1/m), which is every cell at the keep-out density.
  - alpha > 0 is hyperbolic. It is stable for k along the stream at both densities, which agrees with SLP1's 1+1
    Hessian.
  - At oblique k the key's curvature gives the frame's tilt along the stream a negative mass squared that scales with
    the dust density: the frame is pulled toward the dust's velocity.
  - At the keep-out density (0.345 / 0.215 of the phantom at R_k) this grows 2.1-70 e-folds per transit if the frame's
    spin-1 gradient is c1 c^2 = s^2. For the 9.4 cells that is the size of SKV1's 13-74.
  - It grows 0.10-0.37 e-folds per transit (under 1e-6 in 4 of 12 canonical and 8 of 12 alt cells) if c1 = 2, which
    puts the spin-1 mode at light speed.
    The frozen rule takes the smaller of the two, hence NO VERDICT.
  - At the mean cold density the growth is 0.006-0.042 per transit, the same as with the key off. That is AEK1's own
    gravitational streaming mode, not the key's.
- **The background the brief asks about does not last at the keep-out density.** The key pulls on the frame. Within one
  transit that pull changes the frame's polarization by 1.9-142 times the law's own value. A stream through a standing
  frame then survives only 0.007-0.52 of a transit. At the mean cold density it survives 1e3-5e4 transits.
- **A settled cold part is not kept out at all (S1).** Dust at rest in a standing frame has gamma_rel = 1 exactly, so it
  has the FRW stiffness and gathers as cold dust. FLH1's keep-out caps are hydrostatic, and this key cannot meet them:
  any keep-out would have to keep the cold part moving above the switch speed, and the lane does not compute whether
  any flow does that.
- **Neon's disformal form fails at once.** Tuned to switch, it moves the clock's zero point on the web by 0.03-0.06.
  The cold component's own offset there is 5e-13 to 3e-11, a factor 9e8 to 1.2e11 smaller. It is soft only in a band
  1.3e-5 wide in speed, against the factor 3.5 the cells need.

## 2. How AEK1's frame moves on the linear web (D1, `neon04_derive.out`)

The lemma linearises AEK1's 1D reduction with the law's term at small a (J = C_law a^2 / 16 pi G, C = c14 + C_law).
- P = C_law a / (8 pi G), and Phi_xx = 4 pi G rho + 4 pi G d_x(C a / 8 pi G) (residuals 0).
- Integrating once gives a (1 - C/2) = v_u,t + grad Phi_N.
- At C = 2 (c14 = 0, a << a0, q < 1/2 on the web) the frame obeys v_u,t = -grad Phi_N for any a. The cold part obeys
  v_d,t = -grad Phi = -grad Phi_N - a, so (v_u - v_d),t = a.
- So on the web the frame is geodesic in the matter's Newtonian potential, not in the full one. Any primordial relative
  velocity decays as 1/a, and the relative speed is the phantom's kick. AEK1's A4 integral gives it as R_v = v_rel / v_N.
- R_v is about 0.6 p/g_N in the matter era (KA4: 0.60000).
- The relative speed grows as (s k)^2: at the governing frame speed it reaches the Newtonian speed at
  k_h = 1.5-1.9 h/Mpc for z 2-3.
- AEK1 therefore settles the question, and the derived limit (L1) governs part A. The other limit (L2, frame in the
  cosmic frame) is reported.

## 3. Part A numbers (`neon04_numbers.out`, `.json`)

Median relative speeds (0.888 x the 3D rms) and key values x = gamma - 1. Governing speed s = 184.5 / 201.6 km/s, the
smallest of AEK1's s_gal, which is the most favourable choice for the key. Linear spectrum: EH no-wiggle with QX15's
A_s (sigma8 0.8449 / 0.8448, KA6).

| regime | canonical | alt |
|---|---|---|
| FRW background, z 3400 and BBN | x = 0 exactly | 0 exactly |
| radiation-era bound (rms 16.65 km/s; Phi_p 2.78e-5) | x_median 1.22e-9 = 0.0082 x x_gal,min | 1.22e-9 = 0.0075 x x_gal,min |
| forest z 2 (k_h <= 14.96): L1 governing | 49.0 km/s, x 1.34e-8 | 52.2 km/s, 1.52e-8 |
| forest z 3: L1 governing | 38.7 km/s, 8.33e-9 | 41.3 km/s, 9.48e-9 |
| today z 0 (k_h <= 1): L1 governing | 48.3 km/s, 1.30e-8 | 57.5 km/s, 1.84e-8 |
| same three, L1 at s = 308.6 km/s | 70.3 / 55.9 / 99.6 km/s | same |
| same three, L1 uncapped | 467 / 308 / 48 km/s | 558 / 368 / 58 km/s |
| same three, L2 (frame in the cosmic frame) | 376 / 329 / 485 km/s | 376 / 329 / 485 km/s |
| galaxy: v_k over the 12 cells | 163.1-578.8 km/s; x_gal,min 1.481e-7 (z 0, k 2, 9.4) | 171.0-606.2; 1.627e-7 |
| **window (governing)** | **x_web,max 1.34e-8 < 1.48e-7: OPEN; 0 / 12 cells closed** | **1.84e-8 < 1.63e-7: OPEN; 0 / 12** |
| cells closed: L1 at each cell's own s_gal / at 308.6 / uncapped / L2 | 0 / 0 / 8 / 8 of 12 | 0 / 0 / 8 / 8 of 12 |
| switch: R_mu = (198 / mu_gal)^2; minimal slope m | 39204; m = 4.40 | 66990; m = 5.10 |
| forest-line switch (17.0 per Mpc), reported | R_mu,F 289; m_F 2.36 | 494; m_F 2.85 |

SI hand check: (163.14 km/s / c)^2 / 2 = 1.4807e-7; (49.0 / c)^2 / 2 = 1.336e-8; ln 39204 / ln 11.07 = 4.40;
Phi_p = (10 / 16.62) sqrt(2.137e-9) = 2.78e-5.

## 4. Part B numbers (health; `neon04_numbers.out`, `.json`, A1, A2)

The quadratic action is written in the frame's rest frame. The dust streams at V = v_k. The frame stands with
acceleration g_law(R_k), with C_L = 2t^2 = 1.54-1.83 and C_T = 2t, and with gamma_L kept. The fields are phi (the dust
potential), w (the frame tilt, three components) and the Newtonian potential. The five dust terms were checked in sympy
(KA3). Grid: k R_k from 1 to 1e5, angles 0-180 degrees.

| quantity | canonical | alt |
|---|---|---|
| beta = c_s / V at rho_hi / rho_lo | 1.26-9.49 / 0.07-0.39 | 1.30-9.80 / 0.09-0.48 |
| kinetic matrix, smallest eigenvalue / largest diagonal | +5.3e-5 to +3.2e-3 (no ghost; the key does not enter it) | +2.9e-5 to +1.9e-3 |
| UV (k R_k 1e6, 1e7), alpha > 0: max Im omega / kV | <= 1.2e-9 (noise): hyperbolic | same |
| dust gradient energy along the stream, rest frame: 1 - beta^2 (2m^2 + m) | negative for beta > 0.152: every rho_hi cell; gyroscopically held, so roots stay real | beta > 0.132 |
| alpha > 0, rho_hi, c1 c^2 = s^2: N_tr | 2.24-70.3 (9.4: 45-70; 10.45: 9.5-25; 11.5: 2.2-5.4) | 2.11-35.3 |
| alpha > 0, rho_hi, c1 = 2: N_tr | 6e-7 (9.4 cells); 0.25-0.37 (10.45, 11.5) | 4e-7 (9.4, 10.45); 0.10-0.27 (11.5) |
| **alpha > 0 graded (the smaller c1)** | **max 0.37: NO VERDICT** | **max 0.27: NO VERDICT** |
| alpha > 0, rho_lo (either c1) / key off, rho_lo | 0.006-0.042 / 0.009-0.041 | 0.010-0.037 / 0.011-0.037 |
| alpha > 0, k along the stream only (A2, POST HOC) | 1e-11 (numerical zero), both densities | same |
| where the maxima sit | oblique: 63-114 degrees; k R_k 6-133 at c1 c^2 = s^2, 1-3 at c1 = 2 | same |
| alpha < 0, rho_hi | gradient in 12 / 12 (N_tr 3e5-2e7) | 12 / 12 (4e5-2e7); also 2 / 12 at rho_lo |
| drag: (change in the frame's P over one transit) / P_law, rho_hi / rho_lo | 2.5-142 / 2.1e-5 to 5.7e-4 | 1.9-109 / 3.4e-5 to 9.4e-4 |
| same, as drag time over transit time | 0.007-0.40 / 1.7e3-4.8e4 | 0.009-0.52 / 1.1e3-3.0e4 |

A1 rebuilt 36 graded rows at 50 digits. They agree with the frozen scan to four digits, and none of the 28 neighbouring
points per row is higher. So the growth rates are roots of the model, not rounding.

Against SKV1's 13-74 e-folds per transit:
- with a slow spin-1 frame (c1 c^2 = s^2), this key's two-stream reaches the same range in the low-mass cells (45-70);
- with a light-speed spin-1 frame (c1 = 2) it stays below 0.4.

The mechanism is the same second derivative of the dust's Lagrangian that gives the drag. It makes the frame's potential
in its tilt along the stream unstable, in proportion to rho_d. At c1 = 2 only the part of that tilt along k remains, and
it is unstable only at k R_k of a few or less. That is the edge of the WKB range, so the true largest growth may lie at
scales of R_k or larger, which this lane does not resolve.

## 5. The disformal form and the settled state

- **Disformal** (sympy D_form, D_zero_point, D_stiffness): (1 - Q^2 Lambda)^2 = (1 - (1+h)^2 (1 - eps))^2 with
  eps = B (gamma^2 - 1)/(1 - B).
  - The zero point moves to h_eq = (1 - eps)^-1/2 - 1. The stiffness there is (1 - eps) times FRW's, and there is no
    zero point at all for eps >= 1.
  - Tuned to switch at the softest galaxy, B/(1 - B) = 3.38e6 / 3.07e6.
  - On the web this gives eps = 0.056-0.090 / 0.058-0.113 and h_eq = 0.029-0.048 / 0.030-0.062. The cold offset h_c is
    5.1e-13 (z 0) to 3.3e-11 (z 3) at 198 per Mpc. Z = h_eq / h_c = 8.9e8 to 9.1e10 (canonical) and 9.3e8 to 1.2e11
    (alt).
  - The soft band is 163.1445-163.1466 km/s (canonical) and 170.9944-170.9957 (alt), a ratio of 1.000013 / 1.000007,
    against 3.55 needed.
- **S1** (sympy): u = n gives gamma_rel = 1, so f = f(0). A cold part settled in a standing frame has the web's stiffness.
  SLP1's T1 is the same lemma, graded there as STANDING DUST FAILS W1 (mu_hi over the KiDS line 8.9e6 / 1.2e7).

## 6. SLP1, the parallel lane on the same key

`closure_2026_11_29/SLP1_slip_keyed_dust_stiffness/` (criteria committed f62d6f0a6e) was read only. Its words below are
from its own `slp1_numbers.out`.
- **What SLP1 did.** It keys mu_K^2 -> f(gamma_rel) on AEK1's two frames with 12 frozen key shapes and grades a 1+1
  Hessian of (delta tau, w): one dimension along the flow, gravity and expansion dropped, at AEK1's background cold
  density.
- **Its words.** T1 STANDING DUST FAILS W1. In T2, 8 of 12 keys have N = 0; K1(n = 8) and the three K2 keys fail with N
  up to 4e4-3e5. Lane: CLOSED AT REST, TRANSIT WINDOW (CANDIDATE) on both footings. The coordinating session reports a
  POST HOC SLP1 rerun at 0.345 / 0.215 rho_law in progress; it was not read here.
- **Overlap.**
  - S1 here is SLP1's T1.
  - Along the stream NEON04 finds N = 1e-11 at both densities (A2), so the two lanes agree on the 1+1 sector.
  - At the background density NEON04's oblique growth, 0.006-0.042, equals its key-off control. That is a gravitational
    mode SLP1 drops by construction, and it is below every line.
  - NEON04's power law (m 4.4 / 5.1) is in steepness between SLP1's passing K1(n = 4) and failing K1(n = 8). The shapes
    differ, so no key-for-key comparison is made.
  - The two drag ratios use different normalisations and are not compared.
- **What NEON04 adds beyond 1+1.**
  - Part A: the key on the web and at the forest against galaxies, with AEK1's web behaviour derived (D1).
  - Oblique k, with the frame's full tilt (spin-0 and spin-1), gravity and gamma_L.
  - The keep-out density, where the frame-tilt instability (2.1-70 or 0.10-0.37 e-folds per transit, depending on c1)
    and a drag of 1.9-142 law polarizations per transit appear.
  - The sign alpha < 0 (ill-posed).
  - The disformal form.
- **What follows.** SLP1's TRANSIT WINDOW (CANDIDATE) holds at the background density. It does not carry to the density
  a keep-out has to tolerate unless c1 is about 2. Even then the stream is not maintained against the drag.

## 7. Not computed; limits

- **Spherical infall was not evolved.** Whether infalling dust ever reaches the keep-out density, and whether the dragged
  frame stays standing, are not computed. The health check is local (WKB, k R_k >= 1) around a frozen background that
  the drag says does not persist at rho_hi. The c1 = 2 maxima sit at the low-k edge.
- **Newtonian reduction only.** The relativistic aether equations, the gravitomagnetic part and the v.grad v term of
  a[u] are not solved. Baryons are static. gamma_L enters as AEK1 maps it.
- **The web.**
  - Linear theory, isotropic Gaussian speeds, median as the graded statistic.
  - The cap R_v <= 1 gives a lower bound on the web's speed, and the frozen word rests on it.
  - Nonlinear web structures (filaments, groups) are not treated.
  - H5-H7 were not re-graded. The switch is at its stiff end on the web by construction, so they are untouched only if
    the cap is right.
- **The early value** is a radiation-era bound in Newtonian gauge, not a run through z_eq.
- **c1 is not set by AEK1.** The health word depends on it (2.1-70 against 0.10-0.37). c1 = 2 is the value that puts
  the spin-1 mode at c. Its PPN and Cherenkov status was not read from the papers and is PROVISIONAL.
- **The switch's own shape** (where it sits, how it saturates, base mu_K) is not chosen. The lane grades the minimal
  power law between the web's and the softest galaxy's key values.
- **New numbers.** At least alpha, a switch speed between about 50 and 163 km/s, and m >= 4.4 / 5.1. A Lean
  certificate was not made. Clusters were not done.

## 8. Files and compute

- Criteria and amendments: `CRITERIA.md`, `CRITERIA_SHA256.txt`, `AMENDMENTS.md` (A0; A1-A3 POST HOC).
- Derivation: `neon04_derive.py` (`.out`, `.json`; sympy: KA1-KA3, D1, principal symbol, S1, disformal).
- Numbers: `neon04_numbers.py` (`.out`, `.json`; parts A, B, D, KA4-KA7). Twins: `neon04_numbers_MT1a.*`,
  `neon04_numbers_MT1b.*`, `neon04_numbers_MT2.*`.
- POST HOC checks: `neon04_A1_precision.py` (`neon04_A1.out`, `.json`) and `neon04_A2_parallel.py` (`neon04_A2.out`,
  `.json`).
- Logs: `run_commands.txt`, `time_derive.txt`, `time_numbers.txt`, `time_A1.txt`, `time_A2.txt`.
- Inputs, read only: MDF1 `mdf1_numbers.json`, OUT1 `out1_numbers.json`, AEK1 `aek1_numbers.json`, QX15 `qx15.json`,
  and SLP1's criteria and output, for section 6.
- Compute: about 9 minutes of CPU in all (main run 145 s, each twin up to about the same, A1 17 s, A2 12 s), one
  process at a time, nice 19, under 0.3 GB. Nothing downloaded. Nothing committed.

Adopts nothing. kappa = 1/2 and the share 5.41 are FITTED. Rule 5 and rule 6 are rules, not solutions of the action.
Not theory closed.
