# XF2 frozen criteria: does a SPARC-mass disc that arrives with its own standing clock keep its boost?

2026-12-05. **POST HOC, information only: this lane changes no row word and no gate word, adopts nothing, and the
frame convention stays PROPOSED.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Cold dark energy is a gravitating field component, never a particle. Frozen before any script, run or number of this
lane exists. Every later change goes in DEPARTURES.md, each entry committed alone before it is used.

## 0. The question

FCG2 (REVIEW.md, claim E) found that the record has computed the loss of a moving body's boost only for a point mass at
linear order and for XF1's low-gpar bodies (gpar <= 0.009), while the SPARC group members that FCG1's L-ACT reading moves
have gpar 0.02 to 1.85 (median 0.25) and 71 % of their moved points lie within 10 R_A. XF2 computes, with the record's
adopted action (v3s; the A1 system of XF1 Stage A, `closure_2026_11_08/XF1_moving_host_field/xf1_stageA.out`), whether a
disc of SPARC mass that arrives with its own standing khronon clock, moving at w through its host's clock, keeps its
phantom at the radii where its rotation curve is measured.

## 1. Equations and code (a COPY of XF1's code in this folder; originals untouched)

- The A1 system as XF1 evolved it: d_t q + div(q w) = 0; Dw/Dt = -grad phi + grad chi - gamma_L grad F'(q) in XF1's
  conservative HLL form (xf1_hydro.py), with XF1's split of the charge into the hydro background q (starts at rho_h) and
  the signed advected tracer s (the phantom); the forces see dq = q - rho_h + s. lap phi = K(rho_b + dq).
- **Nonlinear kernel throughout, computed directly (no table, no linear response, no extrapolation):**
  chi solves div[F(A_h + grad chi) - F(A_h)] = K dq with F(G) = G / (1 + |G| / a0) and A_h = x_e a0 z^ (the host's
  standing khronon, A1d), on XF1's finite-volume (ln r, theta) grid with XF1's face-gradient stencils, by Newton /
  chord iterations with sparse LU (the Jacobian refactorised when the chord contraction is poor). Residual line 1e-8
  relative per force update; a failed solve is logged and counted (section 5, C4).
- **Static start (the "boost" being tested):** the nonlinear static state of the body at rest in the host: phi1 solves
  div[grad phi1 - (F(A_h + grad phi1) - F(A_h))] = K rho_b; the phantom is dq_static = div[F(A_h + grad phi1) - F(A_h)]/K.
  It is by construction a discrete fixed point of the force kernel (chi = phi_b + Phi_q).
- Any change to XF1's arithmetic is listed as a diff file against XF1's xf1_hydro.py / xf1_field.py, as XF1 did against MS3.
- Host field aligned with w (XF1's primary), A_h along +z (the upstream direction). The perpendicular case is not
  axisymmetric: NOT RUN (declared).

## 2. Cells (frozen grid)

- Host ambient: XF1's group cell B3 (median over the 20 Lovisari groups of the law field and its dynamical density at
  300 kpc, `xf1_cells.json`): canonical a0 9.3603e-11 m/s^2, x_e 0.19298, rho_h 5.9914e-5 Msun/pc^3, L* 21.68 pc;
  alt a0 1.1312e-10, x_e 0.17415, rho_h 6.5414e-5, L* 22.85 pc. Footings never pooled.
- M_b in {1e8, 1e9, 1e10, 1e11, 2e11} Msun; w in {90, 150, 250, 430} km/s. **gpar = G M_b / (R_d w^2)** (XF1's
  G M / (a V^2) with a = the body's scale length; FCG2's R_A / (2 R_d)), printed per cell. A cell is in the grid iff
  0.02 <= gpar <= 2.
- Scale length R_d(M_b): ordinary least squares of log10 Rdisk on log10 M_b over every galaxy of
  `real_research/data/SPARC_Lelli2016c.mrt` with Rdisk > 0 and M_b = (0.5 L36 + 1.33 MHI) 1e9 Msun (PD1 / FCG2's M_b);
  the fit and R_d per mass are printed.
- Body: one exponential disc of total mass M_b, rho_b proportional to exp(-R/R_d) sech^2(z/z0), z0 = 0.15 R_d, disc axis
  along w (face-on motion; edge-on motion is not axisymmetric: NOT RUN). Stars and gas share R_d (the gas's larger
  extent is ignored, which makes the body more compact than SPARC's and is the generous direction for retention).
  Comparison: one point-mass run per mass (all of M_b inside r_in), at that mass's cell nearest gpar 0.25, hedgehog
  start, grid A, both footings.
- Code units L0 = R_A = 2 G M_b / w^2, velocity w, density rho_h. Readout radii r = 1, 3, 10, 30 R_A and r = 5 R_d (the
  galaxy's last measured radius). r_max = max(30 R_A, 5 R_d); domain r_in = r_max / 200, r_out = 3 r_max; t_end = 5 r_max / w.
- Grids: A = dln 0.05, NT 80 (XF1 coarse); B = dln 0.075, NT 54. Forces updated every 10 steps (XF1).
- Starts, every cell, both footings, both grids:
  - **H (hedgehog, standing clock), graded:** the static phantom in place on the whole domain, the frame AT REST relative
    to the body for r < r_s = 1.5 r_max, the host wind (q = rho_h, w = -w z^) beyond; upstream boundary = wind (XF1).
  - **U (uniform), the attractor test:** XF1's uniform start (wind everywhere, no phantom).
  - HM (XF1's moving-clock hedgehog: phantom in place, frame at wind speed everywhere): information only, grid A, at the
    cell nearest gpar 0.25 of M_b 1e10 and 1e11, both footings.
- Core: the charge inside r_in. Its static value is held, and the net charge flux through the inner face is added to it
  (bookkeeping exact); it enters the forces as a monopole flux on the inner face. Readouts use it ("core kept"); the
  "core removed" bracket (the static core subtracted) is reported beside every number.

## 3. Readouts per cell and run

- Retained fraction on spheres (Gauss: the sphere-averaged radial force of the charge over Newton is G Q_enc / r^2
  exactly): f(r, t) = Q_enc(r, t) / Q_enc,static(r), Q_enc = the charge dq inside r incl. the core; time series at about
  400 times. In-plane (theta = pi/2) radial force of the charge over the static one at the readouts, at the snapshots:
  information.
- Graded time t_g = min(t_end, t_cross), t_cross = 500 kpc / w (the group crossing time) in code units 500 kpc / R_A.
  Stripping time t_strip = first time f(5 R_d) < 0.5 (or "none"), printed against t_cross.
- Graded value f* = f_H(t_g) - f_twin(t_g) (the unforced twin, C2, subtracted).
- Steady: NOT STEADY iff t_g = t_end and |f(t_end) - f(0.8 t_end)| > 0.05.

## 4. Words (numeric lines frozen)

Per readout and per cell (the cell's word is its word at r = 5 R_d; the words at 1, 3, 10, 30 R_A are reported):
- **RETAINED** f* >= 0.80; **PARTIAL** 0.20 < f* < 0.80; **LOST** f* <= 0.20.
- **NOT DECIDED (CONVERGENCE)**: grid A and grid B give different words or |f*_A - f*_B| > 0.10.
- **NOT DECIDED (NOT STEADY)**: section 3's line on either grid.
- **NOT DECIDED (ARTEFACT)**: any control of section 5 fails for the cell.
- Attractor test, per cell: |f_H - f_U| <= 0.10 at t_g on grid A: ATTRACTOR (the end state is the action's, not a memory
  of the start); otherwise START-DEPENDENT. Reported beside the word; it does not change the word (the question is about
  a disc that arrives with its own clock).

## 5. Controls (required; a failed control makes the cell's word NOT DECIDED (ARTEFACT))

- C1 at rest: for each mass and footing, the H start with no wind (frame at rest everywhere, outer boundary at rest), the
  domain and t_end of that mass's cell nearest gpar 0.25, grid A: |f - 1| <= 0.02 at every readout for the whole run, and
  the l = 1 asymmetry |sum dq r cos(theta) dV| / sum |dq| r dV (inside r_max) <= 1e-2 at every snapshot. Applies to every
  cell of that mass and footing.
- C2 unforced twin: per cell and footing, grid A, U start, wind on, body gravity and every force off (XF1's --nograv):
  |f_twin| <= 0.05 at each readout at t_g; its value is subtracted (section 3).
- C3 floors and runaways: per run, the fraction of |charge| (|q - rho_h| + |s|) inside r_max in cells with q <= 1e-8 rho_h
  or |w| > 5 w (no speed is clipped; these are flagged) <= 1 % at every snapshot.
- C4 kernel: failed nonlinear solves <= 1 % of force updates in the run.
- Charge bookkeeping (domain + core + outflow through r_out against the start) reported per run.

## 6. Twins that must bite

- T1: the C1 at-rest runs read RETAINED at every readout. If not: every word is NOT DECIDED (ARTEFACT).
- T2: a planted XF1-regime disc (gpar 0.005: M_b 1e8 at the w that gives it), H start, grid A, both footings, reads LOST
  at 5 R_d. If not: every word is NOT DECIDED (ARTEFACT).
- T3: the Legendre force with the wrong sign (+grad chi -> -grad chi), H start, grid A, canonical, at the cells nearest
  gpar 0.25 of M_b 1e10 and 1e11: the word changes at some readout of at least one of them. If not: every word carries
  "(T3 did not bite: insensitive to the Legendre force)".

## 7. Known answers, before any grid number

- KA1: XF1's own code (copied, only its output folder changed) rerun on XF1's B1 DFX1 canonical (r0 V1 hedgehog coarse
  d10) and B2 Sextans canonical (r6 V1 hedgehog coarse d10): the final snapshot equals XF1's committed parts/<tag>/snap_04.npz
  to <= 1e-9 relative (q, u, v, s), so XF1's recorded eps (+3.505e-4, +1.512e-3) and swept fraction (0.9998, 0.9998) are
  reproduced; my Gauss swept fraction from those snapshots is >= 0.998.
- KA2: the C1 hold of section 5 on the cell nearest gpar 0.25 of M_b 1e10, both footings (line |f - 1| <= 0.02).
- KA3: (a) isolated (x_e = 0) Plummer sphere and point mass: the static solve's sphere-averaged radial force equals the
  law g = (g_N/2)(1 + sqrt(1 + 4 a0/g_N)) to 1 % at every readout, both footings; (b) with the group x_e, the nonlinear
  static phantom of a point mass at r >= 30 R_A (where g_N << g_ext) equals XF1's linear static phantom (FVForces.static_start)
  to 3 % in Q_enc; (c) the isolated disc: the in-plane rotation curve of the static solve at 5 R_d against the algebraic
  law on the in-plane g_N, line 5 % (the curl term); (d) reported: the hosted static boost g/g_N at 5 R_d per cell (the
  boost being tested) and the isolated one.
- KA4: all forces off, a planted hedgehog tracer is advected: its charge centroid moves at w to 2 % over the run.
A failed KA stops the lane before any grid number; it is then reported as such.

## 8. Information: the member offset with computed retained fractions

Using FCG2's `fcg2.json` cell definitions and FCG2's / PD1's grader (exec'd read-only; a known answer first: with f = 0
the L-ACT D of every one of the 180 cells per footing equals fcg2.json's to 1e-9), each L-ACT moved point gets
g_pred = g_N + f (g_law - g_N) in place of g_N, f = the H-start f* (grid A, core kept) interpolated linearly in
log10(r/R_A) between the readouts 1, 3, 10, 30 R_A (clamped outside) and linearly in log10 gpar between cells of the
footing (clamped at the ends). The predicted D per cell; separated from the measured D (+0.0034 +- 0.0182 /
+0.0039 +- 0.0186) iff |pred - meas| > 2 sd; counts over 180 per footing and the primary cell. Also with f from the
"core removed" bracket.

## 9. Clause (4) of FCG1's PROPOSED convention

On the cells with 0.1 <= gpar <= 1 (the movers' central range), both footings, word at 5 R_d: all RETAINED -> "produced
by the action in this regime"; all LOST -> "not produced"; any NOT DECIDED -> "not decided"; otherwise "partly produced"
(cells listed). XF1's dwarf and UDG rows are outside this regime (gpar <= 0.009) and are unchanged; said so.

## 10. Hand estimates (frozen; marked HIT / MISS)

- HE1: every disc cell with gpar < 0.5 reads LOST at 5 R_d (an exponential disc's central potential G M_b / R_d =
  gpar w^2 is shallower than the wind's w^2/2 there).
- HE2: cells with gpar >= 1 read PARTIAL at 5 R_d.
- HE3: the point mass keeps more than the disc at 1 and 3 R_A.
- HE4: the U start builds <= 0.05 of the static phantom at 5 R_d in every cell.
- HE5: with the computed fractions the predicted D at the primary cell stays separated from the measurement on both footings.

## 11. Budget and process

At most 4 processes, `caffeinate -i nice -n 17`, one thread each; `memory_pressure | tail -1` >= 20 % free and
`df -h .` >= 60 GB before each heavy stage; runs chunked, atomic (tmp + rename), resumable from checkpoints; snapshots
under work/ (git-ignored), kept under 10 GB. If the grid will not fit in about 8 h, it is cut in a departure committed
before the affected runs, keeping the cells nearest gpar 0.25.

Commit order: this file alone; then code and known answers; then grid outputs, controls and twins; then RESULT.md.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
