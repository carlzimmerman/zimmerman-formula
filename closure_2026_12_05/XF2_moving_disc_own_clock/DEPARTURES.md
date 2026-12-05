# XF2 departures (append-only; each entry committed alone, before it is used)

POST HOC, information only; adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.

## D1 (2026-12-05, before any known-answer or grid run): core treatment, run length, graded time, near-vacuum cells, KA4, l = 1 line, readout split

Found in three development runs of the cell M1e+10_w250 (canonical, grid A; H, U and the no-wind hold; not graded,
moved to work/dev_runs_D1, git-ignored) and in static solves of three cells. No grid number existed when this was written.

1. **Disc core.** With a uniform face-0 flux f_in the disc's static phantom carried a spurious charge of -5e3 rho_h in
   the first radial cell (the isolated disc showed it too, so it is not the host field). Negative total charge is
   dynamically unstable in the A1 system as evolved (a frame displacement xi gives xi'' = -kq (q + s)(k^2/(k.J.k) - 1) k (k.xi),
   with k^2/(k.J.k) > 1, so q + s < 0 grows): the H run ran away at t = 26.7 from that cell, the mechanism of XF1's B3/B4
   hold runaway. Change: the disc's face-0 flux is its own Newtonian radial field at r_in per theta (one Poisson solve on
   the grid extended 80 cells inward), and the first cell's static phantom is set equal to the second cell's, the core
   taking the rest of the Gauss flux through face 0. For any such choice chi = phi_b + Phi_q still holds exactly, so the
   static state stays a fixed point of the kernel (residual 9e-13 measured). After the change the only negative-charge
   regions are the hosted state's own EFE cones (1 + s down to -23, r 12-40 R_A, downstream hemisphere), on both the disc
   and the point mass; they are reported, and their growth rate (kq |q + s| <= 5e-4 there) is too slow to matter in a run.
2. **Run length.** t_end = 10 r_max / w (was 5). The standing-clock front moves inward at about w/2 from r_s = 1.5 r_max,
   reaches the centre near 3 r_max and the swept shell leaves the readout spheres later; at 5 r_max the development run
   ended mid-transient (f at 1 R_A fell from 0.87 to 0.02 in the last 10 % of the run).
3. **Graded time t_g = t_end for every cell.** When the wind reaches the readouts is set by r_s, a choice of the start,
   not by the group, so grading at t_cross would grade the start. f at t_cross and t_strip are reported beside t_cross as
   information.
4. **Near-vacuum cells.** Downstream of the standing region the wind leaves a rarefied gap (q to 1e-4 rho_h). In cells
   with q < 1e-6 rho_h the frame speed is clipped to 5 w (the only clip), counted per run; C3 flags cells with
   q <= 1e-6 rho_h or |w| >= 5 w (was q <= 1e-8).
5. **KA4.** The planted hedgehog's charge starts leaving through r_out at t = 0, so its centroid is not a clean speed. KA4
   uses a planted tracer ring (centre R = z = 10 R_A, width 1.5 R_A) with every force off: its centroid must move at w to
   2 % over t in [0, 15]. The planted hedgehog with every force off is run and its f(t) reported (information).
6. **C1's l = 1 line** applies to the drift from the start's own value: the hosted static phantom carries an EFE dipole
   (l = 1 ratio 0.276 at M1e+10_w250), so the line is |l1(t) - l1(0)| <= 1e-2.
7. **Readout split (reported, not graded).** Beside the graded total f: f_s, the phantom tracer plus the core, and
   f_q = f - f_s, the compression of the host background charge (the standing region's background is swept into a
   shell by the front and passes through the spheres).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (2026-12-05, before the known-answer script ran): KA3 (b) and (c) made exact

1. **KA3 (b).** Q_enc(r >= 30 R_A) mixes the inner region, where the body's field exceeds the host's and the nonlinear
   and linear phantoms must differ, with the far field. The known answer is put where it is a known answer: the charge
   in the shell 60-120 R_A of the hosted point mass on a grid with r_out = 300 R_A (g_N/g_ext <= 0.006 there), nonlinear
   static solve against XF1's linear FVForces.static_start on the same grid, line 3 %.
2. **KA3 (c).** The 5 % line applies to the rotation speed: V_static / V_law = sqrt(g_static / g_law) in the plane at
   5 R_d, isolated disc.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (2026-12-05, after the first known-answer run, before any grid run): KA3 (b) replaced; the failed version reported

The first run of xf2_ka.py (kept as work/xf2_ka_first_run_D3.out) gave KA1, KA3 (a), KA3 (c) and KA4 PASS and
**KA3 (b) FAIL**: the static charge of the hosted point mass in the shell 60-120 R_A was -0.0677 (nonlinear) against
-0.1592 (XF1's linear start), canonical, ratio 0.425; alt -0.0748 / -0.1777, ratio 0.421. The quantity was badly chosen:
the far field of a linear (anisotropic Coulomb) response is homogeneous of degree -1, so the flux of its gradient through
every sphere is the same and its shell charge vanishes at leading order. What D2's test compared is the subleading
remainder (the dipole of the nonlinear core, whose EFE response is not symmetric up / down, and the r_out boundary),
0.3-0.7 % of the static charge inside 30 R_A. It does not test the kernel's far field.

Replacement (same grid, r_out 300 R_A): the radial gradient of the static total potential (nonlinear phi1 against
XF1's linear phi_t, both the potential of all gravitating charge) on the cell ring nearest r = 90 R_A. Lines: the
area-weighted mean of |g_nl / g_lin - 1| <= 3 %, and the largest over angles <= 10 % (the nonlinear core reaches
r_nl = sqrt(G M_b / g_ext), 6.5 R_A at M1e+10_w250, so a core dipole can move the field by about r_nl / r = 7 % on the
axis). The failed version stays in the record as the first result of KA3 (b).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D4 (2026-12-05, after the second known-answer run, before any grid run): KA3 (b) replaced again; the D3 version FAILED

The D3 version (kept as work/xf2_ka_second_run_D4.out) FAILED: at r = 88 R_A the nonlinear / linear radial gradient was
1.0961 on the upstream axis, 1.0007 at the equator and 0.8547 on the downstream axis (canonical; alt 1.0982 / 1.0005 /
0.8523): mean |dev| 0.060, max 0.145, against 3 % and 10 %. The symmetric part agrees to 0.07 %; the disagreement is
antisymmetric up / down, i.e. a dipole. The nonlinear hosted core is not symmetric about the equator (|A_h + g| differs
upstream and downstream), so its far field carries a dipole that the linear response of a point source does not have;
D3's 7 % bound on it was an underestimate. That is a property of the nonlinear state, so the D3 test did not isolate the
kernel either.

Replacement, which tests only the kernel's linear limit:
(i) the Jacobian of the nonlinear flux at grad u = 0 equals XF1's FVPoisson D operator (D = diag(1/(1+x_e), 1/(1+x_e),
    1/(1+x_e)^2)) on the cell's grid to 1e-9 relative (max |difference| / max |entry|);
(ii) a weak point mass (f_in x 1e-6, so g_N / g_ext <= 2e-3 at r_in): the nonlinear static total-potential gradient
    equals XF1's linear phi_t gradient at every cell of the readout rings 1, 3, 10, 30 R_A to 1 % (max over angles);
(iii) reported, not a line: the full-mass D3 comparison with A_h reversed, to show the up / down ratios swap (the dipole
    follows the host field).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D5 (2026-12-05, before any of the affected runs started): three run groups trimmed to fit the budget

Measured cost: a grid-A H or U run takes 8-10 min (not the 4 min of the development runs at half the length), so the 138
runs would end about an hour past the lane's wall budget. Trimmed, none of them used by a word:
1. U start on grid B (22 runs): the attractor test is frozen on grid A; no word reads U on grid B.
2. The point-mass comparison: one run per mass (the criteria's "one point-mass run per mass"), canonical footing only
   (5 runs instead of 10).
3. HM (information): canonical footing only (2 runs instead of 4).
Every graded run (H on both grids, U on grid A, the C1, C2, T2 and T3 runs) stays. The launcher is restarted on the
trimmed list; runs already finished or running are not restarted.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D6 (2026-12-05, before the affected runs): force cadence by a lag-growth rule; grid cut to the 7 cells nearest gpar 0.25

1. **Force cadence.** The at-rest run of M2e+11_w430 (canonical, XF1's cadence: forces every 10 steps) ran away at
   t = 102 at r_in next to the axis (net force 5e3 w^2/R_A, speed 40 w); the alt twin stalled the same way. A restoring
   force applied with a lag tau grows an oscillation of frequency omega at rate omega^2 tau / 2, and omega^2 ~ kq q_total
   reaches 24 w^2/R_A^2 in the densest phantom cells. Rule (computed per run before it starts, from the start's own
   charge: the static phantom for H, HM and C1; the background for U): Gamma10 = 0.5 max(kq q_total) (10 dt_cap) t_end;
   XF1's every-10-steps cadence is kept iff Gamma10 <= 10, otherwise the forces are recomputed at both RK stages (no
   lag). The finished at-rest runs with Gamma10 2.1-9.5 drifted by 3e-8 to 2.2e-3 (C1 line 0.02), which sets the
   threshold. Superseded runs (M2e+11_w430 at rest, canonical and alt; M1e+09_w90 canonical H grid A, Gamma10 26.6,
   stopped mid-run) are moved to work/dev_runs_D1 and rerun under the rule. Gamma10 and the cadence are printed per run.
2. **Grid cut (criteria section 11 rule).** With the slower cadence the full grid does not fit. Kept, nearest gpar 0.25
   in |log10(gpar / 0.25)|: M1e+10_w250 (0.273), M1e+09_w150 (0.159), M1e+11_w430 (0.439), M1e+09_w90 (0.441),
   M1e+08_w90 (0.093), M1e+10_w430 (0.092), M2e+11_w430 (0.702), both footings. Cut: M1e+10_w150 (0.757),
   M1e+09_w250 (0.057), M1e+11_w250 (1.298), M1e+08_w150 (0.033). Consequences, stated now: no cell with gpar >= 1
   remains (HE2 cannot be marked; the gpar range graded is 0.09-0.70), and the movers' range above 0.70 (to 1.85) is not
   computed. Two finished grid-A runs of M1e+08_w150 (canonical H, U) are not graded.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D7 (2026-12-05, before the affected runs): every phantom-carrying run without lag; grid cut to 5 cells; stall guard; comparisons trimmed

1. **Cadence.** The grid-A H run of M1e+09_w150 (canonical; Gamma10 2.25, so XF1's cadence under D6) ran away at
   t = 108.6 when the standing-clock front reached the centre (first-cell charge -3e18 rho_h at the upstream axis, net
   force 1.3e3 w^2/R_A, speed 8e16 w). The same run without lag (forces at both RK stages) passed t = 110 with maximum
   speed 1.01 w. The front compresses the charge, so the static-state Gamma underestimates the lag growth during the
   run. Rule now: every run carrying a phantom (H, HM, T2, T3, the point-mass runs) recomputes the forces at both RK
   stages; U runs keep XF1's cadence (their charge stays near the background). The finished C1 at-rest runs at XF1's
   cadence (eight, all within 2.2e-3 of 1) are kept: lag only adds growth, so they are the harsher hold. Superseded:
   M1e+08_w90 canonical H A, M1e+10_w250 canonical H A (partial), the two debug runs; moved to work/dev_runs_D1.
2. **Grid cut (section 11 rule, again).** At the lag-free cost (about 20 min per grid-A H run) seven cells do not fit.
   Kept, the five nearest gpar 0.25: M1e+10_w250 (0.273), M1e+09_w150 (0.159), M1e+11_w430 (0.439), M1e+09_w90
   (0.441), M1e+08_w90 (0.093). Cut in addition to D6: M1e+10_w430 (0.092) and M2e+11_w430 (0.702). Graded gpar range:
   0.09-0.44; above 0.44 nothing is computed.
3. **Stall guard.** A run whose time step falls below 1e-6 R_A/w stops and is recorded as stalled; its cell's word is
   NOT DECIDED (ARTEFACT: C3 runaway).
4. **Comparisons trimmed.** Point-mass comparison at M_b 1e10 and 1e11 only (canonical); HM at M1e+10_w250 only
   (canonical). T2 and T3 unchanged.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D8 (2026-12-05, before grading): a run that ends non-finite counts as a runaway

The grid-A H run of M1e+09_w90 (canonical, lag-free) went non-finite at t = 143 (step 46726; time step 3e-3 until then,
no stall first). D7's stall guard catches a collapsing time step, not a sudden NaN. Rule: a run that ends with
error.json (non-finite) is a runaway; its cell's word is NOT DECIDED (ARTEFACT: C3 runaway), and its time series up to
the last checkpoint is reported as information only. The resumed copy of that run (the launcher restarts unfinished
runs from their checkpoint) is allowed to finish or fail once; it is not rerun again.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Compute note C-N1 (2026-12-05; changes no frozen line): pause for the disk floor, and the new floor

The coordinating session set a free-disk floor of 170 GB (decimal) and a work/ limit of 5 GB. Free disk fell from
195.9 GB to 165.4 GB in about 30 minutes while XF2's work/ held 108 MB and its four processes about 650 MB RSS. XF2
paused every run near 15:10 UTC (SIGTERM, all checkpointed; launcher stopped) and reported it. While paused, free disk
held at 165.4 and then 164.1 GB. The coordinator found that the drop is a macOS update snapshot, not a lane. New rule
for XF2 from 15:20 UTC: floor 157 GB free (decimal); work/ under 1 GB; free disk checked before each batch of runs
(the launcher checks before every start), and the lane pauses and reports if it is under 157 GB. The paused runs
resume from their checkpoints unchanged.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D9 (2026-12-05, before the affected runs started): point-mass comparison and HM dropped

The machine's load (about 17 on 16 cores, other lanes) slows every run; the lane is past its wall budget. The point-mass
comparison (2 runs) and HM (1 run), both information only, are dropped. HE3 cannot be marked. Every graded run, the C1,
C2, T2 and T3 runs stay.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
