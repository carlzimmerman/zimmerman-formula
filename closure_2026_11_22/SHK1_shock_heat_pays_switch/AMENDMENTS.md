# SHK1 AMENDMENTS (FROZEN_CRITERIA.md is never edited; sha256 in FROZEN_SHA256.txt)

## A1 (2026-11-22 ~19:20Z; before any number of Parts B or C; implementation of the candidate screen)

The criteria allow skipping zones with dM e < 0.5 c_lin (the linear cost) "for speed". The code skips zones with
dM e < c_lin instead. This changes no switching decision: w(s) = -s - ln(1 - s) is convex, so for every quadrature point
w(s + d) - w(s) >= w'(s) d, and the exact discrete cost (same Gauss-Legendre nodes and tail series, positive weights) is
>= the linear cost. A zone that fails the linear test therefore fails the exact test. The only exception is where s is
clipped at 0.999999 (w is then flat); the clip fraction is reported and a cell with clip > 1 % is NOT EVALUABLE anyway.
After each switch inside one check the screen is recomputed for the remaining candidates.

## A2 (2026-11-22 ~19:25Z; written AFTER the first KA-S run, a known-answer number; before any graded number)

**As frozen, KA-S FAILS**: max |r/r0 - 1| = 5.2e-2 over 20 dynamical times (`run_fluid_ka.txt`, first run; that
output was overwritten by the rerun below, its numbers are copied here). The cause is the time step, not the held
fluid: VSH1's pick_dt limits dt by the NET acceleration, which is zero in equilibrium, so dt grows to dt_max = 0.5 while
the innermost held node (s = 0.974) has a push stiffness omega ~ 18 (omega dt ~ 9, beyond leapfrog's limit 2).
Checked before amending (scratch, not kept): the same KA-S with dt_max 0.05 or 0.01 holds to 5e-12.

Change: pick_dt also takes (i) 0.05 sqrt(r/|g_grav|) with the gravity magnitude (not the net force), STP1 A2's
"step from the gravity scale", and (ii) 0.2/omega_push, omega_push^2 = max over held nodes of push x 2/(r (1 - s_a)).
Nothing else changes. Under A2, KA-S PASSES (max |r/r0 - 1| = 4.7e-12; the node equilibrium equals the law for
baryons plus the non-held centre to 2.4e-6 dex). KA-N is unchanged (PASS, identical to VSH1's KA1).

**Reading.** As frozen, the lane word would be NOT EVALUABLE (KA-S fails). Every graded number below is computed under
A2, and RESULT.md states both.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.

## A3 (2026-11-22 ~19:25Z; POST HOC for KA-SUP: written after the frozen KA-SUP grid numbers; before any Part B or C number)

**As frozen, KA-SUP FAILS** (`shk1_dust_calib_grid_94.out`, `shk1_dust_calib_grid_1045.out`): D_2(p) on the frozen grid
is 0.347 / 0.288 / 0.033 / 0.002 / 0.002 / 0.002 at log M_b 9.4 and 0.675 / 0.559 / 0.004 / 0.004 / 0.004 / 0.004 at
10.45 (p = 1.5 ... 4.0). It never reaches CLA2's 0.844 / 0.967, so there is no bracketing pair. Two causes: between
p = 1.5 and 2.0 the 1D radial dust delivers LESS as p rises (energy drift 1-5 %, so this looks physical: radial orbits
keep their apocentres); at p >= 2.5 the copied STP1 dust code breaks (its dt floor 1e-7 is far above the innermost
shells' orbital times, the shells are thrown out and D collapses to the central charge alone). **So the lane word as
frozen is NOT EVALUABLE (KA-SUP and, before A2, KA-S).**

Also POST HOC, from a timing probe of the frozen fluid set-up (BASE, p 1.5, 10.45 canonical, 45 s cap, outputs in the
scratchpad, only steps and status read; then one look at the stalled state to find the cause): the frozen log-spaced zones
(innermost zone masses ~1e-3) pile up as a cold sheet (dr ~ 4e-7) on an over-heated central zone (Noh wall heating),
and dt falls to ~4e-6: about 7e7 steps per run, beyond the budget.

Changes, used for every Part B / C number below (each reading states which supply it uses):
1. **Zones:** 400 equal-mass zones (Q edges linspace(0, 1.25 X_s, 401)); zone 0's lower half is the central point Qc
   as before. A timing probe with this grid ran the same BASE cell to t0 in 2.6 s. KA-RES (N 200 vs 400) still applies.
2. **Supply S1 (uncalibrated, primary under A3):** p = 1.5, STP1's 1D smooth-infall supply, unchanged. Its dust run
   delivers D_2 0.347 (9.4) and 0.675 (10.45) canonical, i.e. CLA2's smooth control S, not CLA2's 3D supply. Words on
   S1 are conditional on a short supply and are not the frozen question's answer.
3. **Supply S2 (calibrated, second reading):** p = 1.5 and the turnaround radius scaled by lambda (x_ta -> lambda x_ta,
   so t0 -> lambda^1.5 t0; the charge X_s = 59.5 M_b inside the turnaround shell is kept, R_k and the demand are
   RRG1's). lambda per mass from a dust grid lambda in {1.0, 0.8, 0.65, 0.5, 0.4} (canonical, equal-mass dust shells as
   in 1., dt floor 1e-10), linear interpolation of D_2 to CLA2's canonical D_2 on the first bracketing pair in
   decreasing lambda; KA-SUP(S2) is then the frozen 10 % test on all eight D values (2 of 8 calibrated). If it fails,
   S2's words are reported as NOT EVALUABLE. S2 shortens the time since turnaround and densifies the sphere; it is a
   calibration device, not a derived history.
4. k_th is fixed per supply from that supply's BASE run by the frozen rule.

Every frozen rule for Parts B and C (words, lines, MUTATE) is applied unchanged to both supplies.

## A4 (2026-11-22 ~19:30Z; written after the S1 BASE runs' energy-drift numbers (a known-answer quantity), before any Part B or C number was read)

The S1 BASE runs (no switch) drift by 2.9-3.3 % of E_scale with VSH1's step rule, above KA-E (ii)'s 2 % line, which
MAIN must meet. A convergence check on one cell (BASE 10.45 canonical; scratchpad) shows first-order integration error:
drift 0.0333 / 0.0072 / 0.0012 with every dt limit scaled by 1.0 / 0.3 / 0.1. Change: every physical dt limit (CFL,
r/|v|, r/|a|, gravity scale, push stiffness) is multiplied by DTFAC = 0.25 for every A3 fluid run (dt_max 0.5 and the
1.2 growth cap unchanged). The S1 BASE runs are re-run with it. Nothing else changes; KA-N and KA-S are re-run with
DTFAC 1 as before (their lines already pass).

## A5 (2026-11-22 ~19:35Z; POST HOC: written after the S1 Part B / C numbers were read; diagnostics only, no word changes)

Read in the S1 MAIN runs: the held zones form a CHECKERBOARD (every other Lagrangian zone held, `shk1_diag_S1.out` and
the H pattern 1010...): a zone that switches gives up its heat, is crushed by its hot neighbours and shock-reheated
(median e 0.001 right after the switch, 0.55-0.85 at t0), while the neighbours expand and cool below their own switch
cost (heat / exact cost now 0.38-0.39, at most 0.83-0.87). So f_held ~ 0.5 is an odd-even grid pattern of the
per-element rule plus pressure contact, and the frozen HEAT SHORT / SETTLES OFF THE LAYOUT split (f_held 0.489-0.513
against the 0.5 line) carries no physical weight. To test that reading as hard as the result (reported, never graded):
1. MAIN on S1 at N_z 200 and 800 (canonical, both masses): does the checkerboard and f_held ~ 0.5 persist?
2. Arm **pp**: as MAIN, but zone i may switch when the heat of zones i-1, i, i+1 together covers its exact cost, and the
   work is drawn from those three zones in proportion to their heat (a one-zone conduction length; total energy still
   conserved exactly at each event). If the checkerboard is a grid artifact, pp should switch most of the charge; the
   layout and T2 with heat then show what the residual heat does to a mostly-held halo.

## A6 (2026-11-22 ~19:50Z; POST HOC process note for the reported-only S2 supply)

The S2 DG diagnostic (residual heat deleted at each switch) stalls: the cold held charge falls until s reaches the clip
(dg canonical 9.4: clip fraction 1.7 %, dt 8.6e-6, t = 52.8 of t0 = 152 after 610 s). Since S2's words are NOT
EVALUABLE (KA-SUP(S2) fails, A3) and DG is ungraded, every S2 fluid run is stopped by SIGTERM after 180 s (it then saves
its state; status "checkpointed (SIGTERM)") instead of the frozen 100-min cap. Stopped runs are listed as stopped and
read as NOT EVALUABLE. S1 is not affected (every S1 run finished, the longest in 28 s).

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
