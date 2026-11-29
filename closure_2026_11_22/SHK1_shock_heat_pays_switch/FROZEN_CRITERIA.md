# SHK1 FROZEN CRITERIA: shock heat pays the switch (2026-11-22)

Scratch lane, untracked (commit freeze); nothing committed or pushed; nothing downloaded; no existing file edited (every
script is a modified copy in this folder). Frozen after INVENTORY.md and before any physics script or number of this
lane; hashed into FROZEN_SHA256.txt; never edited after; changes go in AMENDMENTS.md (POST HOC if after numbers). CPU
only, nice -n 19, at most 8 processes at once, < 3 GB per process. Cold dark energy is a gravitating field component,
never a particle; the "fluid" is the clock's conserved charge N given an internal-energy degree of freedom. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

**Disclosure (not blind).** Part A's numbers are known (VSH1 RESULT, AMENDMENT_A1, outputs read in full). Known before
freezing: CLA2's z 0 cell values (targets below), STP1's dust-arm D_k (0.27-0.73, the 1D smooth supply at its exponent
1.5), DSW1's psi_A numbers, ACT2's W_sw, RRG1's rows. No SHK1 number exists.

**Hand estimate (before any number).** Settled hot charge carries (gamma - 1) e ~ (2/5 to 1/2) v_c^2 by hydrostatic
balance, i.e. e ~ 0.6-0.75 v_c^2, not v_f^2 ln(R_ta/R_k): the brief's 2 v_f^2 is the infall kinetic energy at the
shock, most of which goes into the binding, not into heat kept at R_k. DSW1's psi_A ~ v_f^2 ln(R_k/r), so the heat
pays only outside r_x ~ 0.5 R_k; with the held field's tail the cost is >= ~1 v_f^2 everywhere, so short. Inside-out
switching costs ~ G Q_held(<r)/r, borderline against the heat. If a residual (gamma - 1) e ~ v_f^2/2 is left after the
switch, its pressure alone holds an isothermal halo in a flat potential, so with the push on top the held+hot charge is
doubly supported and should expand off the law: a size match with rule 4's sigma^2 is a warning, not a derivation.
Probabilities: Part A CONFIRMED 85 %. Part B (DSW1 psi_A) HEAT PAYS ONLY OUTSIDE r_x 55 %, HEAT SHORT 25 %, HEAT PAYS
15 %, IN PART 5 %; tail-inclusive HEAT SHORT 60 %. Residual matching v_f^2/2: no 75 %. Part C: SETTLES OFF THE LAYOUT
45 %, HEAT SHORT 25 %, NOT EVALUABLE 15 %, DOES NOT SETTLE 10 %, HEAT PAYS AND SETTLES ON THE LAW 5 %. M1 bites 95 %,
M2 bites 95 %, M3 bites 35 %. The rules below, not the estimate, set the words.

## Part A: VSH1 regraded independently (known answer)

- Copy `closure_2026_11_10/VSH1_viscous_shock_settling/vsh1.py` to `partA_vsh1_copy.py`. Changes only: outputs go to
  this folder as `partA_vsh1_<mode>.out/.json`; `grade` reads this folder's `partA_vsh1_ka.json`; every collapse run
  also saves its final state (r, v, e, dM, dm, MX, g, status, t) to `partA_states/<tag>_<footing>_<logMb>.npz`.
  Physics, constants, N 600, nu = nu_F, gamma 5/3 and A1's cap (6e7 steps or 4 h) unchanged. Modes run: ka, grade,
  mutate (scan not run).
- Independent regrader `partA_regrade.py` (new code, not vsh1.py's): from the npz states recomputes R_ta, hot zones
  ((gamma - 1) e >= 0.05 r |g|), R_sh, S inside r_e* and SETTLED exactly as VSH1 section 2 (status done AND
  R_sh >= r_e* AND S <= 0.10); grades KA1 (Noh), KA2, KA3' (A1), KA4 with VSH1's thresholds, and the MUTATE bites
  (M1, M2: no mass SETTLED; M3: 11.5 not SETTLED); label per footing per VSH1 section 5 under A1.
- **Part A words:** **CONFIRMED** if the independent regrade gives SETTLES BY SHOCK on both footings and R_sh, S, R_ta
  and z_pass of the six graded runs reproduce VSH1's recorded values to 1e-6 relative; **CONFIRMED, NUMBERS DIFFER**
  if the label holds but some number moves more (listed); **NOT CONFIRMED** if the label differs on a footing.
  Reported, not graded: VSH1's own physical-viscosity heat fraction, the regrade's independent hot-zone count inside
  r_e*.

## Model for Parts B and C (fixed)

Units G = a0 = M_b = 1 per footing (r_M = sqrt(G M_b / a0), v_f = (G M_b a0)^(1/4) = 1). Masses log M_b 9.4 and 10.45
(CLA2's cells). Per footing and mass, from `closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json`, z 0 rows:
x_ta, X_s, x_k and the demand X(x_k) for k = 2 and 3. One run per (footing, mass, arm); k enters only the grading.
Cells per footing: 2 masses x 2 k = 4. Dwarf cells: log M_b 9.4.

- Baryons: Plummer, b = 0.3 (STP1's). The law: s^2 + s y - y = 0, y = M_b(r)/r^2, Q_law(r) = r^2 s, g_law = y + s.
- Charge: N_z = 400 Lagrangian zones; edges Q_e = [0, geomspace(0.05, 1.25 X_s, 400)]. Node j = outer edge of zone j;
  node mass dm_j = (dM_j + dM_{j+1})/2 (dm of the last node = dM/2); the central half of zone 0 (Qc = dM_0/2) is a
  fixed Plummer-softened (b) point at r = 0 that never switches.
- Start (STP1's set-up with its exponent 1.5 replaced by p): node j on a Kepler cycloid of mass M_j = 1 + Q_e[j+1],
  turnaround time t_ta,j = t0 (M_j/M0)^p, M0 = 1 + X_s, t0 = pi sqrt(x_ta^3/(8 M0)), start t_s = 0.5 t_ta,0,
  e = 0 (cold). Run to t0 (z = 0).
- Gravity on node j (exactly conservative for ordered nodes): -(M_b(r_j) + Qc r_j^3/(r_j^2 + b^2)^(3/2) + C_j + dm_j/2)/r_j^2,
  C_j = sum_{l<j} dm_l.
- Fluid: VSH1's `hydro_step` copied with nu = 0 (von Neumann-Richtmyer shock capture only, CQ 2, CL 0.3), gamma 5/3,
  VSH1's pick_dt (CFL 0.3), dt_max 0.5. No cooling. Per-zone irreversible heat h_i (the q dV part) is tracked.
- Held phase (GLR1's held fluid, STP1's conservative node form): zone flag H_i in {0, 1}; held node mass
  dmh_j = (H_j dM_j + H_{j+1} dM_{j+1})/2; S_b = sum_{l<j} dmh_l, S_a = S_b + dmh_j; push on node j
  r_j^2 [w(S_a/r_j^2) - w(S_b/r_j^2)]/dm_j with w(s) = -s - ln(1 - s) (continuum: H x a0 s/(1 - s)); s clipped at
  0.999999 (clip counted). E_W = sum of Int r^2 w(S/r^2) dr between nodes (8-point Gauss-Legendre) plus the tail
  Int_{r_last}^inf r^2 w(S_tot/r^2) dr (series), as STP1. Held zones keep their internal energy, pressure and shock
  capture.
- Energy E = sum dm v^2/2 + PE + E_W + sum dM e, PE = sum dm_j [Phi_b(r_j) - Qc/sqrt(r_j^2 + b^2)] - sum dm_j (C_j + dm_j/2)/r_j.
- Entropy K_i = (gamma - 1) e_i rho_i^(-2/3).
- **Switch rule (MAIN).** Every 10 steps: a zone is KEYED (latched, irreversible) once K_i >= k_th. KEYED, unswitched
  zones are taken in order of increasing radius; for each the exact cost c_i = E_W(with H_i = 1) - E_W(now) at fixed
  positions; if dM_i e_i >= c_i the zone switches (H_i = 1, irreversible) and e_i -> e_i - c_i/dM_i. Zones with
  dM_i e_i < 0.5 c_lin,i (linear estimate) may be skipped for speed.
- **Threshold.** k_th(footing, mass) = 0.5 x the charge-weighted 2nd percentile of K over the zones inside R_sh(t0) of
  that cell's BASE run, R_sh = largest radius of a zone with (gamma - 1) e >= 0.05 r |g| (VSH1's hot rule). Fixed from
  BASE before any MAIN run; not tuned.
- **Supply prescription (KA-SUP), the one CALIBRATED number.** The dust code is a copy of STP1's `stp1_shells.py`
  (dust arm: N_sh 500, RC 0.05, Plummer 0.3, ETA 0.01) with the turnaround exponent 1.5 replaced by p. D_2(p) = mean
  over the last 10 % of t0 of (central + dust charge inside x_k)/X(x_k). Grid p in {1.5, 2.0, 2.5, 3.0, 3.5, 4.0} at
  both masses, canonical; p*(mass) = linear interpolation of D_2(p) to CLA2's canonical z 0 H median D_2 (0.8438 at 9.4,
  0.9672 at 10.45) on the first bracketing pair in increasing p. p* is used for both footings and every arm.

Arms (per footing and mass): **DUST** (the KA-SUP run at p*; also MUTATE M2), **BASE** (fluid on, no switch),
**MAIN**, **M1** (switch on the key with no payment: H_i = 1, e unchanged), **M3** (k_th x 3), and a reported
diagnostic **DG** (MAIN, but at each switch the element's residual heat is set to 0: energy NOT conserved; it only shows
what the residual pressure does; ungraded). Each fluid run checkpoints every 10 min and on SIGTERM; wall cap 100 min
per run; a run stopped by the cap or by a zone inversion is NOT EVALUABLE in its cells.

## Known answers (any failure: lane word NOT EVALUABLE; numbers still reported)

- **KA-SUP:** the DUST runs at p* give D_2 and D_3 (z 0) within 10 % of CLA2's H medians at both masses on both
  footings (8 values; canonical 0.8438 / 0.8732 / 0.9672 / 0.9879, alt 0.7659 / 0.7922 / 0.8769 / 0.8954 for
  9.4 k2 / 9.4 k3 / 10.45 k2 / 10.45 k3; two of the eight are calibrated by construction, disclosed). No bracketing
  pair: FAIL.
- **KA-N:** Noh with the copied hydro, VSH1's KA1 lines (shock radius within 5 % of t/3, post-shock density within
  15 % of 64, energy within 2 %).
- **KA-S:** a cold held law profile (Plummer, 400 held zones, Q in [1, Q_law(60)]) at rest in node equilibrium stays
  within max |r/r0 - 1| <= 1e-3 over 20 dynamical times at x = 10.
- **KA-E (every MAIN run):** (i) event identity: sum over switch events of |E_after - E_before| <= 1e-8 E_scale;
  (ii) integration drift max_t |E(t) - E(t_s)| <= 0.02 E_scale; E_scale = max_t (|KE| + |PE| + E_W + U).
- **KA-RES:** BASE at N_z 200 vs 400, log M_b 10.45 canonical: D_2 and the charge-weighted median e inside R_2 each
  within 10 %.

## Part B: the energy chain (BASE runs at t0; per footing, mass, k)

Each zone i: heat e_i(t0) (units v_f^2); Lagrangian coordinate Q_i (charge to the zone's mid-mass); its law radius
r_law(Q_i) (Q_law(r_law) = Q_i); cost c_i = psi_A(r_law(Q_i)) = Int_{r_law}^{R_k} s_law/(1 - s_law) dr' (DSW1's
definition, the run's Plummer baryons). Graded zones: r_law(Q_i) in [0.1, 1] R_k. f_pay = charge-weighted fraction
with e_i >= c_i. r_x = the largest r_law among graded zones with e_i < c_i.
- **HEAT PAYS**: f_pay >= 0.9. **HEAT SHORT**: f_pay < 0.5. Otherwise **HEAT PAYS ONLY OUTSIDE r_x** if every graded
  zone with r_law > r_x pays and none inside r_x pays except at most 10 % of the charge inside r_x; else
  **HEAT PAYS IN PART**. Footing word = the worst cell word (order SHORT < IN PART < ONLY OUTSIDE < PAYS); every cell
  reported.
- Reported with the same rule (worded, not the lane's): (b) tail-inclusive cost Int_{r_law}^inf A dr' with held charge
  Q_law(min(r', R_k)); (c) the zone's own BASE radius r_i(t0) in place of r_law; (d) the irreversible (shock) heat
  h_i in place of e_i; (e) inside-out cost Int_r^inf w'(Q_law(r)/r'^2) dr'.
- Budget ratios: B = sum e dM / sum c dM over graded zones; B_W = sum e dM over zones with r_law < R_k divided by E_W of
  the law's held profile inside R_k (without and with the tail).
- **Residual heat** e_res,i = e_i - c_i (charge-weighted median over graded zones and over paying zones). Compared with
  rule 4's sigma^2 = v_f^2/2: **MATCHES IN SIZE** if (gamma - 1) e_res (the residual's p/rho) lies in [0.4, 0.6];
  else **DOES NOT MATCH**. The literal e_res / 0.5 is also reported. A match is a coincidence unless derived.

## Part C: dynamics (MAIN at t0; per cell)

- **settled:** S_kin = sqrt(sum dM v^2 / sum dM r |g|) over zones with centre radius <= R_k is <= 0.10, and the sd of
  D_k over the last 10 % of t0 (sampled every 0.001 t0) <= 0.05 of its mean.
- **D_k** = (Qc + charge inside R_k)/X(x_k) at t0, band [0.794, 1.26].
- **layout:** g_run = (M_b(r) + Q(<r))/r^2 (Q(<r) linear in r between nodes) vs g_law at 20 radii log-spaced on
  [0.1, 1] R_k; median |log10(g_run/g_law)| <= 0.054 (the law's observed scatter).
- **held fraction** f_held = held charge / all charge inside R_k >= 0.794.
- **T2 with heat:** over held zones with centre in [0.1, 1] R_k, the median |pressure acceleration| / |g| <= 0.132
  (10^0.054 - 1).
- Reported: hot-region extent R_hot (VSH1's rule) / R_ta and / R_k (forest caveat if R_hot > R_ta), total switch work,
  total heat, residual heat per unit held charge vs v_f^2/2, the switching order, KA-E numbers.
- **Lane word per footing** (MAIN, four cells), first that applies:
  1. **ALREADY CLOSED** (INVENTORY says no).
  2. **NOT EVALUABLE**: a known answer fails, a MAIN run stops early, or a MAIN cell's clip fraction > 1 %.
  3. **DOES NOT SETTLE**: some cell not settled.
  4. **HEAT SHORT**: f_held < 0.5 in at least two of the four cells.
  5. **SETTLES OFF THE LAYOUT**: some cell fails D_k band, layout, f_held >= 0.794 or T2 with heat.
  6. **HEAT PAYS AND SETTLES ON THE LAW**: every cell passes all.
  The same rule on the two 9.4 cells alone gives the **dwarf-end word**.

## MUTATE (graded with the same rules; separate outputs)

- **M1** (unpaid switch, ACT2's explicit gate): BITES if KA-E (i) fails in every M1 run.
- **M2** (no internal-energy dof: the DUST run with the key attached; K = 0, nothing keys): BITES if no cell has a hot
  zone and no cell is settled (DOES NOT SETTLE).
- **M3** (k_th x 3): BITES if the lane word or any cell's (settled, D_k band, layout, f_held, T2) outcome changes;
  otherwise DOES NOT BITE, disclosed.

## Lean

`SHK1.lean` (compiled from fable_independent_2026/lean_2026 with `lake env lean`): per unit charge, heat in = switch
work + residual heat; a paid switch leaves KE + PE + E_W + U unchanged; the residual is >= 0 iff the heat covers the
work; the marginal costs of sequential switches telescope to E_W(final) - E_W(initial). `SHK1_MUTATE.lean` claims an
unpaid switch (U unchanged, E_W raised by c > 0) conserves the total; it must fail.

## Output

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md (if any), scripts with .out/.json per stage,
run_commands.txt (exact commands and runtimes), RESULT.md (words first; short plain sentences; which numbers are
fitted, calibrated or derived; caveats: kappa = 1/2 FITTED; not theory closed; cold dark energy is a gravitating field
component, never a particle; adopts nothing; nothing committed; never that the data favour the framework over LCDM).
