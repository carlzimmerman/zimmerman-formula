# SHK2 FROZEN CRITERIA: shock plus cooling, is a cooling channel sufficient? (2026-11-22)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy of SHK1's, in this folder). Frozen after INVENTORY.md and before any physics script or number of this
lane; hashed into FROZEN_SHA256.txt; never edited after; changes go in AMENDMENTS.md (POST HOC if after numbers). CPU
only (no GPU), nice -n 19, at most 6 processes at once, < 1 GB per process, total wall < 2 h. RAD1's folder is not read
or touched. Cold dark energy is a gravitating field component, never a particle; the "fluid" is the clock's conserved
charge given an internal-energy degree of freedom (SHK1's model). Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

**Disclosure (not blind).** Every SHK1 number is known (RESULT, grade outputs read in full), and STP1's, DSW1's,
VSH1's, AKS1's results. No SHK2 number exists.

## 1. Model (SHK1's, unchanged except the cooling channel)

- Code: `shk2_fluid.py`, a copy of SHK1's `shk1_fluid.py`. Physics, constants and set-up unchanged, run exactly as
  SHK1's supply S1 under SHK1's amendments A1-A4: equal-mass zones (SHK1_ZGRID=equal), N_z 400, turnaround exponent
  p = 1.5, lambda = 1, DTFAC 0.25, A2's step rule, A1's candidate screen, gamma 5/3, shock capture only (nu = 0),
  switch check every 10 steps, payment from the element's own heat, s clip 0.999999. Units G = a0 = M_b = 1 per
  footing (v_f = 1). RRG1 z 0 rows for x_ta, X_s, x_k and the demand (k = 2, 3).
- Changes (only these): (i) the cooling step below; (ii) the radiated energy E_rad in the ledger; (iii) a cooling mask
  option for MUTATE MC; (iv) a per-run wall cap of 240 s (state saved; status "stopped (cap)"); (v) extra final-state
  diagnostics (central excess, cold unswitched fraction); (vi) outputs in this folder.
- **Cooling law (set by hand; an ASSUMED form, the brief's).** After every hydro step and before the switch check,
  for every zone i in the mask with e_i > 0:
  - T_dyn,i = sqrt(rc_i^3 / (M_b(rc_i) + Q(<rc_i))), rc_i the zone centre, Q(<r) SHK1's `enclosed` (central point plus
    nodes, linear in r between nodes): the local Newtonian dynamical time;
  - sigma_i^2 = (gamma - 1) e_i (local thermal speed squared);
  - t_cool,i = A T_dyn,i (c_psi / sigma_i)^n, A = 1;
  - e_i <- e_i (1 + (n/2) dt / t_cool,i)^(-2/n), the exact solution of de/dt = -e / t_cool over the step at fixed
    T_dyn (unconditionally stable, e stays >= 0);
  - E_rad += sum_i dM_i (e_i,old - e_i,new).
  - Mask: MAIN, C0 and MU: every zone with internal energy, held or not. MC: unswitched zones (H = 0) only.
- **Grid (frozen):** c_psi / v_f in {0.3, 1, 3, 10} x n in {3, 5} (8 cooled points), plus "no cooling" (= SHK1).
  c_psi is in units of each cell's own v_f; the physical speed c_psi x v_f(cell) (km/s) is reported per cell.
  **Reference point:** (c_psi, n) = (1, 3), fixed now.
- **Masses:** log M_b 9.4 and 10.45 (graded; CLA2's cells, as SHK1). Cluster-like: log M_b 11.5 (RRG1's highest row;
  v_f ~ 250 km/s canonical, at rule 5's v_vir threshold), reported with the same cell rules, not in the lane word.
- **Key threshold:** k_th per (footing, mass) by SHK1's frozen procedure from the NO-COOLING BASE run (no switch).
  For 9.4 / 10.45 these are SHK1's S1 values; this lane re-runs the four BASE runs and must reproduce them (KA-KTH).
  For 11.5 the same procedure on this lane's no-cooling BASE 11.5 runs. k_th does not change with cooling.
- **Arms** (per footing and mass unless stated):
  - **MAIN**: switch (keyed, paid) + cooling on all charge, at each of the 8 cooled points.
  - **C0** (control): cooling on all charge, NO switch (SHK1's BASE arm + cooling), at each of the 8 points for 9.4 and
    10.45; for 11.5 only at n = 3 (4 points).
  - **C1** (control and MUTATE MZ): MAIN with no cooling (= SHK1 S1 MAIN), 9.4 / 10.45 / 11.5.
  - **BASE**: no switch, no cooling (k_th; = SHK1's BASE), 9.4 / 10.45 / 11.5.
  - **MU** (MUTATE): unpaid switch (SHK1's M1) + cooling on all charge, at the reference point and at the best point.
  - **MC** (MUTATE): MAIN but cooling only on unswitched charge, at the reference point and at the best point.
  - **RES**: MAIN at N_z 200 at the best point, both footings, 9.4 and 10.45.
  - **S2** (reported only, never graded; SHK1's calibrated supply, its KA-SUP(S2) fails): MAIN at the best point with
    SHK1's lambda values and S2 k_th (`shk1_kth_S2.json`), cap 180 s.
  - The **best point** (per footing) = the evaluable cooled point with the most passes of the 20 (cell x test) items
    {settled, D_k band, layout, f_held, T2} over the four graded cells; ties -> smaller largest layout over the four
    cells; then smaller c_psi; then smaller n. If the two footings' best points differ, MU, MC and RES run at both.
- Order of runs: KA, BASE, C1, MAIN grid (9.4, 10.45), then C0, MU, MC, RES, 11.5, S2.

## 2. Known answers (lane word NOT EVALUABLE if any of KA-N, KA-S, KA-COOL, KA-KTH, KA-C1 fails; numbers still reported)

- **KA-N** (Noh, copied hydro) and **KA-S** (held law at rest, A2 step rule): SHK1's lines, must PASS as in SHK1.
- **KA-COOL:** (a) one zone, fixed T_dyn = 1, sigma0 = c_psi, n in {3, 5}, steps dt in {1e-3, 0.1, 10}: the update
  against an RK4 integration of de/dt = -e/t_cool with 1e5 substeps per step: relative difference <= 1e-8; and
  U + E_rad constant to 1e-14 relative. (b) Continuity: MAIN canonical 9.4 at (c_psi, n) = (1e6, 3) equals C1 canonical
  9.4 in D_2, f_held, layout and T2 to 1e-6 relative.
- **KA-KTH:** the four 9.4 / 10.45 BASE re-runs give SHK1's k_th (`shk1_kth_S1.json`) to 1e-12 relative.
- **KA-C1:** the four 9.4 / 10.45 C1 runs give SHK1's S1 MAIN graded numbers (S_kin, D_k, layout, f_held, T2;
  `shk1_grade_S1.json`) to 1e-9 relative in all eight cells.
- **KA-E (every run but MU; per run):** (i) event identity: sum over switch events of |E_after - E_before| <=
  1e-8 E_scale; (ii) ledger drift: max_t |E(t) - E(t_s)| <= 0.02 E_scale with E = KE + PE + E_W + U + E_rad and
  E_scale = max_t (|KE| + |PE| + E_W + U) (SHK1's scale, without E_rad). A run failing KA-E is NOT EVALUABLE in its
  cells.
- **KA-RES** (at the best point): N_z 200 vs 400, both footings, 9.4 and 10.45: D_2 within 10 % and f_held within 0.10.
  Reported; it enters the lane word only through rule 3 below.
- A run stopped early (wall cap, dt underflow, zone inversion) or with clip fraction > 1 % is NOT EVALUABLE in its
  cells; its state at the stop is still read and reported (t / t0, D_k, central excess).

## 3. Grade at t0, per cell (footing x log M_b x k x point)

SHK1's Part C definitions, unchanged:
- **settled:** S_kin = sqrt(sum dM v^2 / sum dM r |g|) over zones with centre <= R_k is <= 0.10, and the sd of D_k over
  the last 10 % of t0 <= 0.05 of its mean.
- **D_k** = (Qc + charge inside R_k) / X(x_k), band [0.794, 1.26].
- **layout:** median over 20 log-spaced radii on [0.1, 1] R_k of |log10(g_run / g_law)| <= 0.054.
- **f_held** = held charge / all charge inside R_k >= 0.794.
- **T2:** median over held zones with centre in [0.1, 1] R_k of |pressure acceleration| / |gravity| <= 0.132.
- Reported: R_hot (VSH1's hot rule) / R_ta and / R_k; switch work; E_rad; U at t0; residual heat per held charge;
  KA-E numbers; physical c_psi (km/s).
- **Over-concentration check:** central excess CE = Q_run(<0.2 R_k) / Q_law(0.2 R_k) (Q_run with the central point;
  Q_law the law's charge for the run's Plummer baryons), and the cold unswitched fraction f_cu = charge inside R_k with
  H = 0 and (gamma - 1) e < 0.05 r |g| (not hot) / charge inside R_k. **OC** if D_k > 1.26 or CE > 1.26.

**Point word** (per footing, the four graded cells; first that applies):
1. **NOT EVALUABLE**: a cell is NOT EVALUABLE (section 2).
2. **DOES NOT SETTLE**: some cell not settled.
3. **OVER-CONCENTRATES**: some cell OC.
4. **COOLED BUT OFF THE LAYOUT**: some cell fails D_k band, layout, f_held or T2.
5. **ON THE LAW**: every cell passes all five.

**Lane word per footing** (first that applies):
1. **ALREADY CLOSED**: INVENTORY.md says no.
2. **NOT EVALUABLE**: KA-N, KA-S, KA-COOL, KA-KTH or KA-C1 fails, or no cooled point is evaluable.
3. **COOLING SUFFICES** (with the list of (c_psi, n) points): at least one cooled point reads ON THE LAW and its RES
   run (N_z 200) reads ON THE LAW too. If ON THE LAW only at N_z 400: **COOLING SUFFICES AT N_z 400 ONLY (NOT ROBUST)**.
4. Otherwise the best point's word (OVER-CONCENTRATES / COOLED BUT OFF THE LAYOUT / DOES NOT SETTLE); every point's
   word is reported.
- **Dwarf-end word:** the same rules on the two 9.4 cells alone (best point chosen on those cells).
- **C0 and C1 words:** the point-word rule applied to their cells (C0 has no held charge, so it can never read ON THE
  LAW; its reading is OC or not).
- **Cluster-like (11.5, reported):** per footing and point, **STANDS ON THE LAW** if both k cells pass all five, else
  **DOES NOT STAND** (failing tests listed). Summary: the points where cooling puts the cluster-like charge on the law
  (bad for rule 5's hot branch) and those where it does not. Rich clusters (log M_b 13.5-14, v_f ~ 800-1000 km/s) are
  not run; they are reached only by the scaling t_cool / T_dyn = A (c_psi / sigma)^n at fixed physical c_psi, stated
  as an extrapolation.

## 4. MUTATE (must bite; separate outputs)

- **MZ (cooling off) = C1:** BITES if KA-C1 passes (SHK1's numbers reproduced) and C1's point word is not ON THE LAW
  on either footing.
- **MU (switch unpaid + cooling):** BITES if KA-E (i) fails in every MU run.
- **MC (cooling only on unswitched charge):** BITES if, at the reference point or the best point, any cell's
  (settled, D_k band, layout, f_held, T2) outcome or the point word differs from MAIN at the same point; otherwise
  DOES NOT BITE, disclosed.

## 5. Hand estimate (before any number)

Cooling fights the payment. At c_psi = 0.3 the cooling time is a few per cent of T_dyn for sigma ~ v_f, so shocked
charge radiates its heat within a few steps: the entropy key may not latch and keyed elements cannot pay (~0.4-0.7 v_f^2
needed), so little switches and the cold charge falls inward (C0-like: OC, or a stall at the cap). At c_psi = 10,
t_cool >> t0 and the runs are SHK1. In between (c_psi ~ 1-3, n = 3) the held zones' re-supplied heat is radiated, so T2
can pass, but SHK1's checkerboard comes from neighbours cooling below their cost, which an extra sink only worsens:
f_held stays <= ~0.5, and a cold half-held mixture needs s nearer 1, so it over-concentrates. Probabilities (lane word
per footing): COOLING SUFFICES 5 %; OVER-CONCENTRATES 40 %; COOLED BUT OFF THE LAYOUT 35 %; NOT EVALUABLE 15 %; DOES NOT
SETTLE 5 %. f_held >= 0.794 at any point: 10 %. T2 passing in some cell at some cooled point: 50 %. C0 OC at
c_psi <= 1: 80 %. Cluster-like charge stands on the law at some point: 10 %. MZ bites 95 %, MU bites 95 %, MC bites
60 %. Dwarf end the same as the lane word: 70 %. The rules above, not the estimate, set the words.

## 6. Output

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md (if any), shk2_fluid.py, shk2_kacool.py,
shk2_grade.py, run scripts and logs, .out + .json per stage, runs/ (npz + json per run), run_commands.txt (exact
commands and runtimes), RESULT.md (words first; short plain sentences; what is set by hand: the cooling law form, A,
the c_psi grid, n, the mask, k_th from the no-cooling BASE; caveats: kappa = 1/2 FITTED; not theory closed; cold dark
energy is a gravitating field component, never a particle; adopts nothing; nothing committed; never that the data
favour the framework over LCDM).
