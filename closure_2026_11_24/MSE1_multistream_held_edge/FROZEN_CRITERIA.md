# MSE1 FROZEN CRITERIA: a multi-stream held edge (2026-11-24)

Scratch lane, untracked; no commit, no push, no download, no edit of an existing file. CPU only, nice -n 19, <= 4
processes, < 1 GB each, < 2 h wall, deterministic (step caps and simulated-time caps only). Written after INVENTORY.md
and before any script or number of this lane. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, graded separately, never pooled. kappa = 1/2 FITTED; not
theory closed. Adopts nothing. KRR1 not touched.

Disclosure (not blind). I read the files in INVENTORY.md and know HRE1's force table, HRE2's collapse times, PMX1's
tolerance, CLA2's f_k. Before freezing I estimated by hand (canonical, k 2, log M_b 9.4): total edge force
R_k^2 w(s_X) ~ 0.49 (units G = a0 = M_b = 1), stream speed at R_k ~ 2.2 v_f, so a sticking balance needs a converted
mass rate ~ 0.23 M_b per t_unit, against the law's growth dQ_law/dt ~ 0.036: about 6 times too much (section 3).

## 1. Base and units

L_ACT2, Newtonian, spherical, units G = a0 = M_b = 1 (K = 4 pi), r_M, v_f, t_unit = r_M/v_f; w(s) = -s - ln(1 - s);
edge tension per unit area W(P_X) = w(s_X)/(4 pi), total edge force F_T = R_e^2 w(s_X), s_X = S_held(R_e)/R_e^2.
Plummer baryons b = 0.3; law Q_law(r) as HRE2. Cells: RRG1 rows z = 0, k = 2 / 3, log M_b 9.4 / 10.45 / 11.5, both
footings (6 per footing), x_k from rrg1_budget.json, x_ta from HRE1's hre1_numbers.json (z = 0 rows). t0 = age at z 0
(H0 67.4, Omega_m 0.31). R_k(t) = x_k ((t0 + t)/t0)^(8/9) for t >= 0 (self-similar growth from z = 0 on).
Held dynamics: reading (H) of HRE2 (the edge charge carries the gate force, lambda = 1), exactly HRE2's force law.
Streams: unswitched dust, collisionless radial shells; they feel gravity only (their coupled force is <= 2.3e-5 W,
HRE1 F4, neglected) and they gravitate (counted once: Poisson sees held + streams + baryons). Held push uses the held
enclosed charge only (as HRE2).

## 2. Analytic part (sympy, mse1_derive.py; every residual stated, must be 0)

D1 Control volume. Edge layer of mass m per area, velocity V; streams j join it (conversion) at mass rate Phi_j per area
with radial velocity v_j; tension T = W(P_X) inward; the layer's net held force (push - gravity) is zero on the law
(D5). Then d(mV)/dt = Sum Phi_j v_j - T, dm/dt = Sum Phi_j, so m dV/dt = Sum Phi_j (v_j - V) - T. STATIONARY (dV/dt = 0):
  Sum_j Phi_j (v_j - V) = T.                                                     (balance identity)
D2 Signs: inflowing converters (v_j <= 0 <= V) contribute <= 0: no balance from inflow-only conversion. Converted momentum
deleted (reading O as written): contribution 0: no balance.
D3 Required flux: with v_j <= v_k (stream speed at R_k), Phi_out >= T/v_k. Elastic reading (element keeps its energy and
rebounds off the tension): momentum per element 2 v, Phi_out >= T/(2 v_k).
D4 Energy: sticking converts kinetic energy at rate per area D = Sum (1/2) Phi_j (v_j - V)^2 (sympy from the energy
balance), with D >= T^2/(2 Sum Phi) > 0 (Cauchy-Schwarz; one stream: D = T (v - V)/2). Nothing in the action removes it
(HRE2 / NOGO1 C3 outlet list). If it is not removed it stays as held kinetic energy (f_osc).
D5 The law is force-free: held push minus gravity on an interior held shell, s^2/(1-s) - y at the law root, residual 0.
D6 Mass budget: converted mass rate A Phi_out (A = 4 pi R^2) versus the law's growth Qdot_law = Q_law'(R) Rdot_k:
Lambda := F_T/(v_k Qdot_law). Lambda > 1 means a balancing conversion over-fills the held charge inside R_k
(D_k rises at (Lambda - 1) Qdot_law/Q_law per unit time) or the edge runs outward at V_e with
Q_law'(R) V_e = F_T/(v_k - V_e) (smaller root, sympy).
D7 Fraction of the stream flux that must convert outward: f_req = F_T/(v_k Mdot_in), for (i) the record's own supply
S_law (Mdot_in = k Qdot_law: each element passes inbound k times, one outward pass converts), and (ii) HRE1's upper-bound
flux (Mdot_in = 4 pi x_k^2 N_s_ref v_k/2). f_req > 1 means impossible from that flux.
D8 Energy outlet size: P_out = F_T v_k/2 (sticking at V = 0); time for retained energy to reach PMX1's tolerance:
t_fill = f_osc,max Sigma/(2 P_out), Sigma = Int dQ_law g_law r over the held charge (f_osc = 2 KE/Sigma).

Analytic word (per footing): **DOES NOT BALANCE ON THE RECORD'S SUPPLY** if Lambda > 1 in every cell (and f_req(S_law) > 1);
**BALANCES ON THE RECORD'S SUPPLY** if Lambda <= 1 in >= 5/6 cells; MIXED otherwise. Outlet statement: **ENERGY NEEDS AN
OUTLET** if D > 0 in every balancing configuration (D4, always true algebraically) - stated plainly as NOGO1 C3's need.

Lean (MSE1.lean, Mathlib, `lake env lean` from fable_independent_2026/lean_2026): M1 balance identity (ring); M2 inflow-
only cannot balance; M3 required flux Phi_out >= T/vmax; M4 one-stream dissipation T^2/(2 Phi) > 0; M5 mass budget
(Phi_out > Phi_law when T/vmax > Phi_law); M6 deleted momentum cannot balance. Twin MSE1_MUTATE.lean (inflow-only CAN
balance; Phi_out <= T/vmax) must fail to compile.

## 3. Simulation (mse1_shells.py; copy of HRE2's hre2_shells_pc.py, modified)

Held: N_h = 200 equal held shells, exact discrete equilibrium (HRE2), truncated at x_k, edge force lambda = 1, fixed
central Q_c = Q_law(0.5), held reflection at 0.05 (counted). Streams: shells of charge dq_s injected at R_inj =
1.25 x_k moving inward at v_inj, v^2(r) = 2 Int_r^{x_ta} g_law dr (fall from rest at turnaround on the law field), at a
constant mass rate Mdot_in, one shell each time the cumulative injection passes the next multiple of dq_s;
dq_s = min(dq_h/2, Mdot_in tau/200), tau = 2.5 x_k/v_k. Streams reflect at r = 0.5 (a radial orbit through the centre;
counted as a pericentre). A fraction f of injected shells are CONVERTERS (deterministic accumulator); the rest are
removed when moving outward at r > max(1.3 x_k, 1.05 R_e) (their return is part of Mdot_in).
Conversion (MAIN rule): a converter that has had its pericentre converts when it crosses the held edge R_e outward
(r_old < R_e,old and r_new >= R_e,new): it becomes a held shell of charge dq_s at its position KEEPING ITS VELOCITY
(momentum and kinetic energy kept in the held phase). A converter turning around (v + -> -) inside R_e converts there
at rest (reading O's apocentre). Warm-up: before t = 0 the held shells are frozen and conversion is off for 2 tau (fills
the stream population); at t = 0 everything is released.
Integrator: KDK leapfrog, dt = eta min over shells of {sqrt(r/|a|), sqrt(r/g), (|v| + 0.1)/|a| (held), wall/|v|
(held inward, HRE2), r/|v| (streams)}, eta = 0.005, dt <= 0.5. Run to T_run = 2 Gyr after t = 0, or until max s >= 0.999
(solvability edge: the run stops there), or the step cap 1.5e6. 100 samples.

Arms (groups):
- M (MAIN, the record's supply): Mdot_in = k Qdot_law(x_k, t0), f = 1/k (S_law bookkeeping: one outward pass per element
  converts). 12 cells.
- T (tuned to balance): only converters, Mdot_in = F_T0/v_k (D3 sticking requirement at t = 0), f = 1. 12 cells.
- MUTATE on T (k = 2 cells, 6 per arm): MI conversion of inflowing streams only (converters convert at their first inward
  crossing of R_e); MD converted momentum deleted (reading O as written: the new held shell starts at rest; the deleted
  momentum is tallied); MF stream flux x 0.1.
- Diagnostics (k = 2 cells): TG = T with perfectly inelastic sticking onto the outermost held shell (momentum kept,
  kinetic energy lost; the lost energy is tallied as the OUTLET DEMAND, not removed by any term of the action); TH = T at
  half the flux (the elastic-rebound requirement D3).
- Known answers: KA0 = no streams, lambda = 1 (12 cells); KAS = no streams, lambda = 0 (12 cells); TR = T with N_h 400 and
  dq_s halved (canonical and alt, k 2, log M_b 10.45).

Readouts (100 samples): R_e (outermost held shell), R_90 (held), max s, D_k = (Q_c + held + streams inside R_k(t))/
Q_law(R_k(t)), D_g = median over held shells r <= R_e of |log10 g_tot - log10 g_law(r)| (g_tot includes streams),
f_osc = Sum_held dq v^2/Sum_held dq g r, energy ledger (event jumps at injection, removal, conversion tallied; the TG
dissipation and the MD deleted kinetic energy tallied), momentum ledger: P_conv = Sum dq_s v at conversions,
I_T = Int F_T dt, Pi_sup = P_conv/I_T (to the end of the run).

Window: [1, 2] Gyr. Per-cell words:
- EDGE HELD := solvability edge not reached, run reached 2 Gyr, window mean R_e/R_k(t) in [0.8, 1.25] and window
  (max - min)/mean of R_e/R_k(t) <= 0.2.
- **STATIONARY MULTI-STREAM EDGE EXISTS**: EDGE HELD, window-mean D_g <= 0.054, D_k at 2 Gyr in [0.794, 1.26], window-mean
  f_osc <= f_osc,max (0.58 canonical / 0.57 alt, PMX1 F1 minimum) and not rising (f_osc(2 Gyr) <= 1.2 f_osc(1 Gyr) + 0.02).
- **MOMENTUM BALANCES BUT ENERGY NEEDS AN OUTLET**: EDGE HELD and the f_osc condition fails (layout and D_k reported).
- **MOMENTUM BALANCES, OFF THE LAW**: EDGE HELD, f_osc condition holds, D_g or D_k fails.
- **EDGE RUNS OUT (OVERSUPPLIED)**: not EDGE HELD with window mean R_e/R_k > 1.25.
- **DOES NOT BALANCE**: solvability edge reached, or window mean R_e/R_k < 0.8, or the R_e variation > 0.2 (by how much:
  Pi_sup and t_se reported).
- **NOT EVALUABLE**: KA-E fails in the cell, or the step cap is hit before 2 Gyr without the solvability edge.
Footing word per arm: the word of >= 5/6 cells (>= 3/3 for 3-cell sets, all for k 2 diagnostics), else MIXED.

Lane word per footing: arm M's word (the question as posed: the record's stream population), with arm T's word attached
("what a balancing conversion flux costs"). The fraction of the stream flux that must convert outward is D7 (analytic)
and arm T's measured Pi_sup.

## 4. Known answers and MUTATE

- KA0 no streams -> HRE2's collapse: DOES NOT BALANCE in 12/12; where HRE2 has eta 0.005 runs (4 cells) t_se within 10 %.
- KAS edge force off, no streams -> static law: max |r/r0 - 1| <= 1e-3 over 2 Gyr in 12/12.
- KA-L momentum ledger exact: at every MAIN / MI / TG conversion |Sum dq v (after) - Sum dq v (before) - deleted| <=
  1e-12 (relative to Sum dq |v| + 1e-30); MD's deleted momentum equals P_conv it would have delivered.
- KA-E energy: |E - E0 - Sum(event jumps)| / (|KE| + |PE| + |E_W|) <= 1e-3 up to the first clip, every graded run.
- KA-R (TR vs T): same word in both cells.
- Sympy residuals 0; Lean main exit 0, twin fails.
MUTATE (on T; k 2, 6 cells per arm). If T's footing word is a balance word (EDGE HELD), a MUTATE bites if its word is
DOES NOT BALANCE in >= 5/6 cells... per arm (3/3 per footing). If T is itself DOES NOT BALANCE, a MUTATE bites if its Pi_sup
moves as required in 3/3 cells per footing (MI: Pi_sup <= 0; MD: |Pi_sup| <= 1e-12; MF: Pi_sup <= 0.2 Pi_sup(T)) and its
t_se is not later than T's by more than 5 %.

## 5. Hand estimates (before any script)

- Analytic Lambda in [3, 10] in every cell: 80 %. Analytic word DOES NOT BALANCE ON THE RECORD'S SUPPLY: 85 %.
- M: DOES NOT BALANCE (12/12): 85 %.
- T: EDGE HELD 55 %; T word MOMENTUM BALANCES BUT ENERGY NEEDS AN OUTLET 45 %, MOMENTUM BALANCES, OFF THE LAW 20 %,
  DOES NOT BALANCE 30 %, EXISTS 5 %.
- MUTATE bites: MI 90 %, MD 85 %, MF 85 %. KA0 PASS 80 %, KAS PASS 95 %, KA-E PASS 70 %, KA-R PASS 70 %.
- TG outlet demand of order F_T v_k/2 per unit time: 75 %.

## 6. What a word would and would not imply

Would: whether a converting stream population can hold rule 5's truncated held halo stationary in reading (H), and at
what cost in mass (D_k) and energy (outlet). Would not: grade rule 5 as bookkeeping, change any row, speak to
non-spherical edges, non-radial orbits, a relativistic completion, or to the data. It never says the data favour the
framework or LCDM. Amendments only in AMENDMENTS.md (POST HOC if after any number). This file is never edited after
its sha256 is taken.
