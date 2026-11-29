# SHK3 FROZEN CRITERIA: shock-paid switch with a heat-free held phase (2026-11-22)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy of SHK1's, in this folder). Frozen after INVENTORY.md and before any physics script or number of this
lane; hashed into FROZEN_SHA256.txt; never edited after; changes go in AMENDMENTS.md (POST HOC if after numbers). CPU
only, nice -n 19, at most 6 processes at once, < 1 GB per process, total wall < 2 h. Cold dark energy is a gravitating
field component, never a particle; the "fluid" is the clock's conserved charge N. Footings canonical a0 = 9.3603e-11 /
alt 1.1312e-10 m/s^2, never pooled. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

**Disclosure (not blind).** SHK1's and SHK2's numbers are known (section of INVENTORY.md). No SHK3 number exists.

## 1. Model (SHK1 under its A2-A4, with one change: the held phase)

Everything is SHK1's `shk1_fluid.py` as run for supply S1 under SHK1 A2-A4, unless stated: units G = a0 = M_b = 1
per footing; Plummer baryons b = 0.3; equal-mass zones Q edges linspace(0, 1.25 X_s, N_z + 1), central point
Qc = dM_0/2; STP1 cycloid start with turnaround exponent p; VSH1's hydro_step with nu = 0 (von Neumann-Richtmyer q,
CQ 2, CL 0.3), gamma 5/3; A2 step rule; DTFAC 0.25; dt_max 0.5; held push = GLR1's held fluid in STP1's conservative
node form, E_W with the tail; switch check every 10 steps; key K = (gamma - 1) e rho^(-2/3) >= k_th (latched); keyed
unswitched zones taken inside-out; exact cost c_i = E_W(H_i = 1) - E_W(now) at fixed positions; switch iff
dM_i e_i >= c_i (paid from the element's OWN heat only; no pooling); linear-cost screen as SHK1 A1.

**The change (arm MAIN): the held phase is heat-free, as in the action.** Justification: in v3s P has no time-derivative
term and GLR1's held fluid obeys D_t v = -grad(h + Phi) with the push; there is no thermal pressure or heat dof in the
held sector. So:
- **H1 (switch event).** When zone i switches, the work c_i is drawn from its heat (as SHK1); the residual heat
  dM_i e_i - c_i >= 0 is then MOVED to the nearest unheld zones (rule R below) and e_i := 0. Total energy is unchanged
  at the event (event identity exact to rounding).
- **H2 (held zones carry no heat and no thermal pressure).** For every held zone, p = 0 in the momentum equation and
  e = 0 at every step. Held zones keep the artificial viscosity q in the momentum equation (it keeps the Lagrangian
  zones ordered: GLR1 D5's ordering, numerically). The q work that the hydro update would put into a held zone's
  internal energy, dM_i (-q_i dV_i / dM_i) per step (q > 0 only in compression, so this is >= 0), is MOVED by rule R
  and the held zone's e is reset to 0 exactly. So heat never stays in held charge, and dissipation at held zones is
  conserved in the ledger.
- **R (routing).** An amount of heat leaving held zone i goes half to the nearest unheld zone with a smaller index and
  half to the nearest unheld zone with a larger index; if only one exists, all of it goes there; if none exists (all
  charge held), it goes to a reservoir U_res that is booked in the energy (reported; it exerts no force). Unheld zones
  may be pre-shock (cold) charge; that is allowed. Ledger: heat moved by H1, heat moved by H2, U_res, and the share of
  moved heat that went to a zone not adjacent to its source are reported.
- **H3 (contact).** The hot neighbours' thermal pressure (and q) acts on held zones through the shared nodes, exactly
  as in the Lagrangian momentum equation (node accelerations from the pressure difference across each node; momentum
  conserved). No other coupling between phases.
- **Unheld (hot) zones** are unchanged from SHK1: internal-energy dof, pressure, q heating, adiabatic work.
- Energy E = KE + PE + E_W + U + U_res (U = sum dM e over unheld zones; held zones contribute 0 by construction).

Determinism: no wall-clock cap and no wall-clock checkpoint. Each run stops at t0 or at the STEP CAP 4,000,000 steps
(then "stopped (step cap)"), or on a zone inversion or dt < 1e-12. Outputs do not depend on machine load (timing lines
excepted).

## 2. Supplies, cells, threshold

- **S1 (DECLARED PRIMARY):** STP1's uncalibrated 1D smooth infall, p = 1.5, lambda = 1 (SHK1's S1). The lane words are
  graded on S1.
- **KA-SUP is a known limitation, reported, NOT gated:** SHK1 showed S1 delivers D_2 0.35 (9.4) / 0.68 (10.45) as dust
  and fails CLA2's 3D supply. Every S1 word is conditional on that supply; the word is not NOT EVALUABLE on this ground.
- **S2 (reported only):** SHK1's calibrated lambda (0.4496251698570734 at 9.4, 0.6996441979480941 at 10.45), arms
  BASE, MAIN, C1; words computed by the same rules and labelled "S2 (reported; KA-SUP(S2) and KA-RES(S2) failed in
  SHK1)".
- **Cells:** per footing, log M_b 9.4 and 10.45 x k = 2, 3 (RRG1 z 0 rows): four cells. Dwarf end = the two 9.4 cells.
  **Cluster-mass cell** log M_b 11.5 (k 2, 3), S1, arms BASE, MAIN, C1, MAIN at N_z 200: reported, not in the lane word.
- **k_th** per (footing, mass, supply): SHK1's frozen rule (0.5 x charge-weighted 2nd percentile of K inside R_sh of
  that supply's BASE run at N_z 400), computed here by a copy of shk1_kth.py from this lane's BASE runs (11.5 added).
  Fixed before any MAIN run. The N_z 200 runs use the N_z 400 k_th.

## 3. Arms

- **BASE = control C2** (no switch: hot charge only, Newtonian).
- **MAIN** (heat-free held phase, section 1).
- **C1** (held keeps heat = SHK1's MAIN, code path unchanged).
- **MUTATE MA** (held phase keeps heat): this is the C1 run.
- **MUTATE MU** (switch unpaid): H_i = 1 on the key with no work drawn; its whole heat is moved by R (held stays
  heat-free). E rises by c_i at each event.
- **MUTATE MD** (dissipation dumped into held zones as heat): as MAIN, but the H2 q heat stays in the held zone's e,
  and held zones with e > 0 then have thermal pressure (gamma - 1) rho e. (H1 residual still moved.)
- Resolution: MAIN at N_z 200 for every cell (both footings, 9.4, 10.45, 11.5); BASE canonical 10.45 at N_z 200 (KA-RES).

## 4. Known answers (any failure in the S1 primary set: lane word NOT EVALUABLE; numbers still reported)

- **KA-N:** Noh with the copied hydro, VSH1/SHK1 lines (shock radius within 5 % of t/3, post-shock density within 15 %
  of 64, energy within 2 %).
- **KA-S:** a cold, all-held law profile at rest (SHK1's KA-S set-up, MAIN's held rules) stays within
  max |r/r0 - 1| <= 1e-3 over 20 dynamical times at x = 10.
- **KA-C1 (C1 = SHK1):** C1 and BASE on S1 N_z 400 (both footings, 9.4, 10.45) reproduce SHK1's fluid_runs_S1
  main_/base_ final states (r, v, e, H) to max relative difference <= 1e-12 (exactly, same code path).
- **KA-E (every MAIN run):** (i) event identity: sum over events of |E_after - E_before| <= 1e-8 E_scale; (ii) drift
  max_t |E(t) - E(t_s)| <= 0.02 E_scale (E including U_res); (iii) ledger: heat leaving held zones = heat received by
  unheld zones + U_res, to <= 1e-10 relative; (iv) held cold: max over held zones of e at every diagnostic and at t0 = 0
  exactly.
- **KA-RES:** BASE canonical 10.45 at N_z 200 vs 400: D_2 and the charge-weighted median e inside R_2 within 10 %
  (SHK1's line).

## 5. Grading at t0 (per cell; MAIN on S1 at N_z 400)

SHK1's definitions unless stated:
- **settled:** S_kin <= 0.10 over zones with centre radius <= R_k, and sd of D_k over the last 10 % of t0 <= 0.05 of
  its mean.
- **D_k** = (Qc + charge inside R_k) / X(x_k), band [0.794, 1.26].
- **layout:** median |log10(g_run / g_law)| at 20 log-spaced radii on [0.1, 1] R_k <= 0.054 dex.
- **f_held** = held charge / all charge inside R_k >= 0.794.
- **T2 (contact share):** held zones carry no thermal pressure, so the graded share is the share of held weight carried
  by contact pressure from hot neighbours: for each held zone i with centre in [0.1, 1] R_k,
  a_c,i = 4 pi r_c,i^2 (P_{i-1} - P_{i+1}) / dM_i, with P the thermal pressure (gamma - 1) rho e of the neighbouring zone
  (0 if that neighbour is held; P_{-1} := P_0's inner value 0 for i = 0), and the ratio |a_c,i| / g_N,i with
  g_N,i = (M_b(r_c) + Q(<r_c)) / r_c^2; median over those held zones <= 0.132. Also reported: SHK1's node measure
  (median |a_pres| / |g| at held zones' outer nodes, thermal + q) and the same contact share with q included.
- **Hot-region extent** R_hot (VSH1's rule on unheld zones) / R_ta and / R_k.
- **Checkerboard:** alternation index A = fraction of adjacent zone pairs, both with centre <= R_k, whose H differ;
  **checkerboard present** if A >= 0.5.
- Reported: held heat (0 by construction), heat moved by H1 / H2 / U_res, non-adjacent share, switch work, total heat,
  KE, keyed-but-unswitched charge share inside R_k and their heat / exact cost, switching order (Spearman t vs Q).

**Lane word per footing** (MAIN S1 N_z 400, four cells; first that applies):
1. **ALREADY CLOSED** (INVENTORY says no).
2. **NOT EVALUABLE**: a known answer in section 4 fails, a MAIN run stops early (step cap, inversion, dt underflow), or
   a MAIN cell's clip fraction > 1 %.
3. **DOES NOT SETTLE**: some cell not settled.
4. **HALF SWITCH PERSISTS**: f_held < 0.794 in at least two of the four cells.
5. **SWITCHES BUT OFF THE LAYOUT**: some cell fails the D_k band, layout, f_held >= 0.794 or the contact share.
6. **LANDS ON THE LAW**: every cell passes all.
**Dwarf-end word**: the same rule on the two 9.4 cells (HALF SWITCH PERSISTS if f_held < 0.794 in at least one).
**Resolution:** the same word computed from the N_z 200 MAIN runs; if it differs from N_z 400, the lane word is
reported with "(NOT RESOLUTION-STABLE)" appended. Per-cell outcomes at both N_z are listed.
**Cluster cell (11.5):** the same per-cell grading, reported with the rule-6 word on its two cells; not in the lane word.
**Controls:** C1 and C2 graded by the same rules (C1 with SHK1's thermal-pressure T2 measure, since its held zones
have heat) and reported. Does more charge switch than in C1? Reported as the f_held difference per cell.

## 6. MUTATE (separate outputs; graded with the same rules)

- **MA** (held keeps heat = C1): BITES if the lane word or any cell outcome (settled, D_k band, layout, f_held, T2)
  differs from MAIN's, or if C1's median held heat per unit held charge exceeds 0.05 v_f^2 in every C1 run (MAIN's is 0).
  Must also equal SHK1 (KA-C1).
- **MU** (switch unpaid): BITES if KA-E (i) fails in every MU run.
- **MD** (dissipation dumped into held zones as heat): BITES if KA-E (iv) (held cold) fails in every MD run; cell
  outcome changes versus MAIN are reported.

## 7. Hand estimate (before any number)

A switched zone now loses all pressure at once, so its hot neighbours expand into it: they cool adiabatically (lower e
at fixed entropy), which makes their own payment harder, while the residual heat moved to them makes it easier. In
SHK1 the residual was near 0 at switch (median e 0.001 after the switch), so the move adds little; the crushing is
stronger than in SHK1 (no pressure at all in the held zone). So I expect the checkerboard to persist (f_held 0.45-0.6),
with held zones squeezed to thin sheets, and the contact share large (the push from half the charge is too weak, so
hot pressure carries the rest). Probabilities: HALF SWITCH PERSISTS 50 %, SWITCHES BUT OFF THE LAYOUT 20 %,
NOT EVALUABLE 15 % (thin sheets stall the step, step cap), DOES NOT SETTLE 10 %, LANDS ON THE LAW 5 %. Dwarf end: same
ordering. Cluster cell: not on the law 85 %. MA bites 85 %, MU bites 95 %, MD bites 70 % (only if held zones are
compressed after switching). The rules above, not the estimate, set the words.

## 8. Output

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md (if any), scripts (shk3_fluid.py, shk3_kth.py,
shk3_grade.py, run_*.sh) with .out/.json per stage, run_commands.txt (exact commands and runtimes), RESULT.md (words
first; short plain sentences; what is set by hand; caveats: kappa = 1/2 FITTED; not theory closed; cold dark energy is a
gravitating field component, never a particle; adopts nothing; nothing committed; never that the data favour the
framework over LCDM).
