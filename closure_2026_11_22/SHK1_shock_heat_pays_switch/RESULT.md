# SHK1 RESULT: shock heat pays the switch (2026-11-22)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy here). Criteria `FROZEN_CRITERIA.md`, sha256
8d40ede77bd8cce76f91711d75c05e944db7f8ab7fe86527a9105b8bfe69dbfb, frozen 2026-11-22T19:09:02Z (UTC), after
INVENTORY.md and before any physics script or number. Six amendments (`AMENDMENTS.md`): A1 before any number; A2 after
a known-answer number; A3 POST HOC for the supply; A4 after a drift number; A5 and A6 POST HOC diagnostics and process.
Cold dark energy is a gravitating field component, never a particle; the "fluid" is the clock's conserved charge with
an internal-energy degree of freedom. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Units
below: v_f^2 = sqrt(G M_b a0).

## 1. Words

| reading | canonical | alt |
|---|---|---|
| **Lane, as frozen** | **NOT EVALUABLE** (KA-SUP fails; KA-S failed until A2) | **NOT EVALUABLE** |
| Lane under A2-A4, supply S1 (uncalibrated 1D smooth infall) | SETTLES OFF THE LAYOUT | HEAT SHORT |
| Lane under A3, supply S2 (calibrated) | NOT EVALUABLE (KA-SUP(S2) fails 3 of 8) | NOT EVALUABLE |
| Dwarf end (9.4), S1 | SETTLES OFF THE LAYOUT | SETTLES OFF THE LAYOUT |
| ALREADY CLOSED? | no (INVENTORY.md) | no |
| **Part A** (VSH1 regraded independently) | **CONFIRMED** (SETTLES BY SHOCK) | **CONFIRMED** |
| **Part B**, S1, DSW1's psi_A | HEAT PAYS ONLY OUTSIDE r_x | HEAT SHORT |
| Part B, cost with the held field's tail (reported) | HEAT SHORT | HEAT SHORT |
| Residual heat vs rule 4's sigma^2 = v_f^2/2, S1 | DOES NOT MATCH | DOES NOT MATCH |
| Same, S2 (reported; S2 NOT EVALUABLE) | MATCHES IN SIZE | MATCHES IN SIZE |
| MUTATE M1 (unpaid switch) / M2 (no heat dof) / M3 (k_th x 3) | BITES / BITES / bites only at the 0.5 line | BITES / BITES / DOES NOT BITE |
| Lean `SHK1.lean` / twin | compiles / fails, as it must | |

**Plainly.** The idea does not close. Shock heat pays the switch for about half of the charge inside R_k, not all of
it. The half that switches does not stay cold: its hot neighbours squeeze it and heat it again. So pressure, not the
law's push, carries about 70 % of the held charge's weight. The held+hot halo settles, but not on the law.

- **S1 split.** On S1 the canonical and alt words differ only because f_held is 0.489-0.513 against a 0.5 line.
- **The 0.5 is a grid pattern.** It comes from a checkerboard: every other zone switches. So the split means nothing.
  Read both words the same way: about half pays, and the result is off the law.
- **Coincidence, not derivation.** The brief's numbers do not hold.
  - The heat kept per unit charge is 0.55-0.64 v_c^2 in every run. That is hydrostatic balance. It is not
    v_f^2 ln(R_ta/R_k) ~ 2.
  - So whether a residual of about v_f^2/2 is left depends on how concentrated the hot charge is. It is near 0 on S1,
    and it matches in size only on the oversupplied S2.
  - The residual heat in the held charge is not left over from the switch. Pressure contact puts it back.
  - Where it remains, it breaks T2 instead of being rule 4's halo.

## 2. Part A: VSH1 regraded (`partA_regrade.out`)

**CONFIRMED.**
- Re-run from a copy. The ka, grade and MUTATE outputs are identical to VSH1's apart from timing lines.
- Independent new code recomputes R_ta, hot zones, R_sh, S and SETTLED from the saved final states:
  - SETTLES BY SHOCK on both footings;
  - every known answer passes (KA1 Noh, KA2, KA3' of A1, KA4);
  - M1, M2 and M3 all bite;
  - the largest relative difference from VSH1's record is 0.
- Two limits stay:
  - The label still rests on VSH1's post hoc A1 (KA3 as frozen fails).
  - The physical viscosity supplies 79 / 28 / 13 % of the heat at log M_b 9 / 10.5 / 11.5, so at low mass the settling
    is partly diffusive.
- VSH1 is the law-on world: the charge is held from the start and never switches. Part C below is the switch world.

## 3. Part B: the energy chain (S1 BASE runs at t0; `shk1_grade_S1.out`)

Per cell (footing, log M_b, k): median heat e vs DSW1's psi_A at each element's law radius, f_pay = charge share that
pays, r_x where paying begins.

| cell | heat e (v_f^2) | e / v_c^2 | psi_A median | f_pay | word | r_x / R_k |
|---|---|---|---|---|---|---|
| canonical 9.4 k2 / k3 | 0.54 / 0.66 | 0.56 / 0.57 | 0.61 / 0.62 | 0.50 / 0.53 | ONLY OUTSIDE r_x | 0.61 / 0.61 |
| canonical 10.45 k2 / k3 | 1.07 / 1.20 | 0.59 / 0.63 | 0.61 / 0.63 | 0.76 / 0.78 | ONLY OUTSIDE r_x | 0.39 / 0.34 |
| alt 9.4 k2 / k3 | 0.48 / 0.56 | 0.55 / 0.56 | 0.62 / 0.61 | 0.45 / 0.48 | HEAT SHORT | - |
| alt 10.45 k2 / k3 | 0.93 / 1.05 | 0.58 / 0.62 | 0.61 / 0.61 | 0.68 / 0.72 | ONLY OUTSIDE r_x | 0.46 / 0.41 |

- **Other cost readings (reported).**
  - With the held field's tail beyond R_k, the cost is 1.60 v_f^2: f_pay 0.00-0.09, HEAT SHORT everywhere.
  - With the inside-out cost (each element pays when everything inside it is held), the cost is 0.97-0.99: f_pay
    0.03-0.71.
- **Heat source.** The irreversible shock heat alone is only 0.14-0.32 v_f^2. Most of e is adiabatic compression.
- **Budget, ignoring which element pays.** Total heat of the charge that ends inside R_k, divided by the law's E_W inside
  R_k: 1.28-2.69 without the tail, 0.63-1.29 with it.
  - The law's E_W itself is 5.0-11.1 M_b v_f^2, with a tail of 5.4-11.7. That matches ACT2's W_sw (3.3-10.2) and tail
    (3.6-7.4) in size.
  - So the total heat is the right order of magnitude to pay for the switch. Per element it is not.
- **Residual heat.** e - psi_A has median -0.06 to +0.45 v_f^2.
  - The criteria compare (gamma - 1) e_res with v_f^2/2. Here (gamma - 1) e_res = -0.04 to +0.30: **DOES NOT MATCH**
    (the line is 0.4-0.6).
  - Literally, e_res / (v_f^2/2) = -0.12 to +0.90. It is near 0 at 9.4.

## 4. Part C: dynamics (S1, MAIN at t0)

| cell | S_kin | D_k | layout (dex) | f_held | pressure share of held weight | R_hot / R_ta (/ R_k) |
|---|---|---|---|---|---|---|
| canonical 9.4 k2 / k3 | 0.011 / 0.008 | 1.02 / 1.11 | 0.123 / 0.138 | 0.50 / 0.51 | 0.74 | 0.30 (3.1 / 4.0) |
| canonical 10.45 k2 / k3 | 0.009 / 0.008 | 1.55 / 1.69 | 0.260 | 0.49 / 0.51 | 0.70 | 0.30 (3.2 / 4.0) |
| alt 9.4 k2 / k3 | 0.010 / 0.006 | 0.93 / 1.01 | 0.081 / 0.097 | 0.51 / 0.51 | 0.73 | 0.30 (3.2 / 4.0) |
| alt 10.45 k2 / k3 | 0.006 | 1.40 / 1.51 | 0.232 | 0.50 / 0.50 | 0.74 | 0.30 (3.2 / 4.0) |

Lines: settled S_kin <= 0.10; D_k in [0.794, 1.26]; layout <= 0.054; f_held >= 0.794; pressure share <= 0.132.

- **Settling and amount.**
  - Every cell settles.
  - D_k is in band at 9.4 and over at 10.45.
  - The layout misses the law's 0.054 dex in every cell.
  - T2 with heat fails in every cell.
- **Switch work.**
  - 8.0-12.7 M_b v_f^2 for 19.0-19.2 M_b of held charge.
  - Elements switch exactly when their heat reaches their cost: 0.42-0.67 v_f^2 per unit charge, strictly inside-out.
- **The held charge is hot again.**
  - Heat right after the switch: about 0.001 v_f^2.
  - Heat at t0: 0.55-0.85 v_f^2. Hot neighbours compress and shock it.
  - Residual heat per unit held charge: 0.39-0.56 v_f^2, which is (gamma - 1) e_res = 0.52-0.74 of v_f^2/2.
  - The keyed elements that never switched hold 0.38-0.39 of their exact switch cost (at most 0.83-0.87).
  - See `shk1_diag_S1.out`.
- **Hot region.** It ends at 0.30 R_ta, which is 3.1-4.0 R_k. It is inside turnaround, so there is no forest caveat at
  R_ta, but it extends far beyond R_k.
- **Without any switch (BASE: hot charge only, Newtonian).**
  - The charge settles at D_k 0.79-0.92 (9.4) and 1.19-1.39 (10.45). That is more than the same supply delivers as dust
    (0.30-0.35 and 0.61-0.68).
  - At 9.4 its acceleration profile lies 0.048-0.063 dex from the law. At 10.45 it lies 0.17-0.22 dex away.
  - This is a one-mass coincidence of a hot hydrostatic halo, not the law.
- **Known answers.**
  - KA-N passes, identical to VSH1's KA1.
  - KA-S passes under A2: 4.7e-12, and the node equilibrium equals the law to 2.4e-6 dex.
  - KA-E: the event identity holds to about 1e-16 of E_scale. Drift is 0.43-0.47 % against the 2 % line.
  - KA-RES passes: D_2 1.296 / 1.308 and median e 1.026 / 0.955 at N_z 200 / 400.

**Verifying the fail (A5, reported).**
- **Resolution.** MAIN at N_z 200 / 400 / 800 gives f_held 0.48-0.52, layout within 0.01 dex and pressure share
  0.68-0.74. The checkerboard is present at every N.
- **Pooled heat.** The pp arm lets three neighbouring zones pay one switch.
  - f_held rises to 0.74-0.76 and the pressure share falls to 0.18-0.25.
  - But the charge then over-concentrates: D_k 1.37-2.33 and layout 0.20-0.33 dex. It is still off the layout.
- **The DG diagnostic** deletes the residual heat at each switch. It gives the same numbers as MAIN on S1, because the
  heat comes back by compression.
- **Conclusion.** Payment per element, with pressure contact between elements, does not put the charge on the law.
  A fully held, cold charge would be on the law (KA-S, T2 uniqueness), but this model has no channel that removes the
  re-supplied heat.

## 5. MUTATE

- **M1, unpaid switch: BITES.** KA-E (i) fails: each run's switch events add 4.1-4.2 % of E_scale. 95 % of the charge
  switches with all its heat. The charge is then doubly supported and spreads out: D_k 0.28-0.50.
- **M2, dust (no heat dof): BITES.** Nothing keys, there is no hot zone, and no cell settles (p 1.5 dust, S_kin
  0.83-0.91).
- **M3, k_th x 3.** No cell outcome changes. f_held moves by at most 0.04.
  - On canonical the computed word flips, but only because one cell's f_held crosses the 0.5 line.
  - On alt it does not bite.
  - So the key threshold is not what limits the switch; payment is.

## 6. Supplies and what is fitted

- **As frozen, KA-SUP fails.** With the turnaround-exponent prescription the 1D dust never reaches CLA2's D_k.
  - D_2 is 0.35 / 0.29 at 9.4 and 0.67 / 0.56 at 10.45, for p = 1.5 / 2.0.
  - At p >= 2.5 the copied STP1 dust code breaks at its dt floor.
- **S1** is STP1's smooth infall, p = 1.5. It is ASSUMED, not calibrated.
- **S2** scales the turnaround radius by lambda, CALIBRATED on canonical D_2 (lambda 0.450 at 9.4, 0.700 at 10.45).
  - Its check fails 3 of 8: 10.45 k3 canonical +13 %, alt 9.4 k2 -13 %, alt 10.45 k2 -10.2 %.
  - S2 numbers are in section 7.
- **What is fitted, set or derived.**
  - kappa = 1/2 is FITTED (record).
  - k_th comes from each supply's BASE run by the frozen procedure; it was not tuned.
  - The zone grid and DTFAC are numerical choices (A3, A4).
  - The push and E_W are GLR1's / STP1's.
  - The heat, the switch work and the layouts are computed, not fitted.

## 7. Supply S2 (calibrated lambda; words NOT EVALUABLE; `shk1_grade_S2.out`)

S2's words are NOT EVALUABLE for two reasons. KA-SUP(S2) fails, and KA-RES fails too: median e is 1.307 / 1.153 at
N_z 200 / 400, 13 % apart. The numbers are reported because they show what the "coincidence" depends on.

- **The dust calibration does not carry over to the hot charge.** The denser sphere matches CLA2 as dust. But the hot
  charge (BASE) then piles up D_k 1.42-1.84: oversupplied.
- **Part B on S2.**
  - Heat e is 1.07-1.69 v_f^2, still 0.55-0.64 v_c^2. The ratio is the same hydrostatic one; v_c is simply higher.
  - Against DSW1's psi_A: HEAT PAYS on canonical (f_pay 0.91-0.95) and ONLY OUTSIDE r_x on alt (0.84-0.90,
    r_x 0.22-0.33 R_k).
  - With the tail: HEAT SHORT, f_pay 0.00-0.41.
  - Inside-out: pays, f_pay 0.79-1.00.
- **The residual matches here.** (gamma - 1) e_res / (v_f^2/2) is 0.88-1.17, so it reads **MATCHES IN SIZE** in all
  eight S2 cells, against -0.08 to +0.60 on S1.
  - The match appears only because the hot halo is over-concentrated, so the heat (about 0.6 v_c^2) exceeds the law's
    cost (which scales with v_f^2) by about v_f^2/2.
  - It follows the supply, not the law.
- **Part C (MAIN) on S2.**
  - Still a checkerboard: f_held 0.44-0.50, so HEAT SHORT on both footings.
  - D_k 1.60-2.16, layout 0.34-0.38 dex, pressure share 0.65-0.70.
  - The pp arm: f_held 0.72-0.74 and D_k 1.85-2.97. Two cells do not settle (S_kin 0.11-0.12).
  - M1: 96-98 % held, D_k 0.50-0.66, layout 0.03-0.11 dex. The energy identity fails. Canonical M1 is NOT EVALUABLE
    (clip 1.0 %).
  - All four DG runs were stopped at 180 s (A6). The cold held charge falls toward s = 1.

## 8. Limits and caveats

- Spherical 1D Lagrangian model; Newtonian order; Plummer baryons (b = 0.3 r_M); no cooling; no cosmological
  background after turnaround (STP1's cycloid set-up).
- The supply is 1D, so CLA2's 3D assembly is not reproduced (KA-SUP).
- The held phase keeps the internal-energy dof and shock capture, as frozen.
- The per-element switch makes a grid-scale checkerboard; the pooled arm is one alternative, and others (true heat
  conduction, mixing) were not run.
- Clusters and SE1's cross-class problem are not addressed.
- **Compute** (CPU only, nice 19):
  - Part A: about 35 min wall on up to 8 processes. The two log M_b 11.5 runs took 2,100 s.
  - Dust grids and checks: about 14 min of process time.
  - Fluid runs: S1 about 5 min, S2 about 20 min including two stopped DG runs.
  - Lean: 33 s.
  - Memory < 0.5 GB per process.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, partA_vsh1_copy.py, partA_regrade.py,
partA_* outputs and partA_states/, shk1_dust.py, shk1_fluid.py, shk1_kth.py, shk1_lambda.py, shk1_grade.py,
shk1_diag.py, run_*.sh, run_*.txt, shk1_*.out/.json, fluid_runs_S1/, fluid_runs_S2/, SHK1.lean, SHK1_MUTATE.lean,
compile*.txt, run_commands.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed. These lanes say nothing about whether the
data favour the framework over LCDM.
