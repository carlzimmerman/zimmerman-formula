# SHK3 INVENTORY: shock-paid switch with a heat-free held phase (2026-11-22, started 2026-11-23T01:12:39Z UTC)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy of SHK1's, in this folder). Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed.

## ALREADY CLOSED?

**No.** `ls -d */SHK3*` finds nothing; no lane folder or .md in the record runs the shock-paid switch with a held phase
that carries no internal energy and no thermal pressure. The only hit for "held phase keeps" is SHK1's own RESULT.md,
which lists that choice as a limit ("The held phase keeps the internal-energy dof and shock capture, as frozen").
SHK2 (cooling) kept SHK1's held phase with heat and cooled all charge; RAD1 used a slow sink field; neither removes the
held phase's heat dof.

## What the record already says (read in full or in the relevant parts before freezing)

- **SHK1** (closure_2026_11_22/SHK1_shock_heat_pays_switch): RESULT.md, FROZEN_CRITERIA.md, AMENDMENTS.md (A1-A6),
  run_commands.txt, shk1_fluid.py, shk1_grade.py, shk1_kth.py, run_S1_*.sh. Model: 1D spherical Lagrangian, Plummer
  baryons b 0.3, STP1 cycloid supply; held phase = GLR1's push in STP1's node form; switch keyed on entropy K >= k_th
  (k_th = 0.5 x charge-weighted 2nd percentile of K inside R_sh of the BASE run), paid exactly from the element's own
  heat (event identity to ~1e-16). Under A3/A4 (equal-mass zones, DTFAC 0.25), supply S1 (p 1.5, uncalibrated):
  MAIN f_held 0.49-0.51 (checkerboard), D_k 0.93-1.69, layout 0.08-0.26 dex, pressure share of held weight 0.70-0.74,
  held charge re-heated to 0.55-0.85 v_f^2 by its hot neighbours. KA-SUP fails as frozen (S1 is CLA2's smooth control,
  not its 3D supply); S2 (calibrated lambda) fails KA-SUP(S2) 3 of 8 and KA-RES. Runs take 5-30 s each. SHK1 S1 MAIN
  npz/json files exist in fluid_runs_S1/ (the C1 known answer compares with them).
- **SHK1's frozen choice versus the action.** v3s (closure_2026_11_06/EQUATIONS_IN_ORDER.md section 1): P is an
  independent spatial covector with no time-derivative term. GLR1 (closure_2026_11_21/GLR1_held_charge_gas_loss_response,
  RESULT.md D1-D5): the held fluid has v = grad phi, Euler D_t v = -grad(h + Phi), push A = a0 s/(1 - s),
  s = G Q(<r)/(r^2 a0), static balance is the law and unique (D4), stable and ordered (D5). No thermal pressure and no
  heat dof appear in the held sector.
- **SHK2** (cooling): cooling strong enough to matter starves the payment (f_held 0.32-0.37); weak cooling = SHK1; the
  cluster-like 11.5 cell stands on the law at no point; several runs hit a WALL-CLOCK cap (machine-load dependent: the
  defect this lane avoids by capping on step count only).
- **RAD1** Part 0: a static state needs an energy outlet or phase mixing; counting arrival heat, the held law is lower
  in energy by ~0.35 v_f^2 per unit held charge (downhill) without the held tail, uphill with it.
- **STP1**: no action term with a dark-energy scalar pays the switch through the field equations (NOT CONSTRUCTIBLE
  (payment)); the switch payment here is SHK1's phenomenological event, not derived.
- **DSW1**: psi_A = Int_r^{R_k} s/(1 - s) dr' (cost reading used by SHK1 Part B; not re-graded here).
- **RRG1** rrg1_budget.json has z 0 rows at log M_b 9.4, 10.45 and 11.5 (k 2, 3) on both footings: the cluster-mass
  cell uses the 11.5 rows.

## What is new here

Only the held phase changes: once a zone switches it carries e = 0 and no thermal pressure for the rest of the run;
artificial-viscosity heat that would arise in a held zone, and the residual heat left at the switch event, are moved
to the nearest unheld zones (energy ledger); the hot neighbours' pressure acts on held zones through the shared nodes.
Everything else (supply, key, payment, step rule, grading lines) is SHK1's.

Load at start: load average ~17 on 16 cores (other sessions). Results must not depend on it: caps are step counts.
