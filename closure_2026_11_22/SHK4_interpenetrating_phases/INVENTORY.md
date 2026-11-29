# SHK4 INVENTORY: interpenetrating held and hot phases (2026-11-22 lane; started 2026-11-23T01:36:38Z UTC)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy of SHK1's / SHK3's / GLR1's, in this folder). closure_2026_11_22/deposit_v1_2/ not touched. Cold dark
energy is a gravitating field component, never a particle; the "fluid" is the clock's conserved charge. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed.

## ALREADY CLOSED?

**No.** `ls -d */SHK4*` finds nothing. A grep of the record's .md files for "two-fluid", "two fluid", "interpenetrat"
finds only: SLR2a (Mach numbers of interpenetrating cluster halos, a key screen, no dynamics), FINAL4 and QSG2
(a two-fluid LINEAR growth ODE for cosmological perturbations, not halo assembly). No lane runs the shock-paid switch
with the held charge on its own Lagrangian shell set that passes through the hot charge without pressure contact.
SHK3's RESULT.md names exactly this as untested ("A held phase that interpenetrates the hot charge (no contact) ...
was not run").

## What the record already says (read before freezing)

- **SHK1** (RESULT, FROZEN_CRITERIA, AMENDMENTS A1-A6, shk1_fluid.py, run scripts): one Lagrangian grid; held zones
  keep heat and are in pressure contact. Under A2-A4, supply S1: f_held 0.49-0.51 (checkerboard), D_k 0.93-1.69,
  layout 0.08-0.26 dex, pressure carries ~70 % of held weight; held charge re-heated by compression. S1 BASE (no
  switch) runs exist in fluid_runs_S1/ (the no-switch known answer compares with them). KA-SUP fails as frozen (S1 is
  CLA2's smooth control, dust D_2 0.35 / 0.68); S2 fails KA-SUP(S2) and KA-RES.
- **SHK3** (RESULT, FROZEN_CRITERIA, AMENDMENTS A1, shk3_fluid.py): held zones heat-free (faithful to the action) but
  in pressure contact: crushed during infall, every MAIN run stops on a zone inversion at t/t0 0.012-0.022 with
  f_held 0.01-0.13. C1 (= SHK1) reproduced bit for bit. MAIN runs exist in runs_S1/ (the C-contact control compares
  with them).
- **GLR1** (glr1_shells.py, RESULT): held fluid = shells with push A = s/(1 - s), s = Q_held(<r)/r^2 (units
  G = a0 = 1), gravity from everything; shells re-sorted every step; s clipped at 0.999999 and the clip counted;
  static balance is the law and unique (D4/T2).
- **STP1**: shells re-sorted every step; clip at 0.999999; > 1 % of held shell-steps clipped = NOT EVALUABLE.
- **RAD1**: reaching a static state needs an energy outlet or phase mixing. **SHK2**: cooling starves payment.
- **SHP1** (fable52_push/SHP1_cold_component_shape): a hot halo on top of the law is excluded (shape measurement);
  this lane reports the hot share inside R_k, it does not re-grade SHP1.

## What is new here

Two components on separate Lagrangian sets that interact only through gravity and through switch events:
(H) SHK1's hot charge (pressure, q, heat, entropy key), (P) GLR1's held shells (push from enclosed HELD charge, no
pressure, no heat). A switched hot zone leaves the hot grid: its mass and momentum become two held half-shells at its
two edge nodes (exact in kinetic and potential energy), and the hot neighbours fill the vacated volume by free
expansion (heat unchanged). Held shells cross hot zones freely.

Load at start: load average ~4-8 on 16 cores (other sessions). Results must not depend on it: caps are step counts.
