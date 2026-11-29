# SHK3 RESULT: shock-paid switch with a heat-free held phase (2026-11-23 UTC)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (every script is a
modified copy of SHK1's, in this folder). Criteria `FROZEN_CRITERIA.md`, sha256
46f47de043b9f2f8fce02daf75682324ca48cdc0087d8d0306caf5b7952eea83, frozen 2026-11-23T01:13:46Z, after INVENTORY.md and
before any physics script or number. One amendment, A1, POST HOC (diagnostics only; written after they ran). Cold dark
energy is a gravitating field component, never a particle; the "fluid" is the clock's conserved charge. Footings
canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Units v_f^2 = sqrt(G M_b a0).

## 1. Words

| reading | canonical | alt |
|---|---|---|
| **Lane, as frozen (S1, primary)** | **NOT EVALUABLE** (every MAIN run stops: zone inverted) | **NOT EVALUABLE** |
| Dwarf end (9.4) | NOT EVALUABLE | NOT EVALUABLE |
| N_z 200 | NOT EVALUABLE (same stop) | NOT EVALUABLE |
| Cluster cell 11.5 (reported) | NOT EVALUABLE (stops at t/t0 0.012) | NOT EVALUABLE |
| S2 (reported) | NOT EVALUABLE (stops at t/t0 0.012) | NOT EVALUABLE (0.012-0.016) |
| Known answers | KA-N, KA-S, KA-C1 (C1 = SHK1, max rel. diff. 0), KA-RES, KA-E (i)-(iv): all PASS | same |
| C1 (held keeps heat = SHK1) | HALF SWITCH PERSISTS | HALF SWITCH PERSISTS |
| C2 (no switch) | HALF SWITCH PERSISTS (f_held 0) | same |
| MUTATE MA / MU / MD | BITES / BITES / BITES | BITES / BITES / BITES |
| ALREADY CLOSED? | no | no |

**Plainly.** The not-evaluable word here is a physical result, not a missing check.
- **A heat-free held phase cannot sit inside a hot halo in this model.** The first zones switch inside-out at
  t/t0 = 0.006. Once a held zone has no pressure, its hot neighbours crush it.
  - Held zones go 100-300 times denser than the hot charge around them, and up to 1e5-1e16 at 11.5.
  - Some held zones reach zero width; the run stops on a zone inversion at t/t0 = 0.012-0.022.
  - At stop only 2-9 of 400 zones have switched (f_held 0.01-0.13 inside R_k), against about 0.5 in SHK1.
- **The held core is pushed to the solvability edge.** About 73 M_b of hot charge sits on it. At the innermost held
  node s is 0.985-0.998, and 25-91 at 11.5, which is past the edge. The clip fraction is 0.14-0.47.
  - On the outermost held node, the hot pressure pushing inward exceeds the push outward in 5 of 6 cells: 0.17-4.9
    against 0.06-3.0 (units a0).
- **So the answers to the three questions are:**
  - More charge does not switch. Less does, before the run breaks.
  - The held charge stays exactly cold (0 heat, ledger exact). It does so by being crushed, not by being held up.
  - The halo does not reach t0, so it lands nowhere.
- **Where SHK1's held heat came from.** MD keeps the viscous (compression) heat in held zones and gives them pressure.
  It reproduces SHK1: f_held 0.50-0.53, layout 0.09-0.26 dex, pressure share 0.72-0.75.
  - So the heat SHK1's held charge carried was compression heat from its hot neighbours.
  - That same pressure is what kept SHK1's held zones from being crushed.
  - Remove it, as the action requires, and the per-element switch inside a hot halo breaks.

## 2. Verifying the fail (A1, POST HOC, reported)

- **Not a time-step artifact.** With every dt limit 5x smaller (DTFAC 0.05), the same four cells invert at
  t/t0 0.017-0.022, after 5-9 switches. Energy drift falls to 4.8e-4, but nothing else moves.
- **Not a resolution artifact.** At N_z 200 they invert at t/t0 0.022-0.050.
- **Not a ledger error.** The event identity holds to 1e-19 to 1e-20 of E_scale. The routing ledger closes to
  1e-15. Held heat is exactly 0 at every step. Drift is 0.42-0.48 % against the 2 % line.
- **Not a coding change elsewhere.** C1 and BASE reproduce SHK1's final states bit for bit (8 runs, r, v, e, H).
- **Per cell at the stop (S1, N_z 400).**

| cell | t/t0 at stop | switches | f_held k2 / k3 | S_kin | D_k k2 / k3 | outer held node: hot P in vs push out |
|---|---|---|---|---|---|---|
| canonical 9.4 | 0.022 | 9 | 0.07 / 0.13 | 0.6-0.9 | 1.10 / 0.79 | 0.27 vs 0.15 |
| canonical 10.45 | 0.014 | 4 | 0.01 / 0.03 | 1.0-1.2 | 3.62 / 2.37 | 1.73 vs 3.04 |
| alt 9.4 | 0.020 | 9 | 0.06 / 0.11 | 0.7-1.0 | 1.18 / 0.82 | 0.17 vs 0.06 |
| alt 10.45 | 0.020 | 6 | 0.04 / 0.07 | 0.7-1.0 | 1.76 / 1.23 | 2.75 vs 1.49 |
| canonical 11.5 | 0.012 | 2 | 0.005 / 0.011 | 1.1-1.3 | 7.26 / 4.70 | 4.88 vs 1.15 |
| alt 11.5 | 0.012 | 3 | 0.008 / 0.016 | 1.2-1.3 | 6.81 / 4.39 | 3.50 vs 2.09 |

- These are not settled halos: the stop is during infall, at 1-2 % of t0. So layout and D_k at the stop are not
  graded readings.
- **Contact share (graded T2).** It is defined at only two cells at the stop: 0.30 (canonical 9.4 k3) and 0.00
  (alt 9.4). This is not meaningful during infall.

## 3. Controls and MUTATE (S1, N_z 400, at t0)

- **C1 = SHK1 (MA).** f_held 0.49-0.51, a checkerboard (alternation 0.94-0.99), D_k 0.93-1.69, layout 0.08-0.26 dex,
  thermal pressure share 0.70-0.74, held heat 0.39-0.56 v_f^2. BITES: every cell outcome differs from MAIN, and C1's
  held charge is hot.
- **C2 (BASE).** No switch. The numbers are SHK1's BASE.
- **MU (unpaid).** 97 % switches and all the heat is moved out. The event identity fails by 0.36-0.40 E_scale in
  every run: BITES. The cold all-held charge spreads (D_k 0.12-0.24, layout 0.06-0.34 dex), and canonical 9.4 inverts.
- **MD (viscous heat dumped into held zones).** Held-cold fails in every run (max held e 1.07-1.31): BITES. The outcome
  is SHK1's (above).
- **Cluster 11.5, C1.** Settles but off the law: D_k 2.09-2.49, layout 0.35-0.38 dex, f_held 0.48-0.50.
- **S2, C1.** f_held 0.44-0.50, D_k 1.60-2.16, layout 0.34-0.38 dex. KA-SUP(S2) and KA-RES(S2) failed in SHK1, so these
  are reported only.

## 4. What is set by hand, and limits

- **Set by hand:**
  - the routing rule R: heat leaving a held zone goes half to the nearest unheld zone below and half to the nearest
    above;
  - held zones keep artificial viscosity q in the momentum equation, with its heat moved out;
  - SHK1's per-element payment, entropy key (k_th by SHK1's frozen rule; identical values), equal-mass zones, DTFAC 0.25
    and step rule;
  - the 4e6-step cap. No run reached it, so no result depends on the cap or on machine load.
- **Supply.** S1 is STP1's uncalibrated 1D smooth infall (p 1.5). It is CLA2's smooth control, not its 3D supply.
  This is a known limitation, declared and not gated.
- **Model.** 1D spherical Lagrangian zones force contact between phases. Every zone is either fully held or fully hot.
  - A held phase that interpenetrates the hot charge (no contact), or held charge collected into contiguous regions
    rather than switched per element, was not run.
  - This lane does not test whether the action allows either.
- No cooling. Newtonian order. Plummer baryons.
- **Caveats.** kappa = 1/2 is FITTED; not theory closed. Cold dark energy is a gravitating field component, never a
  particle. Adopts nothing. Nothing committed. This lane says nothing about whether the data favour the framework over
  LCDM.
- **Compute.** About 7 min wall in all (BASE 65 s of process time, the arms 309 s wall on 6 processes, A1 39 s),
  CPU only, nice 19, < 0.2 GB per process.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, shk3_fluid.py, shk3_kth.py, shk3_grade.py,
shk3_diag.py, run_*.sh, run_*.txt, shk3_*.out/.json, runs_S1/, runs_S2/, runs_A1_dtfac005/, run_commands.txt.
