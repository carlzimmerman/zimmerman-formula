# ATR1 RESULT: the held-state attractor (2026-11-23): stopped at step 0, ALREADY CLOSED

Scratch TEST lane, untracked (commit freeze until Gaia DR4): nothing added, committed, pushed or downloaded; no existing
file edited; other lanes' folders read only. The lane stopped at step 0, as the brief says to when the record already
closes the question. No criteria were frozen because nothing was graded. The one script here reproduces record
identities; its numbers are illustrations, not grades. Cold dark energy is a gravitating field component, never a
particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every statement below holds on both.

## 1. Word

**ALREADY CLOSED** (both footings). The hypothesis was: with a dissipative held state, all switched charge relaxes to
the held-energy minimum at fixed switched charge N_sw, which would be the law out to r_L (X(r_L / r_M) = N_sw), with
D = 1 inside R_k exactly whenever N_sw >= X(x_k). The record already closes it three ways, and the dissipation channel
it assumes a fourth way.

## 2. Why (file:line, repo-relative)

1. **The end state does not exist in the action as written.** The attractor's end state is a bounded static held region
   on the law (r_L is finite because N_sw is). The record shows such a region is not a static solution: a stiff exterior
   needs negative charge at the edge, and field lines that continue past the charge need the law's own tail charge
   (84-232 M_b at turnaround, against a 59.5 M_b supply).
   `closure_2026_11_22/HRE1_held_region_edge/RESULT.md:14, 16, 85-92`.
   - Dissipation adds no static states, because a sink vanishes at rest.
   - It also removes the one support HRE1 leaves open: the kinetic stress of a phase-mixed, multi-stream halo
     (`HRE1 .../RESULT.md:100-101`; `HRE2 .../RESULT.md:101-102`).
2. **With a free edge, the law is not the held-energy minimum at fixed charge.** ACT2's minimum (`closure_2026_11_21/
   ACT2_candidate_action_term/RESULT.md:31-32, 85`) is pointwise, with the edge held fixed. In the action, P is killed
   within ACT2's 0.11 pc skin (`ACT2 .../RESULT.md:59-61`), so the outermost held shell feels an extra inward force
   4 pi R_e^2 W(P_X) (`closure_2026_11_22/HRE2_falling_edge_dynamics/RESULT.md:17, 31-34`).
   - The truncated held halo peels inward at about 0.58 v_f and collapses to ACT2's solvability edge (s -> 1) within
     0.4-0.8 Gyr. This is the POST HOC reading; the frozen word there is NOT EVALUABLE (`HRE2 .../RESULT.md:14-15,
     41-58`).
   - A stationary edge needs an outlet **and** an outward momentum source (`HRE2 .../RESULT.md:81-86`). The hypothesis
     supplies only the outlet. The momentum part is unpaid on the record: `closure_2026_11_22/MDF1_mass_defect_payment/
     RESULT.md:15, 17` and `closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:27`.
   - A dissipative state descends this energy, so it moves away from the law, not toward it.
3. **Where the law out to r_L is the minimum, D = 1 still fails.** That is the field-line-tail reading, the
   GLR1 / STP1 shell harness. There a dissipative held state with a count switch has already been run
   (`closure_2026_11_22/SKE1_sink_switch_mutation_engine/ske1_report.out:799`: ENGINE WORD NOT FOUND, 0 of 60 switch x
   sink families, tagged HARNESS KA-C OPEN).
   - The held charge comes to rest on the law built around the baryons **plus** the unswitched charge still in transit:
     0.5-2.8 M_b inside x_k. The RAR is lifted +0.11 to +0.23 dex, against SLR1 H8's 0.19-0.33 M_b
     (`SKE1 .../AMENDMENTS.md:23-27`; `closure_2026_11_22/FORMAL_MECHANISM_2026_11_23.md:37-40`, Proposition 2: any
     caustic-count switch).
   - The hypothesis relaxes only switched charge, so it inherits this. In CLA4's N-body runs, 1-17 % of the charge
     inside R_k has not crossed k times (f_k 0.83-0.99, `closure_2026_11_21/CLA4_relaxation_or_physics/RESULT.md:70`).
4. **The assumed channel is not in any action on the record.** Relaxation paid into rolling dark energy:
   - STP1: NOT CONSTRUCTIBLE (payment); its sink removes 2e-15 to 4e-13 per Hubble time
     (`closure_2026_11_22/STP1_stopping_term/RESULT.md:14, 18`).
   - RAD1: NO WINDOW. A conservative Lipschitz flow has no attractor (Lean L1-L3), and identifying the sink field with
     the rolling dark energy kills the sink (`closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:16, 36, 66, 173`).
   - DEX1's exchange is an equation-level rule, not an action term, and it pays energy, not momentum.

**What the record does not close, and why it does not rescue the hypothesis.** The count is there at 9.4. DRQ1's
k-crossed shell charge in [R_k, R_zv] covers the deficit: chi_zv 0.34-0.58 at 9.4, with 9.0 flagged marginal at
0.67-1.02 (`closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:83-86, 139`). The exact N_sw / X(x_k) per run was not
computed. It would take minutes of CPU, but it cannot change the word, because the closure is structural (no end state,
and coexisting charge), not numerical.

## 3. Independent check (`atr1_step0_check.py` -> `atr1_step0_check.out`; 0.5 s CPU, about 0.1 GB, nice 19)

Reduced held energy, point-mass baryons, units G = a0 = M_b = 1. The test family holds charge Q fixed: the law inside R,
the rest of the charge as a thin held layer at R. Q is set to the law's demand at log M_b 9.4 and 10.45, z 0, k 2, on
each footing.
- sympy residuals are 0 for three checks: the balance condition is the law; the second variation is
  (1/(1-s)^2 - 1)/r^2 >= 0 (ACT2 E3); and r_L = x_k when Q = X(x_k) (RRG1 row).
- **Stiff exterior (the action):**
  - dE/dR at r_L is 0.4924 / 0.4887 (canonical 9.4 / 10.45) and 0.4931 / 0.4897 (alt). That equals the edge force
    r_L^2 w(s_L) to 1e-4 (HRE2 KA-D reproduced).
  - E falls monotonically as the held region contracts. At the solvability floor R = sqrt(Q) r_M it is 22-48 M_b v_f^2
    below the law-to-r_L state.
- **Field-line tail:** the family's minimum is at r_L (dE/dR ~ 1e-9 there), and the tail beyond r_L holds 7-12 M_b v_f^2.

So the lead's minimum exists only in the tail reading. In the action as written, a sink drives the held region away from
the law.

## 4. Files (all in this folder)

RESULT.md; atr1_step0_check.py -> atr1_step0_check.out.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
