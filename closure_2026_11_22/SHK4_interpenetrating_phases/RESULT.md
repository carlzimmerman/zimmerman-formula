# SHK4 RESULT: interpenetrating held and hot phases (2026-11-22 lane; run 2026-11-23 UTC)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (scripts are modified
copies of SHK1's / SHK3's, in this folder); deposit_v1_2 not touched. Criteria `FROZEN_CRITERIA.md`, sha256
c98fe3fc63823b3d88975a80656dafa1ea4c13d6bbc85a899752747c23dcad01, frozen 2026-11-23T01:37:46Z (UTC), after
INVENTORY.md and before any physics script or number. Amendments (`AMENDMENTS.md`): A0 a process note (progress
printing), A1 POST HOC diagnostics, A2 POST HOC process (a grader fix before the final grade); no word changes. Cold dark energy is a gravitating field component, never a
particle; the "fluid" is the clock's conserved charge. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2,
never pooled. Units v_f^2 = sqrt(G M_b a0).

## 1. Words

| reading | canonical | alt |
|---|---|---|
| **Lane, as frozen (S1, primary)** | **NOT EVALUABLE** (every MAIN run stops at the 4e6-step cap; clip 2.5-17 %) | **NOT EVALUABLE** (same; clip 9-18 %) |
| Dwarf end (9.4) | NOT EVALUABLE | NOT EVALUABLE |
| N_z 200 | NOT EVALUABLE | NOT EVALUABLE |
| Cluster cell 11.5 (reported) | NOT EVALUABLE | NOT EVALUABLE |
| S2 (reported) | NOT EVALUABLE (step cap; clip 15-19 %) | NOT EVALUABLE (step cap; clip 2-16 %) |
| ALREADY CLOSED? | no | no |
| Known answers | KA-N, KA-S, KA-G, KA-B (BASE = SHK1 bit for bit), KA-RES, KA-CTRL, KA-E: all PASS | same |
| C-contact (= SHK3) / C-SHK1 | reproduced bit for bit: zone inverted at t/t0 0.014-0.022 / SHK1's MAIN | same |
| MUTATE MU / MP / MA | BITES / BITES (on stopped states, weak) / BITES | BITES / BITES (same caveat) / BITES |

**Plainly.** Taking the held charge out of pressure contact removes SHK3's crushing, but the lane still cannot reach
t0, for a new reason: the held charge's own solvability edge.
- **What happens.** The first switches come at t/t0 ~ 0.008, inside-out, as before. The new held shells feel no
  pressure, so they fall through the hot charge to the centre. There the innermost held shell has only its own charge
  below its outer face: s_a = m/r^2 reaches 1 at r = sqrt(m) ~ 0.3. Gravity from baryons, hot charge and the shell's
  own half wins over the capped push, and the shell passes the edge.
- **In 5 of 6 S1 MAIN runs at N_z 400 (and 3 of 6 at N_z 200) a held half-shell sits past its edge at the
  reflection floor r = 1e-3** (s_a ~ 9e4; 156,000-213,000 reflections per run). The time step collapses to 1-2e-6,
  and those runs reach only t/t0 0.021-0.048 in 4,000,000 steps. Canonical 10.45 avoids the floor (innermost shell at r = 0.33, s_a 0.86) but still has
  s_a > 1 on its third shell and reaches t/t0 0.196.
- **Clip fraction 2.5-18 %** of held shell-steps (frozen line 1 %), so the frozen word is NOT EVALUABLE even before
  the step cap.
- **It is not resolution noise in the direction that would rescue it.** With heavier shells (N_z 200) the clip is
  worse at 9.4 (0.22-0.24 vs 0.11). With lighter shells it falls, but a lone lumped shell at the centre always meets
  m/r^2 = 1. A held core resolved finely enough would need shell masses well below ~0.01 M_b (N_z >~ 4,000; a rough hand estimate), not run.
- **No dissipation in the held phase.** Where it runs longest, the held charge does not settle: S_kin,held
  0.25 (canonical 10.45, t/t0 0.2) and 0.33-0.39 at N_z 200 (t/t0 0.36-0.5). The shells oscillate radially; nothing
  removes their kinetic energy (RAD1's point: static needs an outlet or mixing).

## 2. What the stopped states show (S1, N_z 400; not graded, runs stopped early)

| cell | t/t0 at stop | events | f_held k2 / k3 | D_k k2 / k3 | layout (dex) | S_kin held / hot | held balance | hot / Q_law k2 | keyed, unswitched: share / heat:cost |
|---|---|---|---|---|---|---|---|---|---|
| canonical 9.4 | 0.026 | 8 | 0.08 / 0.14 | 0.83 / 0.63 | 0.16 | 0.15 / 0.47-0.72 | 0.42-0.48 | 0.76 | 0.06-0.11 / 0.44 |
| canonical 10.45 | 0.196 | 43 | 0.58 / 0.61 | 0.97 / 1.20 | 0.24 | 0.25 / 0.24-0.31 | 0.09 | 0.41 | 0.37 / 0.35 |
| alt 9.4 | 0.025 | 8 | 0.08 / 0.13 | 0.81 / 0.61 | 0.20 | 0.16 / 0.51-0.77 | 0.48-0.49 | 0.75 | 0.05-0.08 / 0.42 |
| alt 10.45 | 0.036 | 9 | 0.13 / 0.20 | 0.80 / 0.69 | 0.13-0.14 | 0.10 / 0.29-0.42 | 0.25-0.45 | 0.69 | 0.13-0.20 / 0.60 |
| canonical 11.5 | 0.044 | 9 | 0.15 / 0.20 | 1.14 / 1.05 | 0.15-0.19 | 0.13-0.16 / 0.27-0.31 | 0.11 | 0.97 | 0.21-0.29 / 0.46 |
| alt 11.5 | 0.039 | 9 | 0.14 / 0.19 | 1.12 / 0.99 | 0.09-0.15 | 0.08-0.13 / 0.29-0.38 | 0.11-0.12 | 0.97 | 0.16-0.23 / 0.43 |

- Held balance = median |push - gravity| / gravity over held shells in [0.1, 1] R_k (reported).
- **No checkerboard** (by construction: switched charge leaves the hot grid). But payment still runs short: the keyed
  hot charge that has not switched holds only 0.35-0.60 of its exact cost.
- **The furthest-run cell (canonical 10.45, t/t0 0.196)**: 58-61 % of the charge inside R_k is held, its own static
  balance is good (residual 0.09), but it sits too deep (held half-mass radius 0.21-0.27 R_k) and the layout is
  0.24 dex off the law. A hot share of 39-42 % remains inside R_k (0.41-0.47 of Q_law): a hot halo on top of held
  charge, which is what SHP1 excludes.
- The N_z 200 runs that avoid the floor go further: canonical 10.45 (t/t0 0.36) f_held 0.60-0.63, D_k 1.35-1.57,
  layout 0.27 dex, S_kin,held 0.33; canonical / alt 11.5 (t/t0 0.50 / 0.51) f_held 0.57-0.63, D_k 2.06-2.50, layout
  0.34-0.36 dex, S_kin,held 0.33-0.39, hot charge 0.81-1.04 of Q_law. Over-concentrated and unsettled, as far as it goes.
- Energy: event identity 0 to 4e-18 of E_scale; drift 0.2-0.8 % (line 2 %); ledger exact; re-mesh energy
  0.5-5 % of the switch work (put back as heat; U_res -0.002 to -0.005 where heat could not absorb it).

## 3. Controls and MUTATE (S1, N_z 400)

- **KA-CTRL.** C-contact (SHK3's rule) reproduces SHK3 exactly: zone inverted at t/t0 0.022 / 0.014 / 0.020 / 0.020
  after 9 / 4 / 9 / 6 switches. C-SHK1 reproduces SHK1's MAIN bit for bit.
- **MU (unpaid): BITES** on both footings. The event identity fails by 1.8e-3 to 6.6e-3 of E_scale. Unpaid,
  canonical 10.45 switches 98-99 % of the charge inside R_k and lands near the law's layout at its stop (0.03-0.06
  dex) but short (D_k 0.60-0.69) and unsettled (S_kin,held 0.27-0.29). Free switching is not the model; the payment is.
- **MP (held shells feel the hot pressure, no reaction).** Canonical: BITES, but only because the 10.45 cells' D_k
  band outcome differs at different stop times (both runs stopped early); weak. Alt: BITES the same weak way (one 10.45 cell's D_k band outcome). MP's held shells are pushed around by the hot
  pressure: held balance residual 0.58-0.68 against MAIN's 0.09-0.49, S_kin,held 0.19-0.37.
- **MA (push off): BITES** on both footings. Held half-mass radius falls to 0.07-0.31 x MAIN's on canonical and
  0.46-0.93 on alt, S_kin,held 0.20-0.30 in every cell; all held shells pile at the reflection floor (196,000-228,000
  reflections). Energy drift 4-12 % (shells at r ~ 1e-3), reported only.

## 4. Supplies and S2

- **S1** (declared primary) is STP1's uncalibrated 1D smooth infall, p 1.5 (CLA2's smooth control, dust D_2 0.35 /
  0.68). KA-SUP is a known limitation, reported, not gated.
- **S2** (reported; KA-SUP(S2) and KA-RES(S2) failed in SHK1): every MAIN run also stops at the step cap. Three of four runs have a held half-shell
  at the floor (clip 15-19 %, t/t0 0.042-0.046, f_held 0.03-0.16). Alt 10.45 avoids the floor and reaches t/t0 0.295:
  f_held 0.54-0.56, D_k 1.17-1.45, layout 0.31 dex, S_kin,held 0.28, hot share 0.44-0.46. Same picture as S1:
  over-concentrated, unsettled, a hot halo remains.

## 5. What is set by hand, and limits

- **Set by hand:** the transfer into two half-shells at the zone's edge nodes; the free-expansion re-mesh and putting
  its energy change back as heat in the two neighbours; residual heat half to each neighbour; zone 0 never switches;
  the reflection floor r = 1e-3; the s clip 0.999999; SHK1's key, k_th rule (values identical to SHK1/SHK3), payment
  from the element's own heat, equal-mass zones, DTFAC 0.25 and step rule; the 4e6-step cap (every MAIN run hit it).
- **Model.** 1D spherical Newtonian; Plummer baryons; no cooling; the held charge is lumped into point shells of
  mass 1/(2 N_z) of the supply, which cannot represent the held core near s = 1 (A1). A held phase with internal
  dissipation, a finer or smoothed held core, or a different edge treatment was not run.
- **Not decided here:** whether the action allows held charge past its solvability edge, or what happens there.
  This lane only shows that in this model the edge is reached before t0, and that the held phase, having no
  dissipation, does not settle by t/t0 0.2-0.5.
- **Caveats.** kappa = 1/2 is FITTED; not theory closed. Cold dark energy is a gravitating field component, never a
  particle. Adopts nothing. Nothing committed. This lane says nothing about whether the data favour the framework over
  LCDM.
- **Compute.** CPU only, nice 19, <= 6 processes, < 0.2 GB per process. BASE + KA + controls ~2.5 min; 33 arm runs
  of 4e6 steps (MAIN N_z 400 and 200, MU, MP, MA, S2), 600-1060 s each, 86 min wall on six
  chains; lane wall 01:36-03:12 UTC, about 96 min. See run_commands.txt.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, shk4_fluid.py, shk4_kth.py, shk4_grade.py,
shk4_diag.py, shk4_contact_copy.py (unmodified copy of SHK3's shk3_fluid.py), run_*.sh, run_*.txt, shk4_*.out/.json,
runs_S1/, runs_S2/, runs_ctrl/, run_commands.txt.
