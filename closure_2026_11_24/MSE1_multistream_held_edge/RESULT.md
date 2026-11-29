# MSE1 RESULT: a multi-stream held edge (2026-11-24)

Scratch lane, untracked (commit freeze until Gaia DR4). Nothing committed or pushed. Nothing downloaded. No existing file
edited; KRR1 not touched. Criteria `FROZEN_CRITERIA.md`, sha256
a7d9fa2a5e98cca28dccac30090f4fc50696e05b9dc887e5b644b873fc176891, frozen 2026-11-24T21:44:23Z (UTC), after INVENTORY.md
and before any script or number. Not blind (disclosed). Amendments: A0 (counter fix after a one-cell smoke run,
disclosed), A1 and A2 POST HOC. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Every word is the same on both footings.

## 1. Words

| question | word (canonical = alt) |
|---|---|
| **Lane (the record's own stream supply, arm M)** | **DOES NOT BALANCE**: 6/6 cells per footing. Streams converting at the edge supply 0.13-0.25 of the tension's momentum; the held halo reaches the solvability edge at 0.13-0.27 Gyr |
| Analytic, record's supply | **DOES NOT BALANCE ON THE RECORD'S SUPPLY**: Lambda = 4.1-7.7 (canonical) / 4.3-8.1 (alt) |
| Energy | **ENERGY NEEDS AN OUTLET**: any balancing inelastic conversion dissipates D >= T^2/(2 Phi) > 0 per unit area (sympy, Lean M4). The action has no outlet |
| Tuned to balance (arm T), as frozen | **DOES NOT BALANCE** 6/6. Pi_sup 0.84-0.87. The edge runs out to 1.75-1.84 R_k. The solvability edge is reached at 0.40-0.82 Gyr |
| Arm T, POST HOC (A1) | still not stationary: DOES NOT BALANCE 4, EDGE RUNS OUT 2 per footing. The edge reaches 1.9-4.2 R_k and the layout is 0.09-0.16 dex off the law |
| Sticking with the energy removed (TG, diagnostic) | DOES NOT BALANCE (alt: 2 cells, 1 NOT EVALUABLE). D_k 1.40-1.45. Removed energy is 1.05-1.17 M_b v_f^2 per t_unit |
| MUTATE (on T, k 2) | MI (inflow-only) **BITES** (Pi_sup -0.50, t_se 0.23-0.36 Gyr); MD (momentum deleted, reading O as written) **BITES** (Pi_sup 0); MF (flux x 0.1) **BITES** (Pi_sup 0.10, t_se 0.15-0.23 Gyr). sympy twin and Lean twin fail as they must |
| Known answers | KA0 no streams -> HRE2's collapse 12/12, t_se within 0.2-1.5 % of HRE2: PASS. KAS edge force off -> static law, 4e-12: PASS. KA-L momentum ledger 2.6e-16: PASS. KA-E: PASS in every graded arm (max 8.4e-4); one TG diagnostic cell is at 1.03e-3 (A2). KA-R (TR vs T): PASS |

Hand estimates vs outcome:
- Lambda in [3, 10]: estimated 80 %; it came out in range.
- M DOES NOT BALANCE: estimated 85 %; it came out that way.
- T: I estimated EDGE HELD at 55 %, and it was not held. I gave T's actual word 30 %.
- MUTATE bites: each estimated 85-90 %; all three bit.
- KA0, KAS, KA-L: estimated PASS; all passed.

## 2. The momentum balance (mse1_derive.out, all residuals 0; MSE1.lean M1-M6 exit 0, twin fails)

- **Stationary edge.** An edge layer fed by converting streams obeys m dV/dt = Sum Phi_j (v_j - V) - T. A stationary
  edge needs Sum Phi_j (v_j - V) = T, the tension W(P_X) per unit area.
- **Inward conversion cannot balance.** Inflowing converters push inward, the wrong sign. Deleted momentum (reading O as
  written) gives 0. Only streams converting while moving outward can push the edge out.
- **Required flux.** Sticking needs Phi_out >= T/v_max. If the element keeps its energy and rebounds, half of that
  suffices.
- **Required vs available.** The total edge force F_T = R_k^2 w(s_X) is 0.48-0.49 in units of M_b a0, at stream speed
  v_k = 2.18-2.31 v_f. The supply that keeps the law, Qdot_law = Q_law' Rdot_k, gives these fractions of the need:

  | conversion | canonical | alt |
  |---|---|---|
  | sticking | 0.13-0.24 | 0.12-0.23 |
  | elastic | 0.26-0.49 | 0.25-0.46 |

- **Fraction of the flux that must convert outward.**
  - On the record's flux: 1.65-3.17 (canonical) / 1.74-3.33 (alt) of the inbound passes, against at most 1/k possible.
    So it is impossible.
  - On HRE1's upper-bound stream flux: 4.2-9.0 % (canonical) / 4.6-10.0 % (alt), and half that if elastic.
- **Mass cost.** A balancing conversion converts Lambda = 4-8 times the law's growth of held charge. Two things can
  happen:
  - D_k climbs by 0.21-0.46 per Gyr.
  - Or the edge runs outward at V_e = 18-66 km/s, against Rdot_k = 2-13 km/s.

  Either way the edge does not stay near R_k on the law.
- **Energy (the outlet).** Sticking at V = 0 must get rid of P_out = F_T v_k/2, which is 0.53-0.56 M_b v_f^2 per
  t_unit. That is 1.9e34 to 1.0e37 W, depending on the cell.
  - If the energy is kept as held motion, it fills PMX1's tolerance (f_osc,max 0.57-0.58) in 0.22-0.49 Gyr.
  - Nothing in the action removes it, so NOGO1 C3's missing outlet is needed here too.

## 3. Simulation (mse1_grade.out)

The set-up is HRE2's held shells in reading (H), plus collisionless radial stream shells that convert at the edge and
keep their momentum in the held phase.

- **M (the record's supply, f = 1/k).**
  - Converted momentum delivered is Pi_sup = 0.13-0.25 of the tension impulse. That matches the analytic 1/Lambda.
  - The halo reaches the solvability edge at 0.13-0.27 Gyr. That is earlier than with no streams at all (0.42-0.82 Gyr).
  - The trigger is converted elements that bounce off the edge tension and fall through the pressureless held body to
    the centre (A1 diagnostic).
- **T (tuned to the sticking requirement).**
  - The original held body is held: its R_90 stays at 0.80-0.82 x_k until t_se. With no streams it falls to 0.25-0.40.
  - So momentum supplied at the needed rate does stop the bulk falling.
  - But the converted charge coasts outward through the held body, because held charge has no pressure and is
    force-free on the law. The edge runs to 1.75-1.84 R_k, and the layout is 0.10-0.13 dex off the law.
  - A converted element still reaches the central solvability edge at 0.40-0.82 Gyr.
  - POST HOC (A1): with that plunge blocked, 4 of 6 cells per footing still reach the solvability edge by 0.47-1.55 Gyr.
    The other two run out to 2.5-3.4 R_k. No cell is stationary near R_k.
- **TG (stick, energy removed by hand as the outlet).**
  - The edge falls slowly at first: 0.97 R_k at 0.18 Gyr, against 0.81 with no streams.
  - As it falls the tension grows (F_T ~ S^2/R^2), and the edge collapses at 0.79-1.19 Gyr.
  - D_k overfills to 1.40-1.45. The outlet had to remove about 2 x F_T0 v_k/2.
- **TH (half flux, the elastic requirement).** DOES NOT BALANCE, t_se 0.24-0.37 Gyr.
- **No arm, cell or footing gives a stationary edge near R_k on the law.**

## 4. Said plainly

- **On the record's own stream population, the edge does not balance.** Converting streams supply about 1/4 to 1/8 of
  the momentum the edge tension takes.
- **Supplying enough momentum does not give a stationary halo either.**
  - Converting outward 4-10 % of an upper-bound stream flux stops the bulk from falling.
  - But it over-fills the held charge 4-8 fold, or drives the edge outward.
  - It has to dispose of about F_T v_k/2 of kinetic energy, which the action has no outlet for.
  - If the energy is kept, it goes into held charge that falls to the solvability edge.
- **So a multi-stream edge moves NOGO1's open item to the same two missing pieces HRE2 named:** an outward momentum
  source of the right size and an energy outlet. Converting streams can supply the momentum only by adding mass and
  energy that the law cannot hold.

## 5. Limits and caveats

- **Model.** Newtonian, spherical, radial orbits, point-like Plummer baryons, fixed central charge, and the held-shell
  convention of HRE2: reading (H), shells interpenetrate.
- **Not covered.** Non-radial orbits, which would add pressure, and non-spherical edges.
- **Streams.** They are calibrated by bookkeeping: S_law's k inbound passes per element, and the tuned flux. They are
  not drawn from CLA2's 3D runs.
- **A1 is POST HOC.** The A1 readings are reported, not graded.
- **What this lane does not do.** It does not grade rule 5 as bookkeeping and changes no row. It never says the data
  favour the framework over LCDM.
- **Standing caveats.** Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
- **Compute.** About 7 min wall in all, <= 4 processes, < 0.1 GB each. Deterministic: a re-run of MI is identical apart
  from timing.

Files: see run_commands.txt (scripts, .out/.json, Lean, compile logs, AMENDMENTS.md).
