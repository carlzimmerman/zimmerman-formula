# RAD1 inventory: prior sink, radiation and stopping attempts on the record

2026-11-22 (started 20:28 UTC). Scratch lane, untracked (commit freeze until Gaia DR4). Read-only survey written
before FROZEN_CRITERIA.md and before any script or number of this lane. No number here is new; every number is quoted
from the file named. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Paths are relative to the repo root.

## A. Radiation and field sinks (the class RAD1 belongs to)

| id | what | where | verdict on the record |
|---|---|---|---|
| STP1 C-C | a0 -> a0 exp(beta Theta psi) in W, psi a scalar propagating at **c**; monopole radiation dE/dt = -2 G beta^2 Sdot^2 / c^5 | closure_2026_11_22/STP1_stopping_term/RESULT.md:21, :54-60 | healthy up to beta_max = 253 / 250 (cosmic a0 drift; local bound 3e4-2e5); sink 2e-15 to 4e-13 of the held oscillation energy per Hubble time; "no window" because static distortion and sink both scale as beta^2, ratio ~ (T_dyn/t_H)(c/v). NEITHER PAYS NOR STOPS. Only c_psi = c was tried |
| STP1 T3 | second variation of (delta P, delta psi) about the law, local check at s in {0.05, 0.5, 0.95} and k in {1/R_k, 1/(11 R_k)} | STP1 stp1_numbers.py, RESULT.md:68 | min det/(W_pp grad) 0.9969 / 0.9956 at beta = 253 / 250 (a deficit that grows as beta^2) |
| DSW1 NG-L | what a per-element counter needs | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:63-70, :72-80 | the named escape: per-element memory plus "an escaping radiation continuum, a further field, that takes at least about 1.3 v_f^2 per unit charge at the switch" |
| front_dynamics FD-02 | leading slow monopole radiation of a front traversal | front_dynamics_2026_10_25/STATUS.md:27-28 | 1.48e-12 Eunit, radiation / release 4.7e-13 (negligible) |
| C8 instantaneous | the khronon itself at beta = eta = 0 | covariant_push_2026_10_22/C8_instantaneous/README.md:48-51 | no propagating non-tensor mode, so no monopole or dipole radiation channel in the adopted clock |
| gravitational Cherenkov | subluminal cones coupled to matter | FINDINGS.md:24-31 | shortened cones open a Cherenkov channel; it caps that record's kappa at about 1.6e-6 (provisional). Relevant here only if ordinary matter sources psi |

## B. Exchanges with dark energy or the vacuum (where a sink's energy could go)

| id | what | where | verdict |
|---|---|---|---|
| DEX1 (i) | rho_DE or a DE scalar inside mu_K or W at the step | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:12 | NOT CONSTRUCTIBLE (psi takes no share of the step) |
| DEX1 (ii-a) | exchange with a pure vacuum, Vdot = -q | DEX1 RESULT.md:13, :58-63 | EXISTS BUT BREAKS THE STATIC LAW: the pinned depletion pushes on the held field with 0.38-0.96 of its weight (0.98 deep). Lesson for RAD1: a sink whose energy stays where it was deposited pushes back; the energy must leave |
| DEX1 (ii-b) | equation-level exchange with a ROLLING DE scalar | DEX1 RESULT.md:14 | exists for 1 + w >= 6.6e-5 / 6.3e-5; not an action term. Relevant here: if psi is the rolling DE scalar, its own roll moves a0 -> a0 e^{beta psi} |
| X54 = A.C26 | smooth background exchange xi H rho | rebuild_2026_10_22/X54_cold_de_exchange/README.md | EXCLUDED beyond xi in [-0.0035, +0.0011] |
| R541A-E | clock coupled to matter / currents | closure_2026_11_10/R541A..E/RESULT.md | EXCLUDED (MICROSCOPE, Cassini) |

## C. Dissipation, shocks and stopping (non-field sinks)

| id | what | where | verdict |
|---|---|---|---|
| AKS1 Part T | local dissipation of the clock: A-keyed rate, frame-free bulk/shear viscosity, heat removed or kept | toe_2026_11_10/AKS1_acceleration_keyed_sink/RESULT.md:3-18 | CLOSED (T1 A-key reads only a held clock; T4 Gauss; T5 depth); D-V(h) on an estimate. A radiating field is not in AKS1's list (it is not a local dissipation coefficient of the clock) |
| VSH1 | viscous clock settling by shock | closure_2026_11_10/VSH1_viscous_shock_settling/RESULT.md:1-20 | SETTLES BY SHOCK (under A1), but holds 1.4 M_b: amount short 28-95 x |
| SHK1 | shock heat pays the switch | closure_2026_11_22/SHK1_shock_heat_pays_switch/RESULT.md | pays for about half the charge; switched charge re-heated by hot neighbours, pressure carries about 70 % of its weight, layout off the law; "no channel that removes the re-supplied heat". Total heat / E_W inside R_k: 1.28-2.69 (no tail), 0.63-1.29 (with tail); E_W 5.0-11.1 M_b v_f^2 |
| SHK2 (parallel, running) | SHK1 plus a parametric cooling channel | closure_2026_11_22/SHK2_shock_plus_cooling/FROZEN_CRITERIA.md:1 | in progress; not read further, not touched. SHK2 asks whether A cooling channel suffices; RAD1 asks whether a field can BE one |
| SKE1 (parallel) | mutation engine over sink laws on held shells (friction-type sink with one amplitude) | closure_2026_11_22/SKE1_sink_switch_mutation_engine/FROZEN_CRITERIA.md | in progress; not touched. Its sinks are not fields |
| STP1 PC | friction on held shells (positive control, not a term) | STP1 RESULT.md:23, :79 | STOPS OFF THE LAYOUT (stops 16/16, holds 4/16 under A3; D_k to 1.86) |
| ACT2 | the switch as an action term | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md | W_sw = +3.3 to +10.2 M_b v_f^2 assuming arrival AT REST; E3: the law is the held energy minimum at fixed charge; relaxation release R = 0.25-0.87; no tail (skin of width 1/mu_out) |
| MBS1 route C | arrive cold, shed energy into a sink | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:87 | CLOSED as a delivery route (VSH1, SLR2a K1(c)); as an energy channel it is route A's S4 |
| MBS1 D5 | a second carrier (separate dust or particle) | MBS1 RESULT.md:92 | CLOSED (X6, owner rule) |
| CPF1 (b2) | count-switched stiffness alone | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md | FAILS AT T* (disperses) |
| SLR2a K1(c) | dissipative completion | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:18 | FAILS AT H11, W2 |

## D. Rule 5 (clusters)

| id | what | where |
|---|---|---|
| THEORY_ASSEMBLED rule 5 | above v_vir = 265.8 / 288.1 km/s part of the charge sits in a core instead (PD1 A1); "its one half and its square are form choices, not derived"; no cluster state solved in the action | closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md:17-23, :55 |

## E. Is RAD1 ALREADY CLOSED?

No. What the record has and has not tried:
- STP1 closed C-C only at c_psi = c. Its "no window" argument is a ratio that carries a factor c/v; it does not say
  what happens when the wave speed itself is lowered to galactic speeds, where the quasi-static (compact-source)
  expansion fails and the retarded form factor takes over.
- DSW1 names an escaping radiation field as the one way out, but builds none.
- AKS1's closures are for local dissipation coefficients (A-keyed rate, viscosity) of the clock; a separate field
  that carries energy to infinity is not one of them. Its T1 point (an A-key reads only a held clock) applies in
  spirit to coupling (i) here: W exists only for held charge, so infalling dust does not source psi through (i).
- MBS1 D5 (second carrier) closes a second CHARGE carrier; psi carries energy, not charge. If psi is identified with
  the dark-energy scalar (as in STP1), it is not a new field; if it is a new light field, it is a further field of
  the kind DSW1 names, and the owner's no-particle rule is respected (a classical field, never a particle).
- No lane couples a radiating field to the clock fluid's internal energy or stress (coupling (ii) here).
- No lane writes the energetics of a HOT arrival against the held law at the same layout (ACT2's W_sw assumed rest).

Two cautions the record already forces, carried into the criteria:
- DEX1 (ii-a): energy deposited in a field that does not leave pushes on the held field. So the radiated energy must
  escape the held (or hot) region within the cooling time, or it does not count as a sink.
- If psi is the ROLLING dark-energy scalar of DEX1 (ii-b), its own cosmic roll changes a0 through e^{beta psi}. RAD1
  assumes a psi with no background roll (exact Lambda, or a separate light field) and reports the roll bound.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
