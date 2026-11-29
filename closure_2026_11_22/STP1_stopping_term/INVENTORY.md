# STP1 inventory: prior exchange, coupled-dark-energy and sink attempts on the record

2026-11-22. Scratch lane, untracked (commit freeze until Gaia DR4). Read-only survey written before FROZEN_CRITERIA.md
and before any script or number of this lane. No number here is new. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
Paths are relative to the repo root.

## A. Energy exchange with dark energy or the vacuum

| id | what it is | where | verdict on the record |
|---|---|---|---|
| X54 = A.C26 | smooth background exchange Q = xi H rho_c (and xi H rho_DE) at all epochs | rebuild_2026_10_22/X54_cold_de_exchange/README.md | EXCLUDED BEYOND xi in [-0.0035, +0.0011] (M-C); M-D undecided |
| DH1 | dark-energy-keyed heater of the cold sector | rebuild_2026_10_22/DH1_dark_energy_heater/README.md | OBSTRUCTION (homogeneous drive cannot heat a cold sheet; r = 1 line excluded) |
| CA1 | covariant self-coupling via dark-energy quanta (current-current; (1/M^2)\|chi\|^2 (d phi)^2) | rebuild_2026_10_22/CA1_covariant_self_coupling/README.md | SHAPE ONLY; amplitude needs a new constant |
| R541B | V(tau) on the clock: decaying vacuum dumped into the clock's dust | closure_2026_11_10/R541B_early_symmetry_breaking/RESULT.md | TRADES (charge source dC/dt = -a^3 V') |
| DEX1 (i) | rho_DE or a dark-energy scalar psi inside mu_K or W: m -> M2(t, psi) | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:15, :58-60 | NOT CONSTRUCTIBLE: the explicit count step survives; psi takes no share of the step |
| DEX1 (ii-a) | exchange with a pure vacuum, Vdot = -q at the switch | DEX1 RESULT.md:16, :61-67 | EXISTS BUT BREAKS THE STATIC LAW (pinned depletion pushes with 0.38-0.96 of the held weight) |
| DEX1 (ii-b) | equation-level q/phidot exchange with a rolling DE scalar | DEX1 RESULT.md:17, :68-74 | EXISTS (healthy, DESI-safe) for 1 + w >= 6.6e-5 / 6.3e-5; not an action; momentum part unsized; no sink for R |
| DEX1 (iii) | the clock is the DE scalar (AC2q) | DEX1 RESULT.md:18 | NOT CONSTRUCTIBLE |

## B. Couplings to matter or baryons (sources of amount or energy)

| id | what | where | verdict |
|---|---|---|---|
| R541A | -alpha rho_b f(Q), beta (Q - 1) T | closure_2026_11_10/R541A_clock_matter_coupling/RESULT.md | EXCLUDED (MICROSCOPE, Cassini) |
| R541C/D/E | Gauss-Bonnet, baryon current, B - L current | closure_2026_11_10/R541C..E/RESULT.md | EXCLUDED |
| A.C38 = X6 | a separate dust coupling in the khronon family | census_A.md:99; X6_dust_coupling/README.md | NO-GO (double counts) |
| A.C39 = X57 | exclusion mechanisms coupling to matter | census_A.md:100 | M1-M4 EXCLUDED |
| A.C40 | supernova / feedback energy couplings | census_A.md:101 | WRONG SHAPE / FAILS |

## C. Sinks and stopping mechanisms

| id | what | where | verdict |
|---|---|---|---|
| AKS1 Part T | local dissipation of the clock (A-keyed rate; frame-free viscosity, heat removed / kept) | toe_2026_11_10/AKS1_acceleration_keyed_sink/RESULT.md:1-18 | CLOSED (T1 A-key reads only a held clock; T4 Gauss; T5 depth) |
| VSH1 | viscous clock settling by shock (D-V(h)) | closure_2026_11_10/VSH1_viscous_shock_settling/RESULT.md | SETTLES BY SHOCK but holds 1.4 M_b (amount short 28-95 x) |
| SLR2a K1(c) | dissipative completion | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:18 | FAILS AT H11, W2 |
| SET1 | irreversible settling with an isotropic target pressure P = J(g) | closure_2026_11_10/SET1_irreversible_settling/RESULT.md | STRUCTURE FAILS AT A1 (off by a0 rho_b) |
| EDG1 | holding charge in the edge layer | closure_2026_11_10/EDG1_held_edge_layer/RESULT.md | FAILS AT E3 (angular momentum) |
| QSG4 E2 | a fold that dissipates eps_d of the infall | closure_2026_11_19/QSG4_fold_seed_escape_routes/RESULT.md:17 | ROUTE CLOSED [EOS] (seeds) |
| X14 C9 | adhesion / vanishing viscosity | rebuild_2026_10_22/X14_caustic_completion/README.md:49 | FAIL (non-variational; merging creates energy) |
| COL1 | damped bracket (artificial viscosity) | fable52_push/COL1_clock_collapse/RESULT.md | same central fold |
| NED5 / GCR1 | formation runs of a standing layout from infall | closure_2026_11_20/NED5_formation_test, GCR1_gated_collapse_run | DOES NOT FORM / NO VERDICT |
| MBS1 route C | arrive cold, shed energy into a sink | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:87 | CLOSED as a delivery route; as an energy channel it is route A's S4 |
| CPF1 (b2) | count-switched stiffness mu_K(n) alone | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:91-102 | FAILS AT T* (the switch cannot stop the charge; disperses) |
| CPF1 (c) | stop at the k-th apocentre by fiat | CPF1 RESULT.md:104-120 | SAME AS SWT1 switched law; FAILS AT H9 |
| ACT2 (O/V/M) | the count switch as an action term | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:13-16 | ONLY WITH A NON-CONSERVATIVE SOURCE; (V) memory force; (M) ghost |

## D. Switched laws and carriers (structure)

| id | what | where | verdict |
|---|---|---|---|
| SWT1 T1 | a switched law shows only its baryons from outside | fable52_push/SWT1_switch_theorems/RESULT.md:15 | theorem (Lean) |
| SMF1 | smooth-frame parent, Gauss S0b | closure_2026_11_10/SMF1_smooth_frame_parent/RESULT.md | STRUCTURE FAILS at S0 |
| MBS1 D5 | a second carrier (separate dust or particle) | MBS1 RESULT.md:92 | CLOSED (X6, owner rule) |
| MBS1 D1 | create charge past the fold | MBS1 RESULT.md:88 | CLOSED |

## E. What this inventory leaves untried (checked before proposing)

- No lane on the record writes the count-gated stiffness and a dark-energy scalar in ONE action so that the field
  equations themselves (no hand-inserted q) carry the exchange. DEX1 (i) covers a multiplicative psi inside mu_K at the
  step (closed); it does not cover (a) a costless switch, where the gated terms agree at the event and the payment comes
  after it from a gated potential g(n) U(chi), nor (b) a coupling of the HELD sector (W) to chi that could act as a sink
  for the relaxation release R and the residual oscillation.
- No lane sizes ACT2's momentum part -(dL/dn) grad n at a moving switch front.
- No lane runs the stop itself: cold dust falling from turnaround, switched at the k-th apocentre, with and without a
  candidate sink, graded on D_k and residual oscillation at t0.

Classes in this lane that fall into the table above are graded ALREADY CLOSED, with the line that closes them.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
