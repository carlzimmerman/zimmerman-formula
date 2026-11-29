# HRE1 INVENTORY: prior edge / wall / skin lines (written before FROZEN_CRITERIA.md, before any script or number)

Scratch theory lane, untracked. Question: does a bounded static held region exist in the action as written (v3s / ACT2
reading O)? Read-only use of the files below. PMX1 (closure_2026_11_22/PMX1_phase_mixed_held_halo) is running in
parallel and is not touched (its folder listing was seen; none of its files were opened).

| line | where | what it settled (as read) | use here |
|---|---|---|---|
| v3s action | closure_2026_11_06/EQUATIONS_IN_ORDER.md s1-4 | S with J(Y) (mu = u/(1+u)), K(Q) = mu_K^2 (Q-1)^2, -(gamma_L/2)[max(D.P,0)]^2; static row 2.5; lawS_unique (4.3) | base action; static equation |
| ACT2 | closure_2026_11_21/ACT2_candidate_action_term | L_ACT2 = -grad Phi^2/2K - rho_b Phi + (mu_K(n)^2/2K) h^2 + h div P - W(P); N = mu^2 h/K + div P; EL_P: -grad h = W'(P) P/\|P\|; reading (O) count-switched mu_K; held state 99.95-100 % in div P; skin 1/mu_out = 0.11 pc, div P = -Q_k, dust part +Q_k (B2); phi, v continuous at switch | base reading (O); skin model |
| MDF1 | closure_2026_11_22/MDF1_mass_defect_payment | momentum part = edge tension; gate force = W(P_X) + N sqrt(2W/m) + N^2/(2m), = W(P_X) at N = 0 (KA-SKIN); Pi_W = 0.439-0.481 / 0.444-0.483 of a column weight; present for a static front; held stress sigma_rr = W, sigma_tt = -W*; recoil 4-34 v_f; "thick transition not computed" | E1(b), known answer KA-PIW |
| STP1 | closure_2026_11_22/STP1_stopping_term | front pressure Pi = 0.490-0.497 (tends to 1/2); no term carries the momentum part | context |
| SMF1 S0b | closure_2026_11_10/SMF1_smooth_frame_parent | exact Gauss: region bounded where P = 0 has zero polarization charge at all times; P = 0 where the frame free-falls | E1(a) known answer |
| CPF1 | closure_2026_11_21/CPF1_clock_past_the_fold | (b1) SAME AS SMF1; A2: a Gauss-neutral negative layer could hold the law's charge inside R_k (-7.5 to -21.9 M_b), H9 fails; T*: law-on clock gathers N(<R_fold) <= 1.727 M_b against 7.4-23.6 needed; CSD1 2.0 of 59.3 turned around | E4 gathering numbers; negative-layer closure |
| MBS1 | closure_2026_11_21/MBS1_what_the_mechanism_must_be | escape table: D2 Gauss-neutral negative layer CLOSED (CPF1 A2, SWT1 T1); D4 outer field without held charge CLOSED (SHP1, H8); D5 second carrier CLOSED; D6 other keys CLOSED (R8 list) | closure status of escapes |
| DSW1 | closure_2026_11_22/DSW1_dynamical_switch | NO-GO for order-parameter switches; C1D (velocity dispersion / stream number) CONSTRUCTIBLE BUT UNHEALTHY (critical bubble), NG-E location (shared by every stream at x) | E3 key status |
| SWT1 | fable52_push/SWT1_switch_theorems | T1 (Lean): spherical switched law, enclosed effective mass M_b nu(y) inside, Newton outside | negative-layer / switch-radius context |
| HE1 | fable52_push/HE1_held_out_envelope | held-out envelope with a wall: FAILS / FAILS | wall closed |
| LFS1 | closure_2026_11_10/LFS1_leafwise_flux_supply | leafwise flux is bookkeeping, adds no charge (ILL-POSED) | no flux escape |
| PAR1 | closure_2026_11_10/PAR1_parent_action_spec | B-Tm-smooth branch; SMF1 shows it neutral by Gauss | context |
| BJ1 | closure_2026_11_14/BJ1_charge_budget_junction | charge-budget junction, light stage only | context |
| JNC1 / GLR1 | closure_2026_11_21 | the action does not select the junction; law is the unique static state inside a standing region | interior on the law |
| CSD1 / FLD1 | closure_2026_11_14 | the clock's own flow delivers 1-7 % (S-seed) of the law's charge at the caustics; reference layout 0.49-1.67 | stream density brackets |
| RRG1 | closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json | per-cell x_k, x_ta, C_R_k (reference layout charge inside R_k) | cells |
| EEK1 / FRW1 / RAD1 / SHK1-4 | closure_2026_11_22 | energy-set edge FAILS AT H8rc/H9; wall/front lanes; shock lanes | context only, not re-graded |

Not yet on the record (as far as this inventory finds): a statement that in a STATIC region the polarization is slaved to
the total field independently of mu_K, and the consequence for an edge where P -> 0. That is what HRE1 tests.
