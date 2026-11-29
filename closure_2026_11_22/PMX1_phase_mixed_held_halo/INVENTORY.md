# PMX1 inventory: does the law need the charge at rest? (2026-11-22)

Scratch lane, untracked (commit freeze until Gaia DR4). Read-only survey written before FROZEN_CRITERIA.md and before
any script or number of this lane. No number here is new; every number below is quoted from the file named. Cold dark
energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2,
never pooled. Paths are relative to the repo root.

## A. What the record already says about reaching the held law

| id | statement | where | status |
|---|---|---|---|
| RAD1 0(a) | Lipschitz uniqueness + conserved energy: arriving charge never reaches, nor tends to, the static held law; only an outlet or phase mixing (coarse-grained stationarity, fine-grained motion) reaches it | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md section 2 | CERTIFIED (RAD1.lean) |
| RAD1 0(a) "what it leaves" | coarse-grained convergence "carries dispersion, so it is a hot state, not the held law (T2 needs v = 0)" | same, section 2 | stated, not tested: no tolerance computed |
| STP1 T6 CONTROL | switch to held at the first apocentre after the k-th centre passage; DOES NOT STOP 0/16, f_osc 0.11-0.31; time-averaged D_k 0.53-1.32, 11/16 in band while oscillating | closure_2026_11_22/STP1_stopping_term/RESULT.md section 4 | ungraded: T6 NO VERDICT because KA-C fails |
| STP1 KA-C | caustic ratios R2/R1 0.63-1.40 (line 0.682), R1 250-790 beyond turnaround 130-255; "the pre-switch dust stage gains energy through the centre"; A4 (energy-keeping reflection) did not fix it on one cell | STP1 AMENDMENTS.md A3, A4 | open defect |
| GLR1 D3-D5, D8 | held shell equation r'' = s/(1 - s) - (M_b + Q)/r^2 (units G = a0 = 1); balance unique (law); point mass r_eq = r_M sqrt(X (1 + X)); T_osc / t_circ = sqrt(X/2) | closure_2026_11_21/GLR1_held_charge_gas_loss_response/RESULT.md section 2 | derived (sympy residual 0) |
| GLR1 fast edge | held shells that cross reach the s -> 1 solvability edge in 154 of 272 loss cells; energy conserved only up to the first crossing | GLR1 RESULT.md section 3 | the edge is real in held dynamics |
| SHK1 Part C (S1, MAIN) | fluid held charge switched when its heat pays; settles (S_kin <= 0.011) but off the layout 0.081-0.260 dex; pressure carries ~70 % of the held weight | closure_2026_11_22/SHK1_shock_heat_pays_switch/RESULT.md section 4 | SETTLES OFF THE LAYOUT (S1, POST HOC supply) |
| SHK3 | heat-free held phase: held zones crushed by hot neighbours | closure_2026_11_22/SHK3_heat_free_held_phase/RESULT.md | NOT EVALUABLE (physical crushing) |
| CPF1 (b1) | law on the density-weighted mean frame of a coarse-grained multi-stream DUST clock, gated by n >= k: SAME AS SMF1 (Gauss: the frame free-falls outside R_fold, so zero net polarization inside); "(b1)'s stand needs phase mixing to Jeans equilibrium. That is assumed, not shown." | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md lines 18, 74-81, 148 | CLOSED (SAME AS SMF1) |
| PAR1 B-Tm-smooth | multi-valued carrier + separate smooth law frame following its coarse-grained mean flow | closure_2026_11_10/PAR1_parent_action_spec/RESULT.md line 97 | OPEN (no theorem) |
| RAR scatter | 0.054 dex, the record's standard line (also RAD1's local static line) | RAD1 FROZEN_CRITERIA.md line 95 | standard |

## B. Is PMX1's question ALREADY CLOSED?

No, on the record as read.
- CPF1 (b1) is a different class. There the law sits on the MEAN FRAME of free-falling dust streams, and the frame's
  polarization is fixed by the single-stream free fall outside R_fold, so Gauss empties the inside (SMF1). Here each
  element, once switched, is HELD: its own push A = a0 s/(1 - s) acts on it from the held charge enclosed (GLR1 D2-D3),
  and it oscillates around the law's own equilibrium r_eq(X). The polarization is the held phase's, not a dust mean
  frame's. Gauss's argument for (b1) does not apply to it.
- RAD1 0(a) proves the fine-grained state never lands on the law; it says the phase-mixed state carries dispersion and
  is not T2's static held law. It computes no tolerance: whether that dispersion keeps the COARSE-GRAINED layout within
  the observed 0.054 dex is not on the record.
- STP1 measured f_osc and a time-averaged D_k on a dust stage that fails KA-C, ungraded, and never computed the layout
  or its stationarity.
- PAR1's B-Tm-smooth is the action-level frame for a coarse-grained law; PMX1 tests only the Newtonian-order held
  dynamics, so it does not decide B-Tm-smooth either way.
- What PMX1 inherits unchanged: the STP1-type switch is an explicit gate whose energy is unpaid (STP1 section 1; ACT2's
  W_sw). A parallel lane MDF1 (closure_2026_11_22/MDF1_mass_defect_payment, not touched here) tests a payment.

## C. Machinery reused (copied, never edited)

- STP1's stp1_shells_A3.py (held push as the exact derivative of E_W, conservative; centre reflection; apocentre switch).
- GLR1's derivation (sympy forms of D2-D5).
- SHK1's shk1_fluid.py (held fluid, pressure, switch by heat; MAIN arm on supply S1: equal-charge zones, p = 1.5,
  k_th from SHK1's shk1_kth_S1.json, N 400, DTFAC 0.25, run_S1_arms.sh). Read here as "SHK1's C1 runs" = Part C on S1.
- RRG1's cells (closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json): x_ta, x_k, X_s per footing, k, log M_b.

## D. Parallel lanes (not touched)

closure_2026_11_22/SHK4_interpenetrating_phases, closure_2026_11_22/MDF1_mass_defect_payment.
