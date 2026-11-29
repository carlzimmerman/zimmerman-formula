# 2a. Ruled out: the delivery / joint / second-law lanes, 2026-11-19 to 2026-11-23

A companion to `02_RULED_OUT.md`. Extracted on 2026-11-29 from each lane's result file and from the elimination note
v1.3; numbers and verdict words are copied from them, and a sample was checked back against the lane files. Where this
page and a lane file differ, the lane file is right.

Scope: closure_2026_11_19 (seed, fold and charge-delivery lanes only), closure_2026_11_20, closure_2026_11_21,
closure_2026_11_22, closure_2026_11_23 (DEC1 and the elimination note v1.3). Not covered here: closure_2026_11_24
(NOGO1, TDK1, KRR1, MSE1) and closure_2026_11_28 (JCL1, FLH1, AEK1, OUT1, TCM1, CKC1).

House rules carried: kappa = 1/2 FITTED; not theory closed; adopts nothing. Cold dark energy is a gravitating field
component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; "x / y" below is
always canonical / alt unless the lane says "same on both footings" (then one value or "canonical = alt"). NOT EVALUABLE
and NO VERDICT are recorded as printed; they are not fails. Nothing here says the data favour the framework or LCDM.
Almost every lane was a scratch lane during a commit freeze (all were committed on 2026-11-29); "frozen" below means
criteria fixed by sha256 before any number (prefix given where the file gives it). "POST HOC" marks readings the lane itself labels post hoc.

Abbreviation used only in the source column: ELM13 = closure_2026_11_23/deposit_v1_3/ELM_halo_mechanism_elimination_2026.tex
(the elimination note v1.3, DOI chain 24431189 -> 24443975 -> 24452275 -> v1.3).

---

## 1. Creating charge, outside sources and outside payers

| lane id | date | what was tried (one plain sentence) | verdict word, VERBATIM | the number(s) that decide it, canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| CBK1 (in SCR1) | 2026-11-21 | Convert dark energy into new halo mass around galaxies (energy conserved, diluting as a^-3) and score the background on DESI DR2 w0wa chains. | EXCLUDED BY DESI | cheapest case 15.2 / 12.6 / 14.6 sigma (Pantheon+ / Union3 / DESY5; not a footing split) vs LCDM calibration 2.56 / 3.39 / 3.91; every one of 36 cases >= 9.64 sigma; w0 -0.759, wa +0.550 | frozen (CRITERIA_CBK1.md); "5 sigma near Omega_conv ~ 0.03" is POST HOC; Omega_bgal bracket is "a provisional bracket from memory" | closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks/cbk1.json:704; ELM13:120-131 |
| BHL1 (in SCR1) | 2026-11-21 | Test whether the central black hole scales the halo (law residual vs log M_BH/M_b on SPARC x van den Bosch 2016). | NO BLACK-HOLE SIGNAL; energy word NOT DECIDED BY UPPER LIMITS | Spearman rho +0.071 (p 0.87) / -0.095 (p 0.82), shuffled noise 0.31, n = 8 ("a weak test") | frozen (CRITERIA_BHL1.md) | closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks/bhl1.json:269, :275; ELM13:135-138 |
| BHL2 (in SCR1) | 2026-11-21 | Test whether a central hole can pay the halo's energy using Neumayer & Walcher upper limits. | CENTRAL HOLE CAN PAY ON PAPER | firm maxima: NGC 300 ratio 3.59, NGC 7793 20.3 (cost 10.04 M_b v_f^2); best limits 0.00359 and 0.127; at a few per cent coupling NGC 300 fails too (POST HOC) | frozen (CRITERIA_BHL2.md); coupling reading POST HOC | closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks/bhl2.json:3; ELM13:139-144 |
| DWF1 (in SCR1) | 2026-11-21 | Ask whether anything besides M_b shapes the law's residual at fixed mass (SPARC n = 120). | WEAK (each key) | partial Spearman rho: surface brightness +0.19 / +0.22, gas fraction -0.17 / -0.20, disc size -0.14 / -0.16; p 0.015 to 0.12 | frozen (CRITERIA_DWF1.md) | closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks/dwf1.json:17; ELM13:156-159 |
| DEX1 (i) | 2026-11-21 | Put rho_DE inside mu_K or W to pay the switch of candidate C*. | NOT CONSTRUCTIBLE | the explicit count step survives; a constant rho_DE does no work | frozen 5f73ad81...; four POST HOC amendments, none changes a word | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:15 |
| DEX1 (ii-a) | 2026-11-21 | Exchange with a pure vacuum (w = -1, V(x)). | EXISTS BUT BREAKS THE STATIC LAW | depleted vacuum pushes on the held field with 0.38-0.96 of its weight; 0.98 deep | frozen | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:16 |
| DEX1 (ii-b) | 2026-11-21 | Exchange with a rolling dark-energy scalar, Q along d phi. | EXCHANGE TERM EXISTS (healthy, DESI-safe) ... not for an exact cosmological constant | needs 1 + w >= 6.6e-5 / 6.3e-5 at the switch; Omega_drawn 2.6e-10 to 6.1e-8; xi equivalent <= 3.4e-8; "not an action term" | frozen | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:17, :21-24 |
| DEX1 (iii) | 2026-11-21 | Make the clock itself the dark-energy scalar (AC2q). | NOT CONSTRUCTIBLE | AC2q has no mu_K; on one shift-symmetric field the step survives | frozen | closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:18 |
| MBS1 route D1 | 2026-11-21 | Escape CPF1 by creating charge past the fold (late conversion; dark energy -> new mass). | CLOSED (SS1-SS4, CBK1) | SS1-SS4 FAIL / FAIL; CBK1 EXCLUDED BY DESI | frozen 278eb3b3... | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:88 |
| MBS1 route D5 | 2026-11-21 | A second carrier (separate dust or a particle). | CLOSED (X6, owner rule) | X6 / C38 double counts; no-particle rule | frozen | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:92 |
| DEC1 Einstein-frame | 2026-11-23 | Read the field part beyond the supply as real gravitating energy. | ALREADY CLOSED (MBS1 D1; CBK1 EXCLUDED BY DESI) | not computed | frozen 1d7c3235... | closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md:19 |

## 2. Switch engines (paying or carrying the count switch)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| ACT2 (lane) | 2026-11-21 | Write candidate C* (switch at the k-th crossing that moves charge from the dust part into div P) as an action term. | ONLY WITH A NON-CONSERVATIVE SOURCE | switch work W_sw = +3.3 to +10.2 M_b v_f^2 per galaxy; no local payer; "the one channel not closed is the vacuum, which the action does not contain"; same on both footings | frozen 847ca9f4...; three POST HOC amendments | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:13 |
| ACT2 (V) | 2026-11-21 | Fully variational reading, n = n[phi] varied. | EXISTS BUT NOT WELL-DEFINED AT THE SWITCH | Lagrangian jumps by Delta L = +4.1 to +9.7 M_b v_f^2 | frozen | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:14 |
| ACT2 (M) | 2026-11-21 | Count as a field with a multiplier. | EXISTS BUT GHOST | H linear in the multiplier's momentum, unbounded below | frozen | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:15 |
| ACT2 (O) | 2026-11-21 | Action at fixed count, count updated as a rule. | meets A1, A2, B1, B2, C1-C4 on both footings; energy not conserved at switch events (E2) | after switch polarization holds 0.9995-1.0000 of the charge | frozen | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:16, :22 |
| STP1 (lane) | 2026-11-22 | Find any action term with a dark-energy scalar psi that pays the count switch. | NOT CONSTRUCTIBLE (payment) | step theorem: psi's share of the jump is exactly 0; paid deformation 4.12e-8 to 3.11e-7 (canonical) vs cosmic roll >= 7.84e-5 per 0.1 Gyr; same on both footings | frozen 44939f91...; A1-A2 before any T6 number, A3-A4 POST HOC | closure_2026_11_22/STP1_stopping_term/RESULT.md:14; ELM13:371-376 |
| STP1 C-A | 2026-11-22 | Couple psi through the stiffness, mu_K(n)^2 F(psi). | ALREADY CLOSED (DEX1 (i)) | psi takes 0 of the step | frozen | closure_2026_11_22/STP1_stopping_term/RESULT.md:15 |
| STP1 C-B | 2026-11-22 | Explicit gated potential Theta(n-k) g U(psi). | ALREADY CLOSED (DEX1 (i)) | an explicit step, not an exchange | frozen | closure_2026_11_22/STP1_stopping_term/RESULT.md:16 |
| STP1 C-B0 | 2026-11-22 | A costless switch (m_in F_in = m_out F_out and U_in = 0 at every event). | NOT CONSTRUCTIBLE | on psi's swept range the gate exerts no force; where psi leaves it the switch is keyed on psi (closed depth key) | frozen | closure_2026_11_22/STP1_stopping_term/RESULT.md:17; ELM13:372-374 |
| STP1 C-D | 2026-11-22 | A heavy new scalar. | ALREADY CLOSED (MBS1 D5, second carrier) | - | frozen | closure_2026_11_22/STP1_stopping_term/RESULT.md:19 |
| STP1 T4(b) | 2026-11-22 | Size the momentum part of the switch at R_k. | SIZED, NOT NEGLIGIBLE | Pi = 0.490-0.496 / 0.491-0.497 of a column weight | frozen | closure_2026_11_22/STP1_stopping_term/RESULT.md:20; ELM13:383-384 |
| STP1 T6 | 2026-11-22 | Shell runs of the term arm and controls. | NO VERDICT as frozen (KA-C fails); ungraded: TERM DOES NOT STOP, 0/8 per footing; friction positive control STOPS OFF THE LAYOUT | f_osc 0.09-0.31; friction holds 2/8 per footing, D_k 0.88-1.86 | frozen; A3 readings ungraded | closure_2026_11_22/STP1_stopping_term/RESULT.md:21-22 |
| DSW1 (lane) | 2026-11-22 | Carry the switch by the dynamics itself (an order parameter). | NO-GO for a switch carried by an order parameter alone (theorems NG-P, NG-E, NG-L); D6 NOT RUN | same on both footings; thin wall proved, thick wall not covered | frozen f72582a6...; no amendments | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:13; ELM13:392-415 |
| DSW1 C1E | 2026-11-22 | Eulerian sigma tilted by a single-stream measure (theta, density, acceleration, offset). | ALREADY CLOSED (keys TK1, R33, AKD1 / REL1, MK1) | DOES NOT COUNT; critical bubble | frozen | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:14 |
| DSW1 C1D | 2026-11-22 | Eulerian sigma tilted by velocity dispersion / stream number. | CONSTRUCTIBLE BUT UNHEALTHY | held region a critical bubble, 0/16 stable per footing | frozen | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:15 |
| DSW1 C1L | 2026-11-22 | Label-carried counter sigma(q, t), kicked at crossings. | DOES NOT COUNT | fidelity 0/400; NEEDS A SINK (latent half-spread 1.25-1.49 v_f^2) | frozen | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:16 |
| DSW1 C2 | 2026-11-22 | Lagrangian labels, mu_K(J), mu_K(det dX), mu_K(sign J). | ALREADY CLOSED (ACT2 (V) ...; own density R33 ...) | sign J gives only the parity | frozen | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:17 |
| DSW1 C3 | 2026-11-22 | Stream-number functional Int d^3q abs(J) F(sigma). | CONSTRUCTIBLE BUT UNHEALTHY | whole force sits on the zero-mass caustic set | frozen | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:18 |
| DSW1 C4 | 2026-11-22 | Rate-independent dissipation. | NOT CONSERVATIVE | baseline only | frozen | closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:19 |
| MDF1 (lane) | 2026-11-22 | Pay the switch from the switching element's own rest energy. | CONSISTENT PAYMENT (ENERGY) BUT MOMENTUM UNPAID | energy closes; charge broken by 2.9e-8 to 3.5e-7; momentum part = edge tension 0.44-0.48 of a column weight vs BI1's 1e-3 line; front V/c 6.9e-6 to 4.9e-5 (spacelike); same on both footings | frozen e9157e32...; A0 crash fix, A1 POST HOC | closure_2026_11_22/MDF1_mass_defect_payment/RESULT.md:15-23; ELM13:650-663 |
| MDF1 recoil / M4 | 2026-11-22 | Keep momentum by recoil; or write the rule as an action term. | RECOIL BREAKS THE HELD LAW; NOT CONSTRUCTIBLE AS AN ACTION TERM; SELF-PROPELS, marginally | recoil 3.9-8.4 v_f; self-propulsion 0.010-0.121 Mpc in 10 Gyr, 1 of 12 cells per footing over 0.1 Mpc; M2 NO VERDICT as frozen | frozen; M2 under A1 POST HOC: MARGINAL | closure_2026_11_22/MDF1_mass_defect_payment/RESULT.md:18-22 |
| ATR1 | 2026-11-23 (folder 11-21) | Let all switched charge relax (dissipative held state) to the held-energy minimum, giving D = 1 inside R_k. | ALREADY CLOSED (both footings); stopped at step 0 | end state not a static solution (HRE1); no criteria frozen because nothing graded | no criteria frozen (nothing graded) | closure_2026_11_21/ATR1_held_state_attractor/RESULT.md:1, :11 |

## 3. Outlets / sinks (removing the arrival energy)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| RAD1 Part 0(a) | 2026-11-22 | Prove what any stopping mechanism must do under Lipschitz uniqueness and a conserved energy. | CERTIFIED (RAD1.lean exit 0; twin fails) | static at one time = static always; non-static never becomes static; with E(x0) != E(x*) no approach; same on both footings | frozen ad4a54f0... | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:18; ELM13:345-356 |
| RAD1 Part 0(b) | 2026-11-22 | Compare hot (isotropic) arrival energy with the held field's energy at the same layout. | DOWNHILL (no tail); UPHILL (with tail); DOWNHILL (truncated hot sphere) | KE_iso/E_W 1.71-1.86 / 1.69-1.83; with tail 0.83-0.89 / 0.83-0.88; truncated 1.16-1.26 / 1.14-1.24 | frozen | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:19-21 |
| RAD1 Part 1 (i) | 2026-11-22 | A slow classical scalar psi coupled to the held sector radiates the energy away. | NO WINDOW (under A3/A4); as frozen WINDOW OPENS 47.5-15,027 km/s, ARTIFACT-DOMINATED | best clip-free margin 5.0e-3 to 2.7e-2 / 5.6e-3 to 3.1e-2 of the 2 Gyr line; as frozen best margin 1.33e6 / 1.89e6 | lane word POST HOC (A3, A4); frozen reading traced to a clip artifact | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:16, :23-24; ELM13:500-508 |
| RAD1 Part 1 (ii) | 2026-11-22 | psi coupled to the clock's pressure / internal energy. | NO WINDOW | best margin 4.4e-6 to 3.0e-5 / 4.5e-6 to 3.0e-5 | frozen | closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:25; ELM13:507-508 |
| STP1 C-C | 2026-11-22 | Sink term a0 -> a0 exp(beta Theta psi) in the held energy. | NEITHER PAYS NOR STOPS (T6 graded NO VERDICT) | healthy to beta_max 253 / 250; removes 2.1e-15 to 3.9e-13 of the oscillation energy over the age of the universe | frozen | closure_2026_11_22/STP1_stopping_term/RESULT.md:18; ELM13:380-383 |
| MBS1 route C | 2026-11-21 | Let the charge arrive cold and shed energy into a sink. | CLOSED as a delivery route (VSH1, SLR2a K1(c)); as an energy channel it is A's S4 | endothermic beyond X_0: Q = 10.5-16.7 >> 2.37 needs +3.5 to +6.4 M_b v_f^2 in; vs loosest dust releases 0.48-2.04 | frozen | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:87 |
| SKE1 sinks (see section 8) | 2026-11-22 | Drag sinks F1-F10 with count switches. | (engine) NOT FOUND | "the sink is not the missing piece: almost any drag with A >= 0.3 stops the held charge" | frozen 966142d4... | closure_2026_11_22/SYN_mutation_engines_2026_11_22.md:8 |

## 4. Shock routes and held-hot couplings

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| SHK1 (lane) | 2026-11-22 | Let the heat of arrival pay the switch element by element in a 1D spherical fluid with heat. | NOT EVALUABLE / NOT EVALUABLE (as frozen); under A2-A4 on S1: SETTLES OFF THE LAYOUT / HEAT SHORT | KA-SUP fails; f_held 0.489-0.513 vs a 0.5 line (grid checkerboard); pressure carries 0.70-0.74 of held weight (line 0.132); layout 0.081-0.260 dex off (line 0.054) | frozen 8d40ede7...; A2 after a KA number, A3 POST HOC, A4 after a drift number | closure_2026_11_22/SHK1_shock_heat_pays_switch/RESULT.md:16-17, :33; ELM13:422-433 |
| SHK1 Part A | 2026-11-22 | Regrade VSH1 with independent code. | CONFIRMED (SETTLES BY SHOCK) / CONFIRMED | largest relative difference from VSH1 0 | frozen | closure_2026_11_22/SHK1_shock_heat_pays_switch/RESULT.md:21 |
| SHK1 residual heat | 2026-11-22 | Does residual heat match rule 4's sigma^2 = v_f^2/2? | DOES NOT MATCH (S1); MATCHES IN SIZE (S2, reported; S2 NOT EVALUABLE) | (gamma-1) e_res/(v_f^2/2) -0.08 to +0.60 on S1; 0.88-1.17 on S2 | frozen; S2 under A3 POST HOC | closure_2026_11_22/SHK1_shock_heat_pays_switch/RESULT.md:24-25; ELM13:433-436 |
| SHK2 | 2026-11-22 | Add a cooling channel e/t_cool, t_cool = T_dyn (c_psi/sigma)^n, to SHK1. | OVER-CONCENTRATES / OVER-CONCENTRATES (as frozen, best evaluable point c_psi 10 v_f, n 5); COOLING SUFFICES at any (c_psi, n)? no | f_held <= 0.54 in every finished MAIN run, <= 0.77 with pooled payment; points where cooling matters NOT EVALUABLE; capped cells not reproducible across machines | frozen 0a2b3f6f...; A1-A3 all POST HOC, reported only | closure_2026_11_22/SHK2_shock_plus_cooling/RESULT.md:16-19; ELM13:531-533 |
| SHK3 | 2026-11-23 UTC | Make the held phase heat-free (as in the action) in SHK1's model. | NOT EVALUABLE / NOT EVALUABLE ("a physical result, not a missing check") | every MAIN run stops on a zone inversion at t/t0 0.012-0.022 with 2-9 of 400 zones switched; held zones 101-298 times denser | frozen 46f47de0...; A1 POST HOC diagnostics | closure_2026_11_22/SHK3_heat_free_held_phase/RESULT.md:14, :25-30; ELM13:464-470 |
| SHK3 MD mutation | 2026-11-23 UTC | Keep compression heat in held zones. | BITES (reproduces SHK1) | held heat 1.07-1.31 v_f^2; held fraction 0.50-0.53; layout 0.09-0.26 dex off | frozen | closure_2026_11_22/SHK3_heat_free_held_phase/RESULT.md:22; ELM13:481-485 |
| SHK4 | 2026-11-23 UTC | Let the held phase pass through the hot charge without contact. | NOT EVALUABLE / NOT EVALUABLE | every MAIN run stops at the 4e6-step cap; clip 2.5-17 % / 9-18 % vs 1 % line; held shells fall to their solvability edge; furthest run 0.24 dex off, hot share 39-42 % | frozen c98fe3fc...; A1, A2 POST HOC, no word changes | closure_2026_11_22/SHK4_interpenetrating_phases/RESULT.md:15, :25-30; ELM13:697-708 |
| PMX1 (lane) | 2026-11-22/23 | Let held charge be phase-mixed (not at rest) and ask whether it settles on the law. | NOT EVALUABLE (KA-D fails) / NOT EVALUABLE | dust stage first-passage 1.482-1.825 x_ta vs 0.5 line | frozen 8843c9b3...; A1 before numbers, A2-A6 POST HOC | closure_2026_11_22/PMX1_phase_mixed_held_halo/RESULT.md:15 |
| PMX1 held alone | 2026-11-22/23 | Held charge started off the law, no dust stage, no switch. | PHASE MIXING SUFFICES / PHASE MIXING SUFFICES | layout 0.001-0.013 dex, D_k 0.90-1.03; runs only to f_osc <= 0.011; no edge force | frozen | closure_2026_11_22/PMX1_phase_mixed_held_halo/RESULT.md:18-19; ELM13:672-686 |
| PMX1 SHK1 regrade | 2026-11-22/23 | Regrade SHK1's pressure-supported fluid. | STATIONARY OFF THE LAYOUT / STATIONARY OFF THE LAYOUT | +0.10 to +0.27 dex | frozen | closure_2026_11_22/PMX1_phase_mixed_held_halo/RESULT.md:25; ELM13:687-688 |

## 5. Edge and tail (is the truncated held halo a solution of its own action?)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| HRE1 (lane) | 2026-11-22 | Ask whether a bounded static held region (rule 5's truncated halo) exists. | DOES NOT EXIST | gravity on the skin -2.03 to -2.11 / -2.03 to -2.10 tension units; coupled outward terms <= 0.12 vs line 1; negative skin charge needed -6.1 to -21.7 / -6.7 to -23.9 M_b; same word both footings | frozen e14e208b...; A0 two code fixes | closure_2026_11_22/HRE1_held_region_edge/RESULT.md:14; ELM13:560-581 |
| HRE1 E2 / E3 / E4 | 2026-11-22 | Allow negative charge; a thick transition; the consequence. | EXISTS ONLY WITH NEGATIVE CHARGE (ALREADY CLOSED, MBS1 D2 / CPF1 A2 / SWT1 T1); DOES NOT HELP (STATIC); DILEMMA STANDS | untruncated tail 5.8-21.4 / 6.4-23.6 M_b at R_k, 84-232 / 92-255 at turnaround vs <= 1.727 gathered | frozen | closure_2026_11_22/HRE1_held_region_edge/RESULT.md:17-19; ELM13:582-586 |
| HRE2 (A) | 2026-11-22 | Evolve the truncated halo with HRE1's edge force kept, isolated. | NOT EVALUABLE (KA-E) in 12/12 cells; POST HOC reading COLLAPSES | drift 1.7e-3 to 9.9e-3 vs 1e-3 line; POST HOC: s -> 1 at 0.41-0.79 Gyr (RESULT) / tex gives 0.41-0.79 canonical, 0.39-0.75 alt | frozen d4fc6589...; collapse word POST HOC (A1) | closure_2026_11_22/HRE2_falling_edge_dynamics/RESULT.md:14; ELM13:604-606 |
| HRE2 (B) | 2026-11-22 | Same, with the most generous infall (law's charge arriving at rest at R_k). | NOT EVALUABLE; POST HOC NOT STATIONARY; COLLAPSES | s -> 1 at 0.07-0.17 Gyr; infall supplies at most 2.3e-5 of the needed momentum flux | frozen; reading POST HOC | closure_2026_11_22/HRE2_falling_edge_dynamics/RESULT.md:15; ELM13:607-609 |
| NDT1 (lane) | 2026-11-23 | Replace the edge with a negative-dust tail and ask whether it is static. | NOT STATIC. | tail holds -0.990 to -0.996 M_b; static only with tuned mu_K(r) 0.004 to 55 per Mpc (closed keys); same word both footings | frozen 7cd5db4f...; A1 POST HOC (KA6 limit) | closure_2026_11_22/NDT1_negative_dust_tail/RESULT.md:15, :19-20; ELM13:630-634 |
| NDT1 N1 | 2026-11-23 | What gravitates in the action. | GRAVITATES AS THE TOTAL CHARGE N. | Poisson source rho_b + N_tot (Lean NDT1, 9 theorems) | frozen | closure_2026_11_22/NDT1_negative_dust_tail/RESULT.md:17 |
| NDT1 N3 / N3d / N4 | 2026-11-23 | Energy conditions, stability, the join, MBS1 D2 regrade and KiDS. | TOTAL PASSES WEC AND NEC; N3b NO VERDICT as frozen (POST HOC NEUTRAL); JOIN IS AN HRE1 EDGE; ALREADY CLOSED, now by physics; KiDS P2 FAIL | exterior at 100 kpc >= 0.759 / 0.693 (line 0.794), at 300 kpc 0.260 / 0.237; KiDS 1.40-1.49 / 1.44-1.53 dex | frozen; N3b POST HOC | closure_2026_11_22/NDT1_negative_dust_tail/RESULT.md:16, :21-26 |
| DEC1 (lane) | 2026-11-23 | Decouple the law's phantom from conserved charge beyond the supply. | NOT CONSTRUCTIBLE (the best class, D-c, tied with D-b) | closed key (L-N)_+; stress non-conservation from a fixed switch; slaved P still demands 0.990-0.994 / 0.992-0.995 M_b beyond the supply | frozen 1d7c3235...; A0 code fix, A1 POST HOC | closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md:15; ELM13:738-755 |
| DEC1 D-a | 2026-11-23 | Law from J(Y) or an AQUAL field, dust separate. | ALREADY CLOSED (X6 C1b, MBS1 D4, HY1) | rotation curves worst bin 0.263 / 0.310 dex (dust beside), 0.477 / 0.533 (law of the total), line 0.10 | frozen | closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md:16 |
| DEC1 D-b, D-c as a rule | 2026-11-23 | Matter coupling of a new field: disformal or conformal branch. | NOT CONSTRUCTIBLE; disformal GW FAIL; conformal KiDS FAIL (A1) / NO VERDICT as frozen | disformal delay 3.5e8 s / 3.9e8 s vs 10 s; conformal KiDS 1.320-1.485 / 1.361-1.526 dex vs 0.05 | frozen; conformal FAIL only under A1 POST HOC | closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md:17-18; ELM13:757-768 |
| PAY2 | 2026-11-20 | Ask whether the support field beyond the halo's edge is a choice. | GAUSS FORCED | 54 % of PAY1's cost outside the edge (14.86 of 27.27 M_b v_f^2 at 59.5 M_b); dE > 0 in 96 of 96 | frozen (SEAL.md) | closure_2026_11_20/PAY2_field_beyond_the_edge/RESULT.md:11, :15-17 |

## 6. Conversion at a front (the 11-22/23 "one field, one state" candidate)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| ICF1 | 2026-11-23 | Energy-conserving front conversion with no sink (kinetic energy pays the conversion). | NOT YET (G-PAY fails in every cell) | layout 0.014-0.093 dex; D_k 0.90-1.05 at 9.0-10.45, 0.68-0.82 at 10.9-11.2; S,H,L in 6/10 (canonical 3/5, alt 4/5); unpaid 0.23-0.97 v_f^2 per held charge | frozen 471f5cbf... | closure_2026_11_22/ICF1_inelastic_conversion_front/RESULT.md:2-5 |
| ICF1 twin apoE | 2026-11-23 | Multi-stream count switch, energy-conserving. | fails every cell | f_osc 0.10-0.24, dust 1.6-4.0 M_b | frozen | closure_2026_11_22/ICF1_inelastic_conversion_front/RESULT.md:8-9 |
| PRF1 | 2026-11-23 | Pay or reflect: convert only where the element's own kinetic energy pays, reflect otherwise. | FAILS / FAILS (0/5 each footing) | unpaid 0.002-0.012 v_f^2 (G-PAY passes); 52-250 million reflections; RAR +0.19 to +0.46 dex; D_k 1.22-2.98; held edge R_e95 36-63 x_k | frozen 7c64e368...; A1 closed-form arm (exact arm stopped unfinished) | closure_2026_11_22/PRF1_pay_or_reflect_front/RESULT.md:1-6 |
| FRW1 | 2026-11-23 | Front conversion with the wall, sinks F1-F10, 408 screening runs. | NOT FOUND | 1 of 60 families formed both screening cells, did not FORM on the full cells on both footings | frozen 30fb168c...; frontW0 arm A2 POST HOC | closure_2026_11_22/FRW1_front_conversion_with_wall/RESULT.md:1-4 |
| CFT1 | 2026-11-23 | Compensated field front: held field energy ends at R_ta so the books close. | FAILS / FAILS | 0/5 each footing; D_k 0.097-0.261; layout 0.39-0.79 dex; RAR -0.23 to -0.89 dex | frozen 123e5aff... | closure_2026_11_22/CFT1_compensated_field_front/RESULT.md:1-5 |
| FTL1 | 2026-11-23 | Ask whether the conversion front tilts with epoch (forest vs KiDS). | every front run FAILS (FAILS BOTH x5, FAILS AT H9 x1 per rule) | front at f = 0.95-0.97 R_fold at every epoch; tilt 0.97-1.01 vs >= 1.39 / 1.45 needed; weak drag tilts the WRONG way (0.80-0.82) | frozen 3d1ffad4... | closure_2026_11_22/FTL1_front_tilt/RESULT.md:2-4 |
| EEK1 | 2026-11-23 | Energy-set law edge on SLR1's epoch rows. | FAILS AT H8rc/H9 (canonical and alt) | H7 MET 0.581 / 0.556 (<= 0.722 / 0.725); H8rc 0.367 / 0.351 vs >= 0.391; H9 0.342 / 0.327 vs >= 1.004 / 1.050 (H9 line rests on the junction JNC1 excludes) | frozen 7cb52a3f... | closure_2026_11_22/EEK1_energy_edge_key/RESULT.md:2-6 |
| MLE1 | 2026-11-23 | KiDS lensing of the mechanism (law inside R_e, envelope outside, envelope masses borrowed from ILC1). | NOT BOTH, both footings | late A 0.93 +- 0.15 / 0.89 +- 0.14 (FITS); early A 1.18 +- 0.04 / 1.14 +- 0.04 (HIGH); K1 misses its 1e-3 line at 1.34e-3; heavier early envelope fit is POST HOC and borrowed from LCDM SHMR studies | frozen 5374a525... | closure_2026_11_22/MLE1_mechanism_lensing/RESULT.md:2-9 |
| MLE2 | 2026-11-23 | Same with the envelope from the framework's own supply (X_s 59.5, no SHMR). | NOT BOTH, both footings | late 0.862 +- 0.137 / 0.830 +- 0.131 FITS; early 1.128 +- 0.041 HIGH (3.1 sigma) / 1.096 +- 0.039 HIGH (2.5 sigma); X_s 30 and 15 fail; X_s 59.5 is RRG1's LCDM-like reference (disclosed); K1 INVALID as built | frozen (criteria in folder) | closure_2026_11_22/MLE2_supply_envelope_lensing/RESULT.md:2-11 |
| DLM candidate (FORMAL_MECHANISM, MECHANISM_CANDIDATE) | 2026-11-23 | Axioms A1 single-valued field, A2 inelastic conversion, A3 pay or reflect. | candidate (no lane word); "A1-A3 are a boundary condition for a single-valued field, assumed, not derived" | KE - psi_A = -v_f^2 R_e/R_ta independent of r; R_ta/R_e = 1 + Q_law(R_e)/M_b | not a lane; files list PRF1 as RUNNING (stale: PRF1 later FAILS) | closure_2026_11_22/FORMAL_MECHANISM_2026_11_23.md:18-24, :62, :71; closure_2026_11_22/MECHANISM_CANDIDATE_2026_11_23.md:27, :36-38 |

## 7. Keys for the stiffness (switch keys screened against the SLR1 sheet)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| SLR2b K2-T | 2026-11-20 | Proper time since the gas first converged, threshold Delta t*. | PARTIAL (W1 ONLY); H7, H8 (RC100), H9 NOT DECIDED / same | only Delta t* = 2.25 Gyr cell passes all three edges: f_ub 1.77 at z 0.3 (needs >= 1.004 / 1.050), 0.48 at z 2.29 (>= 0.391), max 0.59 at z 2.2-2.8 (<= 0.722 / 0.725) | frozen eda1a6cb... | closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:14 |
| SLR2b K2-N | 2026-11-20 | Orbits since that moment. | FAILS AT H7 / H9 / same | f(0.3)/f(forest) 0.847 / 0.847 vs 1.391 / 1.448 needed | frozen | closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:15 |
| SLR2b K3 | 2026-11-20 | Collapse key on delta_b = rho_b / mean rho_b(z). | FAILS AT H7 / H9 / same | best threshold leaves KiDS 0.848 / 0.868 and forest 0.850 / 0.873; no threshold in 241 passes | frozen | closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:16 |
| SLR2b K4 | 2026-11-20 | Stiffness keyed on the baryon density rho_b. | FAILS AT H6 / same | T^2(k 1 h/Mpc, z 0) 0.530 / 0.513 vs 0.835 | frozen | closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:17 |
| SLR2b K6 | 2026-11-20 | Per-galaxy halos inside clusters (read from the record). | CLS2 is right; DOORS.md lines 326-328 are wrong | already closed by CLS2 (KILLED BY PROOF) | frozen | closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:18; closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:58 |
| SLR2a K5-A | 2026-11-20 | Non-flat Pi gate, S''(0) > 0. | FAILS AT H12, W2, W3 | FRW ghost needs log10 xi >= 9.50 vs <= 0.1 / 0.2 | frozen (SEAL.md); A1 before K5 | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:19 |
| SLR2a K5-A' | 2026-11-20 | Non-flat FRW-healthy gate (FERMI). | as frozen: PARTIAL (W1 ONLY), FRAGILE; adopted blend: FAILS AT H12 | band at small u turns non-coercive | frozen; A2, A3 POST HOC | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:20 |
| SLR2a K5-B | 2026-11-20 | Healthy non-coercive branch (P1, PH). | FAILS AT H12, W2, W3 | needs log10 xi >= 9.65 / 9.43 vs <= -11.9 / -25.8 | frozen | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:21 |
| SLR2a K5-C (F3C) | 2026-11-20 | Clamped flat Pi gate. | PARTIAL (W1 ONLY), FRAGILE | passes only if the clock outside the halo falls freely (reading J); BBN line, log10 xi in [-2.1, 0.4] (blend [-0.7, 0.4]) | frozen; A2, A3 POST HOC | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:22; closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:54 |
| GCR1 | 2026-11-20 | Run F3C's gated collapse at the BBN line, self-gravity on, spherical. | NO VERDICT (numerical limit: KA6) / same; A2 POST HOC: FAILS AT S2 (raw) / FAILS AT S1 (blend) | KA6 u^3 1.5 to 9.9e4 vs <= 1e-6; R xi 5.6e4 to 2.35e6 vs coercive ~135 / 143; >= 99.8 % stays dust | frozen (SEAL.md); A1 before runs; A2, A3 POST HOC | closure_2026_11_20/GCR1_gated_collapse_run/RESULT.md:12-13, :17-26; closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:92-93 |
| CSK1 k = 2, 3 | 2026-11-21 | Caustic-count key: the law's layout after k centre passages. | FAILS AT H9 / FAILS AT H9 (graded word); second reading H7 / H9 MET ON THE RECORD'S EXACT-JUNCTION GRADES (FRAGILE) | H9 min f 0.6778 / 0.6777 (k 2), 0.5309 / 0.5307 (k 3) vs >= 1.004 / 1.050; H7 0.6528 / 0.6527, 0.4918 / 0.4916 vs <= 0.722 / 0.725 | frozen c840e258...; A1 POST HOC (KA4 implementation only) | closure_2026_11_21/CSK1_caustic_count_key/RESULT.md:13-16, :30-31 |
| CSK1 k = 1, 4, 5 | 2026-11-21 | Other passage counts (reported beside). | k = 1 FAILS AT H7 / H9; k = 4 and k = 5 FAIL AT H8rc | - | frozen | closure_2026_11_21/CSK1_caustic_count_key/RESULT.md:18 |
| RRG1 key screen | 2026-11-21 | Screen physical keys for the rearrangement at fixed mass. | NO KEY PASSES. | every key (null included) at 0.12-0.15 of the range vs 0.05 line | frozen 55078b61... | closure_2026_11_21/RRG1_rearrangement_budget/RESULT.md:23-24 |
| NED2 | 2026-11-20 | Numeric mutation search over 23,806 switch-key formulas. | SURVIVOR PENDING AUDIT / SURVIVOR PENDING AUDIT; every survivor PARTIAL (W1 ONLY) | 130 pass on both footings; 62 remain after A2 audit (POST HOC); 15,536 use a closed key | frozen ecb4a36f...; A2 POST HOC | closure_2026_11_20/NED2_second_law_mutation_search/RESULT.md:14-22 |
| NED3 | 2026-11-20 | Re-audit the two surviving mechanisms on framework-native fields (borrowed forest / KiDS lines). | mechanism 1 SURVIVES THE NATIVE LAYOUT / SURVIVES (strict reading CLOSED KEY); mechanism 2 SURVIVES / SURVIVES; No^2/rb does not | 14 of 23 formulas; 9 / 8 of 30; tag NATIVE FIELDS, BORROWED LINES | frozen 89d606ad...; A2 POST HOC | closure_2026_11_20/NED3_native_layout_audit/RESULT.md:9-10, :17-18 |
| NED4 | 2026-11-20 | Re-audit K3 and mechanism 1 with measured noise and a turnaround gate TA (TA added after the sheet). | K3 FRAGILE / FRAGILE; mechanism 1 with TA UNDECIDED / UNDECIDED; No^3/rb SURVIVES / SURVIVES | K3 fails by ~0.03 dex vs noise <= 0.01 in N2 | frozen 5428cdeb...; TA not part of SLR1's sealed sheet; A2 POST HOC | closure_2026_11_20/NED4_overdensity_reaudit/RESULT.md:10, :17-19 |
| NED5 | 2026-11-20 | Does a falling clock come to stand under No^3/rb? | Frozen label: NOT EVALUABLE on every footing and mass; reported beside: DOES NOT FORM | C-OFF 5.6 % / 7.0 % vs 5.4 % line; soft charge 0.1-4.4 % of the law's halo per bin; dust inside 60 r_M 1.9-3.2 M_b vs 59.5 | frozen 1b7717a3...; A2 POST HOC | closure_2026_11_20/NED5_formation_test/RESULT.md:11-15, :23-24 |

## 8. Mutation engines (11-22)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| SKE1 | 2026-11-22 | Engine over switch x sink x amplitude (60 non-control families) on the record's shell infall. | ENGINE WORD: NOT FOUND. HARNESS KA-C OPEN. | 0 of 60 families FORM both screening cells; unconverted charge 0.5-2.8 M_b inside R_k, RAR +0.11 to +0.23 dex (SLR1 H8 allows 0.19-0.33 M_b); no RESULT.md in folder | frozen 966142d4...; k = 1 rows AMENDMENT A2 POST HOC | closure_2026_11_22/SKE1_sink_switch_mutation_engine/ske1_report.out:799, :117; closure_2026_11_22/SYN_mutation_engines_2026_11_22.md:9-10 |
| SKA1 | 2026-11-22 | Search 99,938 local held-energy terms e(s_h, s_d, y). | NO TERM PASSES (Stage A). Stage B not reached. | G1 and G3 together 0 in both roots; adopted action misses the law by 0.355 dex once dust sits inside; R1 min eigenvalue -1.26; units a0 = 1 so same both footings | frozen 03a7b262...; A1 before the search | closure_2026_11_22/SKA1_action_term_mutation_engine/RESULT.md:8-17 |
| SKV1 | 2026-11-23 | Velocity-dependent coupling chi(u) + dust inertia, 858 terms. | NO TERM PASSES | G1 and G3m 0; relative mode grows 13-74 e-folds per transit; SKV1's RESULT.md is a byte copy of SKA2's | frozen 4e2f93c0... | closure_2026_11_22/SKV1_velocity_coupling_engine/RESULT.md:1, :4-5 |
| SKA2 | 2026-11-23 | Wide stabiliser scan, 83,846 terms (R0/R1 + up to two s_h^a s_d^b). | NO TERM PASSES; the coexistence lemma | R1 G1 and G3r 0, G1 and G3m 0; healthy terms >= 0.257 dex off the law; lemma e_hd = e_hh, health needs e_dd >= e_hh >= 1 | frozen c106ebc5... | closure_2026_11_22/SKA2_stabiliser_scan/RESULT.md:1, :5-10 |
| DLM1 (Lean) | 2026-11-23 | Certify the coexistence lemma, edge lemma, energy match and edge (T1-T9). | no lane word; Lean: main file exit 0, twin must fail; no RESULT.md in folder | theorems T1_law_forces_ehd ... T8_edge depend only on propext, Classical.choice, Quot.sound | not a graded lane | closure_2026_11_22/DLM1_delivery_mechanism_lean/compile.txt:1-8; closure_2026_11_22/DLM1_delivery_mechanism_lean/run_commands.txt:1-2 |
| SYN (synthesis) | 2026-11-22 | Read what the engines establish together. | "the caustic-count family cannot be the final answer for galaxies" (synthesis, not a lane word) | coexistence lemma; front must grow >= 1.39-1.45 from z 2.5 to 0.3; accretion-history ratio NOT computed | not a lane | closure_2026_11_22/SYN_mutation_engines_2026_11_22.md:17-25 |

## 9. Completions of the clock past the fold

### 9a. CPF1's own screen (2026-11-21)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| CPF1 (lane) | 2026-11-21 | Any completion that conserves the clock's charge and equals the existing clock where nothing has crossed. | NOT CONSTRUCTIBLE (charge) / NOT CONSTRUCTIBLE (charge) | Q_ta/M_b 1.1208 (ramp) / 1.5835 (at once), alt 1.1209 / 1.5836, 1.727 with self-gravity; C_law(R_k) 7.4-21.4 / 8.2-23.6 M_b; D <= 0.081-0.234 / 0.073-0.212 vs 0.794: BLOCKED in all 16 KiDS cells per footing | frozen da763658...; A1-A3 POST HOC | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:14, :33-36 |
| CPF1 under A2 | 2026-11-21 | Allow sign-indefinite charge (a negative layer outside R_k). | NOT CONSTRUCTIBLE: the law's layout inside R_k and the law's lensing level outside it cannot both hold | negative layer -7.5 to -19.7 / -8.4 to -21.9 M_b; exterior shows at most M_b (1 + 1.727) | POST HOC (A2) | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:15, :37-41 |
| CPF1 (a+) | 2026-11-21 | Envelope clock on the max-tau sheet. | SAME AS X14 C9 (adhesion) | max-tau sheet is always uncrossed (KA5: J = +1.64 > 0), so n = 0 everywhere | frozen | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:16 |
| CPF1 (a-) | 2026-11-21 | Envelope clock on the min-tau sheet. | FAILS AT H12 (the clock jumps at the caustics) | jumps by 1.27 in the 1D test | frozen | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:17; ELM13:203 |
| CPF1 (b1) | 2026-11-21 | Coarse-grained mean-frame clock, law gated by n >= k. | SAME AS SMF1 (S0b, Gauss) | - | frozen | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:18 |
| CPF1 (b2) | 2026-11-21 | Count-switched stiffness mu_K(n). | FAILS AT T* (PARTIAL (R0, W1, H12) under the opposite precedence, A3) | held charge at KiDS ceiling 0.08-1.5 % of the law's; needs mu = 8.2-26.5 per Mpc; pressure x >= 3.9e4 at fixed charge | frozen; A3 POST HOC | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:19; ELM13:204-207 |
| CPF1 (c) | 2026-11-21 | Stop each shell at its k-th apocentre. | SAME AS SWT1's switched law (T1); reaches T* inside R_k, then FAILS AT H9 | - | frozen | closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:20 |

### 9b. The 24 completions CPF1's inventory lists as already tried (verdicts as the inventory prints them)

| # | completion | verdict on the record (VERBATIM from inventory) | source file:line |
|---|---|---|---|
| A1 | K1(a1) multi-stream clock, charges summed into one law sector | FAILS AT W1, W2, W3 (H11 kept); turned-around charge <= 1.121 / 1.584 M_b | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:11 |
| A2 | K1(a2) one copy of action (A) per stream | FAILS AT H8 (labels never merge, law floor x = N - 1, +0.15 dex at N = 2), W1-W3 | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:12 |
| A3 | K1(b) regularising higher-derivative term (X14 C1) | FAILS AT H2 (window needs mu <= 0.2245 / 0.2138 per Mpc, where w(z 3400) = 0.9999), H11 (Mach 5.9-26.8), W1-W3 | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:13 |
| A4 | K1(c) dissipative completion (viscous clock settling by shock) | FAILS AT H11 (single-valued clock), W2 (VSH1: settles by shock but holds 1.4 M_b) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:14 |
| A5 | X14 C2 higher-spatial-curvature potential | FAIL (sheet kick unchanged; codim-1 needs C1) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:15 |
| A6 | X14 C3 native K(Q) pressure | FAIL (q_K <= 0.017: inert at the fold scale) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:16 |
| A7 | X14 C4 DBI / Born-Infeld, dRM caustic-free set | FAIL (c_s^2 = 1 - Q^2 < 0 on the dust branch) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:17 |
| A8 | X14 C5 complex scalar / Madelung wave | FAIL (needs rho_tau >= 0; quantum potential diverges where rho_tau crosses 0; extra DOF) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:18 |
| A9 | X14 C6 imperfect-dust f(Y/X^2, Z/X^3) | FAIL unless f = v3s's J | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:19 |
| A10 | X14 C7 vector / aether | FAIL (5 DOF; negative-energy mode) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:20 |
| A11 | X14 C8 multi-stream / kinetic | FAIL at DOF (infinite or N) and health (particle-like sector; O1 K6, K11) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:21 |
| A12 | X14 C9 adhesion / vanishing viscosity | FAIL: non-variational; merging of opposite-sign charge creates energy | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:22 |
| A13 | COL1 damped bracket (artificial viscosity) and at-rest bracket | same central fold (BREAKS DOWN); viscosity negligible for a harmonic core | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:23 |
| A14 | AKS1 Part T: local dissipation keyed on abs(A), frame-free viscosity | CLOSED (T1: an A-key reads only a held clock; T4 Gauss; T5 depth); D-V(h) reopened by VSH1 and closed on the amount | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:24 |
| A15 | QSG4 E2: a fold that dissipates eps_d = 0.01-1 of the infall energy | ROUTE CLOSED [EOS] (for seeds) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:25 |
| A16 | WV1 wave dust with a split charge (V1, V2) | STRUCTURE FAILS (V2 at FRW / focusing / no law; V1 window empty) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:26 |
| A17 | PAR1 parent action, branches B-Ts, B-Tm-fine, B-Tm-smooth | B-Ts EMPTY (theorem); B-Tm-fine survives only for a wave mass 4.2e-24 to 1.84e-23 eV; B-Tm-smooth left open, then closed by SMF1 | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:27 |
| A18 | SMF1 smooth-frame parent | STRUCTURE FAILS at S0: S0b Gauss, S0c starvation | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:28 |
| A19 | LFS1 leafwise flux supply | ILL-POSED (Gauss neutrality; static halo cannot grow) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:29 |
| A20 | Multistream constitutive closure (MC27) | NOT DERIVED: stream stress does not close at the density; no coefficient selected | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:30 |
| A21 | Multistream relaxation mechanism (MS27), gated BGK | OPEN / conditional: a vanishing collision rate leaves free-streaming heat flux; endpoint not fixed; free rate constant alpha | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:31 |
| A22 | CCT014 adaptive radial Hamilton-Jacobi wave carrier | numerical: no trustworthy remnant (phase-occupancy gate violated) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:32 |
| A23 | AC2q post-fold weak / BV continuation (PF07-PF18) | OPEN: no uniquely selected singular continuation; small BV clock jumps excluded locally; a fed clock/boost sheet cannot grow from zero charge (PF11) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:33 |
| A24 | NED5 / GCR1 formation runs of a standing layout from infall | DOES NOT FORM / NO VERDICT, FAILS AT S1-S2 (post hoc) | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:34 |

Inventory also names 9 items that presuppose a completion (B1-B9, INVENTORY.md:40-48), e.g. B5 CSD1 "SHORT: the flow
delivers 1-7 % (S-seed), 2-12 % (S-cos)" (:44) and B9 FLD1 "DOES NOT reach the KiDS windows" (:48). Note: A21 and A23
are printed OPEN in the inventory, not closed; CPF1's charge theorem covers them only if they conserve charge and equal
the clock before the fold.

## 10. Junctions and layout

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| JNC1 FZS1 | 2026-11-21 | Rescaled junction (s x law inside R_set). | EXCLUDED BY T2 / EXCLUDED BY T2 | s differs from 1 by > 1e-3 on 1689 of 1690 / 1784 of 1790 rows | frozen 22810b75...; no amendments | closure_2026_11_21/JNC1_which_junction/RESULT.md:13, :26-27 |
| JNC1 XJ1, H | 2026-11-21 | Exact junction; hybrid (draw stopped at R_zv). | NOT DECIDED / NOT DECIDED | missing: interface velocity, lambda and P at the junction, delivered-charge history | frozen | closure_2026_11_21/JNC1_which_junction/RESULT.md:14, :16, :19-22 |
| JNC1 BJ1 | 2026-11-21 | Charge-budget junction. | NOT DECIDED / NOT DECIDED; as the caustic rule's junction EXCLUDED BY T2k | - | frozen | closure_2026_11_21/JNC1_which_junction/RESULT.md:15 |
| JNC1 (lane) | 2026-11-21 | Which junction does the adopted action select? | NOT DECIDABLE FROM THE ACTION / NOT DECIDABLE FROM THE ACTION | heavy run designed, not run | frozen | closure_2026_11_21/JNC1_which_junction/RESULT.md:17, :106 |
| HYF1 | 2026-11-21 | Hybrid junction on the Lyman-alpha forest at flux level. | HYBRID HOLDS THE FOREST AT CAUSTIC 2; HYBRID HOLDS THE FOREST AT CAUSTIC 3 | D 0.17621 (0.0327) / 0.22184 (0.0306) at k 2; 0.063466 (0.0138) / 0.07499 (0.0108) at k 3; gate 4; "HOLDS means not excluded in this build" and "does not say the action delivers this layout" | frozen eb42065e...; no amendments | closure_2026_11_21/HYF1_hybrid_junction_forest/RESULT.md:8-10, :16-17 |
| ESW1 part B | 2026-11-23 | Hybrid H1 at the fold (k = 1) on the forest. | FOREST ROW HOLDS AT FLUX LEVEL, not fragile | 7.0x less change than XJ1's exact junction at the fold | frozen 605d5cb3... | closure_2026_11_21/ESW1_early_switch_k1/RESULT.md:17, :27-28 |

## 11. Payment / energy ledger

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| PAY1 | 2026-11-20 | Energy ledger of the dust-to-halo conversion. | Frozen word: NO VERDICT. Amended word (POST HOC): ENDOTHERMIC BEYOND X_0 | X_0 = 2.3668 M_b; halo to 60 r_M +27.27 M_b v_f^2 vs settled dust; +10.04 to +23.54 vs loosest dust today (four masses, both footings) | frozen (SEAL.md); A1 POST HOC | closure_2026_11_20/PAY1_conversion_energy_ledger/RESULT.md:11-15, :22-24 |
| PAY3 | 2026-11-20 | Rebuild PAY1 blind under corrected sealed criteria. | ENDOTHERMIC BEYOND X_0 | X_0 = 2.3667676 M_b; D_vir(59.5) +27.2731; payers at 59.5: baryon binding SHORT (x 46.4, x 9.28), supernovae SHORT (x 1.87), latest infall SHORT (x 7.30) | frozen (SEAL.md), nothing amended | closure_2026_11_20/PAY3_blind_ledger_rebuild/RESULT.md:11-15, :34-35 |
| MBS1 screen of C* | 2026-11-21 | Screen candidate C* (CMB-cold fall to k crossings, switch, re-partition into div P, energy channel) on the requirements. | CANDIDATE (tier T0) / CANDIDATE (tier T0); "CANDIDATE is never a result" | T*(ii) D 0.780-1.423 (10/16) / 0.708-1.287 (12/16); bill 3.485-6.393 / 3.483-6.394 M_b v_f^2; under A1 (POST HOC) T0 holds in 0/16 at 2.6 Gyr | frozen 278eb3b3...; A1 POST HOC | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:13-18, :117-121 |
| ACT2 / SNK1 bill | 2026-11-21/23 | Size of the switch work and the sink removal. | (see ACT2, SNK1 rows) | W_sw 3.3-10.2; SNK1 sink removes 26-55 M_b v_f^2 per galaxy where dwarfs are delivered | as in those lanes | closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:13; closure_2026_11_21/SNK1_crossing_energy_sink/RESULT.md:29-30 |

## 12. Amount and delivery (supply into R_k)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| AMW1 | 2026-11-20 | Same arithmetic, same lenses: is the amount wall W2 form-B-specific? | NO VERDICT / NO VERDICT (frozen rule 4); like-for-like readings W2 SPLITS | census Q 0.820 (form B count) vs 1.023 / 0.968 (LCDM fit), line 0.9085 ("compares a prediction to a fit. It is not a result in the framework's favour"); missing input f_gal to better than +-0.017 | frozen (SEAL.md); A1 before outputs; A2 POST HOC | closure_2026_11_20/AMW1_amount_wall_same_rules/RESULT.md:11-16; closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:72 |
| SLR2a K1 (W2 bound) | 2026-11-20 | Charge inside turnaround for any K1 completion. | Every K1 completion fails (No candidate survives) | Q_ta/M_b <= 1.121 (ramp), 1.584 (at once), both footings; need 59.49 / 59.50, short x37.6 | frozen | closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:10, :29-34 |
| RRG1 | 2026-11-21 | Does the gathered reference layout hold enough charge inside r_ta to fill the law inside R_k? | k = 3 REARRANGEMENT ALLOWED; k = 2 MIXED; footing word MIXED / MIXED | phi_ta k 2 +0.4451 to -0.1019 / +0.5351 to -0.0805; k 3 +0.3018 to -0.0786 / +0.3670 to -0.0628; no row needs new charge; reference is N-body-calibrated (LCDM-like) | frozen 55078b61...; A1 POST HOC reported only | closure_2026_11_21/RRG1_rearrangement_budget/RESULT.md:12-19 |
| RTN1 | 2026-11-21 | C*'s supply from the record's own law-off infall instead of the reference. | NO VERDICT (MUTATE M1 did not bite) / NO VERDICT; graded word behind it SUPPLY SHORT | D_k 0.120-0.317 / 0.111-0.285 at F_b 0.0909; 0.086-0.179 / 0.076-0.157 at F_b 1; no F_b window | frozen d76cc24f...; A1 POST HOC (x 10: DEPENDS ON RETENTION) | closure_2026_11_21/RTN1_candidate_supply_retention/RESULT.md:13-22 |
| XCF1 | 2026-11-21 | How much of the law's demand inside R_k has crossed k times (shell machinery). | NO VERDICT (MUTATE did not bite); graded TOO LITTLE HAS CROSSED; A1 NOT MET; W1 NOT MET AT z 3 | f_k 0.020-0.051 / 0.018-0.047 (16/16); seed-only infall gathers 1.55 M_b inside R_ta; the reference fraction NOT COMPUTABLE here | frozen a205da55...; P1 POST HOC | closure_2026_11_21/XCF1_crossed_fraction/RESULT.md:10, :16-19, :31 |
| MBS1 route A | 2026-11-21 | The clock falls as CMB-cold dust until its k-th crossing. | OPEN BUT COSTS R1.7 + B + R3 + R2.7 | reference 59.5 inside r_ta, s_k 0.71-1.42 | frozen | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:85 |
| MBS1 route B | 2026-11-21 | Conversion dust part -> held part, N kept. | CLOSED alone (CPF1); REQUIRED with A | alone <= 1.73 M_b (M3: D 0.07-0.23) | frozen | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:86 |
| MBS1 routes D2, D4, D6, D7 | 2026-11-21 | Negative layer; outer field without held charge; regime switch keyed otherwise; bracket premises. | CLOSED (CPF1 A2, SWT1 T1); CLOSED (SHP1, H8); CLOSED (MK1, TK1, AKD1, REL1, A.R33, PIK1/2, SV5, C43-C46); NOT AN ESCAPE (SLR2a A1) | D2 exterior 5-28 % of the law at 100 kpc; D4 C_R/M_b 10.5-16.7 inside R_k vs f <= 0.33 / 0.19; D7 self-gravity x1.54 vs x4.3-13.7 needed | frozen | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:89, :91, :93, :94 |
| MBS1 route D3 | 2026-11-21 | Non-spherical accretion, mergers. | OPEN (bounded by A) | not computed | frozen | closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:90 |
| GCR1 delivery | 2026-11-20 | Delivered charge in F3C's gated collapse. | (lane NO VERDICT; see section 7) | Y at 60 r_M 2.4-3.3 (z 10), 6.4-8.3 (z 30); 16-24 / 44-50 with 91 % baryons removed; at most 56.6 vs 59.5 | as GCR1 | closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:94-98 |

## 13. Dwarf delivery

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| DRQ1 spec | 2026-11-22 | What the missing dwarf ingredient must be. | DWARF DEFICIT CONFIRMED (8 / 8 dwarf cells SHORT) / same; scaling CARRIED BY THE LAW'S X(x_k) | dwarfs miss 4-13 M_b inside R_k (D 0.53-0.78); 0.10-0.26 dex too little g | frozen d686f731...; three POST HOC amendments, none changing a word | closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:16-17, :23-24 |
| DRQ1 screen | 2026-11-22 | Screen of candidate ingredients (a1)-(f5). | NO CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES | (a1) CANNOT; (a2) NOT EVALUABLE ON PAPER; (b1) ALREADY CLOSED; (b2) NOT EVALUABLE ON PAPER; (c) NOT EVALUABLE ON PAPER; (d) CAN MEET THE SPEC (BELOW THE RECORD'S F_b FLOOR), F_b,req 0.030-0.060 vs floor 0.0909; (e1), (e2), (f1)-(f5) CANNOT | frozen | closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:18, :136-148 |
| ESW1 part A | 2026-11-23 | Switch at k = 1 (the fold) for dwarf delivery. | FOREST HOLDS BUT DWARFS SHORT / same; A: DWARFS SHORT (4 of 4) | median D_1 at E3: 9.4 z 0 0.766 / 0.695; 9.0 z 0 0.482 / 0.438; every finer softening lowers D_1 5-10 % | frozen 605d5cb3...; A1 operational only | closure_2026_11_21/ESW1_early_switch_k1/RESULT.md:15-16, :48-55 |
| SNK1 | 2026-11-23 | Crossing-triggered energy sink for the dwarf deficit. | SINK DELIVERS BUT OVERSUPPLIES GIANTS (eps 0.5) / SINK SHORT | gain at 10.45 (2.34-3.86 at eps 0.5) >= gain at 9.0 (1.55-2.09); eps_mid 0.131 leaves 9.0 at D_ext 0.53-0.68 | frozen afd81b78...; A1 before graded numbers | closure_2026_11_21/SNK1_crossing_energy_sink/RESULT.md:14-17, :24-33 |
| EFD1 | 2026-11-23 | Earlier dwarf formation (small-scale boost of the linear spectrum). | NO VERDICT (part-B known answer KA-M fails); behind it BOTH FAIL / same | A3 dwarfs 1.09-1.84 but giants 1.53 / 1.90 (canonical, z 0) and 1.38 / 1.72 (alt); at A2 FOREST BROKEN D ~ 26,000 vs gate 4 | frozen 12c38af0...; A1 before numbers; A2 POST HOC | closure_2026_11_21/EFD1_earlier_dwarf_formation/RESULT.md:14-17, :21-24 |
| CLA3 | 2026-11-22 | Clumpy assembly for dwarfs at exact mass, resolved. | NO VERDICT on both footings, and behind it NOT RESOLVED; scatter SCATTER TOO LARGE | rung-0 9.0: 0.70-0.76 / 0.64-0.69; finest rung dwarfs 0.57-0.74 / 0.51-0.67; scatter 0.100 dex vs 0.054 | frozen 72301d36...; P1 POST HOC | closure_2026_11_21/CLA3_clumpy_dwarf_delivery/RESULT.md:12, :28, :30-35 |
| CLA4 | 2026-11-22 | Is CLA3's fall with softening two-body relaxation or physics? | NO VERDICT on both footings (KA-S fails), and behind it NOT DECIDED | fall -17.7 % over six seeds; 4x N moves D +0.6 % (mean), 95 % bound +11 % vs PHYSICAL line +7.6 % | frozen 09dc0208...; A1, A2 before numbers; A3 POST HOC | closure_2026_11_21/CLA4_relaxation_or_physics/RESULT.md:12, :24-29 |
| DTR1 | 2026-11-22 | Can SPARC rotation curves see the dwarf shortfall? | Frozen word: NO VERDICT on both footings; under POST HOC A2: R INVISIBLE IN ROTATION CURVES; P VISIBLE BUT CONSISTENT (not robust) | truncation at median 3.95 / 3.18 x R_last (canonical, k 2 / 3); one galaxy (DDO170, k 3) cut inside its last point | frozen 3b06362b...; A2 POST HOC | closure_2026_11_22/DTR1_dwarf_truncation_sparc/RESULT.md:3, :7-14, :25-28 |
| GLR1 | 2026-11-21 | Held charge's response when a galaxy loses gas after the charge stands. | NO VERDICT (KA-S2, KA-T, KA-T2 fail); DERIVED: PUFF (EXACT) for slow loss; HISTORY DOES NOT CLOSE THEM; NR's CLASS-LEVEL SUCCESS IS LOST | slow edge G1 UFD +0.584 / +0.546 FAIL HIGH; fast edge leaves the solvable domain in 154 of 272 cells | frozen 0b5cc1d5...; A1 before numbers; A2-A4 POST HOC | closure_2026_11_21/GLR1_held_charge_gas_loss_response/RESULT.md:15-24; ELM13:249-259 |
| G3C1 (Lean) | 2026-11-23 | Certify the state of gap 3 (dwarf masses). | no lane word; 12 theorems exit 0, mutant fails; "gap 3 is open at dwarf masses" | no mass-independent gain meets both the dwarf floor and giant ceiling; boost that delivers dwarfs oversupplies giants | not graded; no RESULT.md (README only) | closure_2026_11_21/G3C1_gap3_state_certificate/README.md:3-4, :16-20 |

## 14. Clumpy assembly (law-off dust phase before the switch)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| CLA1 | 2026-11-21 | Isolated-patch N-body runs: does hierarchical assembly of law-off cold dust deliver the law's demand inside R_k? | Lane word: NO VERDICT on both footings; graded STILL SHORT / STILL SHORT | KA2, KA4, KA5 fail; softening x 2 moves F -10.5 to -14.9 % (limit 10 %); superseded by CLA2 | frozen acbed229...; A1 POST HOC; P1 POST HOC | closure_2026_11_21/CLA1_clumpy_assembly_inner_halo/RESULT.md:11-24 |
| CLA2 | 2026-11-22 | Clean rerun of CLA1, each halo graded at its own mass. | Lane word: NO VERDICT on both footings; behind it NOT RESOLVED; graded HIERARCHICAL ASSEMBLY DELIVERS / DELIVERS EXCEPT DWARFS | three alt 9.4 cells 0.77-0.79; smooth control STILL SHORT; POST HOC P1 fit at log M_b 9.4: 0.73-0.75 / 0.66-0.68 vs 0.794; crossed fraction 0.81-0.96 | frozen a37ee16a...; A1-A5 before graded numbers; P1 POST HOC | closure_2026_11_21/CLA2_clumpy_assembly_clean/RESULT.md:12-25, :28-32 |

## 15. Seeds (QSO1 and the fold)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| QSG1 | 2026-11-19 | Raw-data pin of A2744-QSO1; is it an LCDM stronghold? | NOT A STRONGHOLD. | z 7.0451; dynamical log M_BH 7.7 +- 0.3; web numbers PROVISIONAL | frozen 51172ee4...; A1 disclosed | closure_2026_11_19/QSG1_qso1_raw_data_stronghold/RESULT.md:86 |
| QSG2 | 2026-11-19 | Seed timing of QSO1 under form B vs LCDM, same pipeline. | TIMING MET; vs LCDM TIED (light, 1e4, 1e5 seeds, both footings) | sigma8 0.8405 / 0.8429 vs 0.8119; coldness needed: every channel met at the BBN line 8.9e6 per Mpc | frozen 6293def6...; no amendment | closure_2026_11_19/QSG2_form_b_seed_timing/RESULT.md:9-18 |
| QSG3 | 2026-11-19 | Can the clock's central fold seed a black hole? | H-FOLD EXCLUDED / H-FOLD EXCLUDED (canonical / alt). NOT ADOPTED. | cap a0 x area/(4 pi G): 671 / 815 Msun inside 1 pc; fits inside its Schwarzschild radius only above 1.6e23 / 1.3e23 Msun | frozen e7d78f81...; A1 POST HOC (before graded numbers) | closure_2026_11_19/QSG3_clock_fold_seed/RESULT.md:10-16 |
| QSG3R | 2026-11-19 | Blind twin of QSG3. | H-FOLD EXCLUDED / H-FOLD EXCLUDED (canonical / alt). NOT ADOPTED. | best case 1.0e-3 of what is needed inside 1e3 R_s | frozen d9963fbb...; A1 before KA2 numbers | closure_2026_11_19/QSG3R_blind_fold_seed/RESULT.md:9-14 |
| QSG4 | 2026-11-19 | Escape routes past QSG3: dust core, dissipative folds, fold as trigger. | H-FOLD+ EXCLUDED / H-FOLD+ EXCLUDED (canonical / alt). NOT ADOPTED. E1 ROUTE CLOSED [EOS]; E2 ROUTE CLOSED [EOS]; E3 ROUTE CLOSED [trigger] | E1 needs mu_K 8.6e14 / 8.6e13 / 8.6e12 / 1.7e11 per Mpc for 1e4 / 1e5 / 1e6 / 10^7.7 Msun; E2 <= 1.3e-7 of the mass inside R_S; E3 0.26 / 0.27 of the needed shock speed | frozen 223c2239...; A1, A2 code corrections (POST HOC, disclosed) | closure_2026_11_19/QSG4_fold_seed_escape_routes/RESULT.md:12-18 |
| HSD1 | 2026-11-20 | Does the law's floor mass make heavy seeds that LCDM's route does not? | ALLOWED ONLY IF the seed-making fraction ... lies in [1.4e-6, 6.0e-2] (canonical) / [1.3e-6, 5.9e-2] (alt) ...; NOT ADOPTED; counted-once reading SAME | LCDM's own window [5.6e-6, 7.2e-2] | frozen 78ec820c...; A1 POST HOC | closure_2026_11_20/HSD1_law_floor_heavy_seeds/RESULT.md:12-13, :16-17 |
| HSD2 | 2026-11-20 | Settling heat as a native H2 suppressor for heavy seeds. | ALLOWED ONLY IF the whole halo's deep-well settling energy lands only on the central 1e6 Msun of gas, timed to its collapse (NOT ADOPTED). vs LCDM: SAME heavy seeds | cluster cap eps_h <= 0.0126, 22 times too little (14-36 across brackets); same on both footings | frozen 9c105b37...; no amendment | closure_2026_11_20/HSD2_settling_heat_h2_suppression/RESULT.md:9-15 |

## 16. Charge rules for diffuse systems and clusters (11-19 charge-delivery lanes)

| lane id | date | what was tried | verdict word, VERBATIM | deciding number(s), canonical / alt | frozen or POST HOC | source file:line |
|---|---|---|---|---|---|---|
| CDT1 | 2026-11-19 | Can form B's own charge machinery produce the diffuse-system (HUD) deficit? | NO. ("The record's charge machinery cannot produce the deficit.") | HUDs -0.64 / -0.68 dex vs matched SPARC +0.005 / -0.03 (101 of 105 matched) | candidates frozen (CANDIDATES_FROZEN.md, 13:12 EST); A1 POST HOC (mutation branch) | closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md:1, :10-17 |
| GLC1 | 2026-11-19 | Does the required cold dark energy charge follow the gas lost, q = d^-p? | Frozen answer: HS, no single p. | pooled p +0.80 +- 0.07, chi2 37.1 / 3; XXL p -0.12 +- 0.22; "a statement, not a prediction" | frozen (FROZEN_SHA256.txt); A1-A3 POST HOC disclosures | closure_2026_11_19/GLC1_required_charge_vs_gas_lost/RESULT.md:1, :12-14 |
| GLC2 G1-G4 | 2026-11-19 | Charge of expelled gas: "charge = X x baryons that fell in", four ways to fix "fell in". | G1 NOT PREDICTIVE; G2 BREAKS KiDS ... [STRAINS LoCuSS, CCCP, CLASH] [FRAGILE ...], on both footings; G3 NOT PREDICTIVE; G4 NO VERDICT | G2 KiDS G-OUT-all Z -6.8; eRASS1 x HSC -0.032 +- 0.028 PASSES | candidates frozen; no amendments | closure_2026_11_19/GLC2_charge_of_expelled_gas_rule/RESULT.md:12-15, :19-24 |
| GLC3 | 2026-11-19 | Recompute the charge with measured outskirts gas (model M1). | DOES NOT CLOSE [FRAGILE: the P24 gas variant BREAKS X-COP; IMF x1.78 stars BREAK KiDS G-OUT-all] | HSC L_out +0.152 -> +0.141 (STILL FAILS) | frozen; A1 before any number | closure_2026_11_19/GLC3_where_the_gas_went/RESULT.md:1, :7 |

---

## Rows per theme

1 creating charge / outside sources 11; 2 switch engines 20; 3 outlets / sinks 7; 4 shock routes 10; 5 edge and tail 12;
6 conversion at a front 10; 7 keys for the stiffness 16; 8 mutation engines 6; 9a CPF1 screen 7; 9b CPF1 inventory 24;
10 junctions 6; 11 payment / energy ledger 4; 12 amount and delivery 10; 13 dwarf delivery 10; 14 clumpy assembly 2;
15 seeds 7; 16 charge rules 4.

---

## List 1: closed keys for the stiffness (with source lines)

From SLR1 section 4 (closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md):
1. The clock offset Q - 1 alone (MK1, MK2, DT2, KR1, KR2, KD1, QX6) - :54
2. The clock's expansion theta (TK1; CFG944 Theorem G) - :54
3. The clock's acceleration as a falling stiffness (AKD1) and relative to the baryons (REL1) - :55
4. The law's halo density Pi as a flat gate (PIK1, PIK2, CP02: the specified implementations) - :55-56
5. Time-only switches of every form (SV5: A.R11 vs A.R12) - :56
6. The sector's own density (A.C15-A.C22; A.R33) - :57
7. Potential depth - :57
8. Every measured host property as a switch (A.C43-A.C46; SK1 spin) - :57-58
9. Switches multiplying the law, walls and envelopes (SWT1 class) - :58
10. Late conversion, warm components, late warmth (SS1-SS4, WM1, GRW1) - :59
11. Couplings to matter or dark energy (R541A-E, A.C26, A.C38-A.C40) - :59-60
12. Material, contact and edge media (ELA1, FINAL-7, NBC1, EDG1) - :60
13. Supply routes for the amount (LFS1, SMF1, VCC1, CSD1, VSH1's amount) - :60-61
14. Listed nonlocal and memory kernels (FA3) - :61
15. Particles, PBHs, compact remnants - :61-62
16. The fold as a seed (QSG3, QSG4) - :62

Added by MBS1 R8 (closure_2026_11_21/MBS1_what_the_mechanism_must_be/REQUIREMENTS.md:117-119): dark energy -> new mass
(CBK1); black-hole scaling (BHL1/BHL2); rescaled junction (CSK1/JNC1); envelope clocks (CPF1 (a)); mean-frame clock
(CPF1 (b1) = SMF1); count-switched stiffness alone (CPF1 (b2): FAILS AT T*); stop at apocentre (CPF1 (c) = SWT1).

Keys declared closed inside later lanes:
- A psi-keyed switch (where psi leaves the costless range) "is keyed on psi, not on the count, which is a closed depth
  key" - ELM13:373-374 (STP1 C-B0; closure_2026_11_22/STP1_stopping_term/RESULT.md:17).
- Eulerian order parameter tilted by theta, density, acceleration or offset: ALREADY CLOSED (TK1, R33, AKD1 / REL1,
  MK1) - closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:14.
- Lagrangian label keys mu_K(J), mu_K(det dX): ALREADY CLOSED (ACT2 (V); own density R33) - same file :17.
- The stream-fraction key: "CLOSED AS A COUNT KEY (DSW1 C1D, NG-E)" - closure_2026_11_22/HRE1_held_region_edge/RESULT.md:18.
- A tuned mu_K(r) "keyed on depth and own charge, both closed keys (MBS1 R1/R8)" - closure_2026_11_22/NDT1_negative_dust_tail/RESULT.md:20.
- A field part counted once "must be (L-N)_+ ... keyed on the element's own density, a closed key (MBS1 R1 / R8)" - ELM13:745-746 (DEC1).
- NED3 strict reading: a time factor is a closed key, so mechanism 1 and the mixed group read CLOSED KEY -
  closure_2026_11_20/NED3_native_layout_audit/RESULT.md:17, :19; NED4 strict column CLOSED KEY - closure_2026_11_20/NED4_overdensity_reaudit/RESULT.md:18.
- SLR2b: K3's tau-free form G rho_b / theta^2 "is a theta key (TK1, Theorem G) and is not screened" - closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:31.
- MBS1 R1.6 restates the switch key "may not be offset, expansion, acceleration, own density, flat Pi, time, depth, host
  property" - closure_2026_11_21/MBS1_what_the_mechanism_must_be/REQUIREMENTS.md:50.
- The count key itself is "the only open key for the switch (CSK1 / CPF1)" - closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:30;
  SYN reads the caustic-count family as unable to be "the final answer for galaxies" - closure_2026_11_22/SYN_mutation_engines_2026_11_22.md:19.

## List 2: requirements a working mechanism must meet

SLR1 walls and rows (closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md):
- W1 constant: stiff early (mu_K >= 198 cold by z 3400; >= 8.89e6 per Mpc BBN, >= 2.30e6 if stiff energy = all
  radiation) and nearly inert in galaxy wells (KiDS host-free <= 1.00 / 0.77, SPARC <= 7.08 / 5.62, groups 0.91-1.51 /
  0.76-1.38, Saturn <= 6.22e3, CP02 ~450 per Mpc), same offset Q - 1 ~ 1e-6 - :17
- W2 amount: halo 59.5 M_b to ~60 r_M (KiDS rejects 5.41 at +4.85 / +4.93 sigma); cosmic 5.41; delivered 1.06 (flow),
  1.4 (VSH1); 1-12 % at caustics; baryon loss excluded by GAS1 - :18
- W3 compactness: polarization charge <= a0 x area / (4 pi G); 671 / 815 Msun inside 1 pc - :19
- Keep rows H1 CMB share 5.41 (:25); H2 dust-like by z_on >= 5e4, w(z 3400) <= 0.01 (:26); H3 BBN stiff <= 0.067 of
  radiation (:27); H4 seeds cold on minihalo scales (:28); H5 growth / CMB lensing, F_web <= 0.0048 / 0.0044 (:29); H6
  T^2(k 1 h/Mpc, z 0) >= 0.835 (:30); H7 forest, settled radius f <= 0.70 (:31); H8 SPARC extra mass f <= 0.33 / 0.19,
  rms 0.0563 / 0.0558 (:32); H9 KiDS late types 1.270 +- 0.207 / 1.161 +- 0.189 x law, isolated <= 0.05 dex at 100-300
  kpc (:33); H10 Solar System (:34); H11 Bullet collisionless (:35); H12 health (:36); H13 dark-ages gas <= 1 % by z 20
  (:37); H14 xi in [-0.0035, +0.0011] (:38).
- Targets T1-T7 (should fix, never gates): clusters, groups, early types ~1.75 x law, hot/cold step, diffuse dwarfs
  (HUDs -0.64 / -0.68), outer cluster shear, lensing amplitude - :44-50
- Screening rule: SURVIVES only if every reached H row is met on both footings, W1-W3 are answered, and no section-4
  key is used; W1 without W2 is PARTIAL (W1 ONLY) - :77-80

MBS1 requirements (closure_2026_11_21/MBS1_what_the_mechanism_must_be/REQUIREMENTS.md):
- R1.1 cold by z 3400, mu_K >= 198.25 per Mpc (:45); R1.2 BBN mu_K >= 8.89e6 (>= 2.30e6) (:46); R1.3 seeds met at BBN
  line (:47); R1.4 inert in held wells, <= 1.00 / 0.765 KiDS, <= 7.08 / 5.62 SPARC (:48); R1.5 no single mu_K meets R1.2
  and R1.4, gap x8.9e6 / x1.2e7 (:49); R1.6 closed switch keys (:50); R1.7 count-keyed stiffness passes H12 for
  mu_in > 0, degenerate as mu_in -> 0 (:51).
- R2.1 C_law(R_k) 7.38-21.41 / 8.16-23.58 M_b (:57); R2.2 N(< R_fold) <= Q_ta, 1.1208 / 1.5835 (alt 1.1209 / 1.5836),
  1.727 self-gravity (:58); R2.3 D <= 0.081-0.234 / 0.073-0.212, BLOCKED 16/16 (:59); R2.4 negative layer -7.5 to
  -21.9 M_b (range spans both footings), exterior 5-28 % (:60); R2.5 reference layout 59.5 inside r_ta, s_k 0.49-1.67
  (:61); R2.6 rearrangement phi_zv +1.35 to -0.27 (k 2), +0.83 to -0.19 (k 3) (:62); R2.7 fair share needs F_b 0.0909
  (excluded), C_law only needs F_b <= 0.229-0.733 (range spans both footings) (:63); R2.8 the clock's own flow delivers
  1-7 % / 2-12 % (:64).
- R3.1 held charge does not bind itself, U_rep > 0 (:70); R3.2 X_0 = 2.366767551578 M_b (:71); R3.3 D_vir(59.5) =
  +27.2731 M_b v_f^2, D_ta +10.04 to +23.54 today (:72); R3.4 X_ta 16.47-25.96 (13.8 Gyr), 7.64-12.16 (2.6 Gyr) (:73);
  R3.5 payers baryon binding 0.0216 / 0.1078 SHORT, supernovae 0.534-3.300 SHORT above log M_b 9.4 (provisional), vacuum
  not a payer in the action (:74); R3.6 support field beyond the edge forced (:75).
- R4.1 DE -> new mass EXCLUDED BY DESI (:81); R4.2 xi in [-0.0035, +0.0011] (:82); R4.3 a dust -> held change keeps N,
  CBK1 does not apply, proviso if the vacuum pays (:83).
- R5.1 mass-only within DWF1's weak trends (:89); R5.2 no black-hole key (:90); R5.3 no host-property switch (:91); R5.4
  any rearrangement key reduces to M_b, s_k ~ M_b^0.130-0.135 (:92).
- R6.1 law unscaled inside R_2 / R_3, abs(log10 D) <= 0.10 (:98); R6.2 extra charge drawn locally (HYF1) (:99); R6.3
  action does not select the junction (:100); R6.4 SPARC radii inside R_2 and R_3 (:101).
- R7 H1-H14 by reference; a non-variational completion must not create energy; W3 cap (:105-109).
- R8 closed keys (:113-119).
- MBS1 RESULT: what it must be, (i) fall as CMB-cold self-gravitating dust until k crossings, (ii) switch the stiffness,
  (iii) move the charge from mu_K^2 h / K into div P keeping N, (iv) hand over 3.5-6.4 M_b v_f^2 (settled) or absorb
  0.5-2.0 (first orbits) - closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:22-27. CPF1 premises P1-P7 -
  same file :73-81.
- Later lane requirements: momentum part (edge tension) 0.44-0.48 / 0.490-0.497 of a column weight must be carried
  (closure_2026_11_22/MDF1_mass_defect_payment/RESULT.md:17; closure_2026_11_22/STP1_stopping_term/RESULT.md:20); a
  transition to the static held law needs an energy outlet or phase mixing (RAD1 Part 0(a), closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:18);
  a named escape must drop E2 with a radiation continuum taking at least about 1.3 v_f^2 per unit charge, or drop E4
  (ELM13:410-414); a front's reach must grow by >= 1.39-1.45 from z 2.5 to 0.3 (closure_2026_11_22/SYN_mutation_engines_2026_11_22.md:22-23;
  closure_2026_11_22/FTL1_front_tilt/RESULT.md:3); dwarf ingredient must grow toward low mass like X(R_k/r_M), vanish at
  log M_b 10.2 / 10.4, turn negative above (closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:127-130); support held
  charge can carry is bounded, delta/y <= 0.22 for the 0.054 dex line (ELM13:679-680, PMX1).

## List 3: what the lanes themselves flag as NOT COMPUTED, OPEN, NOT EVALUABLE, or the one opening left

- ELM13 v1.3 open problem, "stated without a verdict": which premise must change - the switch reading, the identity that
  gravity sees the conserved charge (NDT1), or the reading of the large-radius lensing (KiDS); plus the dwarf end (DTR1)
  and the hosted dwarfs' excess (GLR1) - ELM13:846-849.
- CPF1's one opening (not graded): cold dark energy still cold so the cosmic share can arrive, needing retained F_b <=
  0.253-0.733 / 0.229-0.663 and an energy sink - closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:44-47; ELM13:217-220.
  Non-spherical accretion and mergers "Not computed" - same RESULT.md:48; MBS1 D3 "OPEN (bounded by A)" -
  closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md:90; route A "OPEN BUT COSTS R1.7 + B + R3 + R2.7" - :85.
- CPF1 inventory A21 (MS27) "OPEN / conditional" and A23 (AC2q post-fold) "OPEN" - closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:31, :33.
- CPF1 H11 not computed for (b) or (c) - closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:114, :150.
- JNC1: XJ1, BJ1, H NOT DECIDED; T3 interface conditions NOT EVALUABLE; heavy run "designed, not run" -
  closure_2026_11_21/JNC1_which_junction/RESULT.md:14-17, :75, :106.
- CSK1 H12 NOT SCREENABLE (a passage count needs a multi-stream description); H11 not computed -
  closure_2026_11_21/CSK1_caustic_count_key/RESULT.md:48-49.
- ACT2: the vacuum is the one channel not closed; H9, H11, H13 not computed -
  closure_2026_11_21/ACT2_candidate_action_term/RESULT.md:13, :123.
- DEX1 (ii-b) needs a non-canonical dark energy, not tested; front-momentum size not computed -
  closure_2026_11_21/DEX1_dark_energy_exchange_term/RESULT.md:120, :123.
- DRQ1: (a2) sink, (b2) local draw, (c) earlier formation NOT EVALUABLE ON PAPER -
  closure_2026_11_21/DRQ1_dwarf_requirement/RESULT.md:137, :139, :140. SNK1 then reads (c) as "the last open route on
  paper" - closure_2026_11_21/SNK1_crossing_energy_sink/RESULT.md:38-39; EFD1 then returns NO VERDICT, behind it BOTH FAIL,
  for the boost family it ran - closure_2026_11_21/EFD1_earlier_dwarf_formation/RESULT.md:14.
- XCF1: the crossed fraction of the reference gathering "NOT COMPUTABLE here" - closure_2026_11_21/XCF1_crossed_fraction/RESULT.md:31.
- CLA2 scatter word NOT MEASURED - closure_2026_11_21/CLA2_clumpy_assembly_clean/RESULT.md:27; CLA3 resolution trend
  hypothesis "not tested" - closure_2026_11_21/CLA3_clumpy_dwarf_delivery/RESULT.md:38; CLA4 continuum D NOT AVAILABLE and
  a list of runs not run - closure_2026_11_21/CLA4_relaxation_or_physics/RESULT.md:19, :71.
- DTR1: SPARC dwarfs "not a clean test of the dwarf supply" - ELM13:525.
- GLR1 G2 / G3 NOT EVALUABLE on the slow edge - closure_2026_11_21/GLR1_held_charge_gas_loss_response/RESULT.md:18.
- RAD1: A5 (four relaxations, c_psi ~ 190-300 km/s) "a candidate for a frozen test, not a result"; 3D source not computed -
  ELM13:510-512; closure_2026_11_22/RAD1_slow_sink_window/RESULT.md:214.
- DSW1: thick wall (width ~R_k) not covered; label-space coupling not run; D6 NOT RUN - ELM13:414;
  closure_2026_11_22/DSW1_dynamical_switch/RESULT.md:13, :94.
- SHK1, SHK2 (cooling-relevant points), SHK3, SHK4: NOT EVALUABLE as frozen (see rows); SHK2 rich clusters not run
  (closure_2026_11_22/SHK2_shock_plus_cooling/RESULT.md:211); SHK3 interpenetrating / connected held regions not run (:96
  of SHK3 RESULT); SHK4 "Not decided here: whether the action allows held charge past its solvability edge" (ELM13:710-711),
  finer held core not run (closure_2026_11_22/SHK4_interpenetrating_phases/RESULT.md:39, :99).
- PMX1: whole lane NOT EVALUABLE (KA-D); runs reach only f_osc <= 0.011, no edge force; A = 1.0 incoherent NOT EVALUABLE -
  closure_2026_11_22/PMX1_phase_mixed_held_halo/RESULT.md:15, :20; ELM13:684-686.
- HRE2: every frozen physics word NOT EVALUABLE (KA-E); reading O "NOT EVALUABLE BEYOND THE SKIN FALL TIME" -
  closure_2026_11_22/HRE2_falling_edge_dynamics/RESULT.md:14-16, :108.
- MDF1: whether charge carries part of the tension not computed; cosmic and cluster brackets are brackets, not runs -
  closure_2026_11_22/MDF1_mass_defect_payment/RESULT.md:143, :149.
- NDT1 stability N3b NO VERDICT as frozen - closure_2026_11_22/NDT1_negative_dust_tail/RESULT.md:22.
- DEC1: Einstein-frame reading not computed; CMB / growth carried, not computed; not graded: a tensor speed engineered to
  follow the photon cone, and beyond-Horndeski terms changing lensing only inside matter -
  closure_2026_11_23/DEC1_decouple_phantom_from_charge/RESULT.md:19, :64; ELM13:779-780.
- Front candidate: an action for A1-A3 not derived; whether STP1's step theorem covers payment by the element's own
  kinetic energy "to be checked"; envelope mass from own supply; SPARC hand-over past R_e; H8rc at lowest masses and H9
  under an allowed junction; covariant form - closure_2026_11_22/FORMAL_MECHANISM_2026_11_23.md:70-79. PRF1's sharp front
  "Not run" - closure_2026_11_22/PRF1_pay_or_reflect_front/RESULT.md:10. EEK1's decisive KiDS test "Not run here" -
  closure_2026_11_22/EEK1_energy_edge_key/RESULT.md:8. Accretion-history ratio "NOT computed" -
  closure_2026_11_22/SYN_mutation_engines_2026_11_22.md:25. SKE1 every word tagged "HARNESS KA-C OPEN" -
  closure_2026_11_22/SKE1_sink_switch_mutation_engine/ske1_report.out:1.
- NED2: W2, W3 and every T row "Not answered, not computed" - closure_2026_11_20/NED2_second_law_mutation_search/RESULT.md:129;
  NED3: with native lines the forest and KiDS rows are NOT EVALUABLE - closure_2026_11_20/NED3_native_layout_audit/RESULT.md:10;
  NED5 frozen label NOT EVALUABLE - closure_2026_11_20/NED5_formation_test/RESULT.md:11.
- SLR2a: H4 and H7 "reached and not computed" - closure_2026_11_20/SLR2a_action_level_keys/RESULT.md:82; SLR2b K2-T: H8
  (RC100) "the likely failure, not computed" - closure_2026_11_20/SLR2b_key_level_keys/RESULT.md:70.
- GCR1: S1-1 to S1-3 not computed; a 3D gated collapse with the full Lagrangian region not done -
  closure_2026_11_20/GCR1_gated_collapse_run/RESULT.md:32; closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:112.
- Closure note's open item in one sentence: cold dust must turn into the law's standing halo as it settles (BCS1 O2) -
  closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:22-23, :104-107.
- AMW1 missing inputs: f_gal on the KiDS anchor to better than +-0.017, and LCDM's own-halo boundary beyond R200c -
  closure_2026_11_20/AMW1_amount_wall_same_rules/RESULT.md:13-16 (the IMF1 pin later reads W2 SPLITS in all 16 rows -
  closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md:131-135).
- 11-19: GLC1 BH masses and non-lensing totals NOT EVALUABLE (closure_2026_11_19/GLC1_required_charge_vs_gas_lost/RESULT.md:36, :84);
  GLC2 expelled-gas census "the record's own open test", G3 and G4 not computed
  (closure_2026_11_19/GLC2_charge_of_expelled_gas_rule/RESULT.md:57, :120); CDT1 resolved-curve HUD test not run
  (closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md:43); GLC3 inner-R500 group gas not tested
  (closure_2026_11_19/GLC3_where_the_gas_went/RESULT.md:106).

## Notes on missing verdict files and disagreements

- No RESULT.md: SKE1 (word taken from ske1_report.out:799), DLM1 (Lean only), SCR1 (words from bhl1/bhl2/cbk1/dwf1.json),
  G3C1 (README.md only), SLR1 (a requirement sheet, no verdict), ATR1 (RESULT.md exists but no criteria were frozen).
- SKV1's RESULT.md is identical to SKA2's (one combined result for both lanes).
- Stale status in synthesis files: MECHANISM_CANDIDATE_2026_11_23.md:27 and FORMAL_MECHANISM_2026_11_23.md:62 list PRF1
  as RUNNING, and SYN_mutation_engines_2026_11_22.md:5 lists FRW1 as running; their RESULT.md files print FAILS / FAILS and
  NOT FOUND.
- HRE2 collapse time in units of t0: RESULT.md:14 prints 0.030-0.057 t0; ELM13:605-606 prints 0.028-0.057 of t0 (the tex
  also splits 0.41-0.79 Gyr canonical / 0.39-0.75 Gyr alt, which the RESULT line does not).
- MBS1 REQUIREMENTS R2.4 (-7.5 to -21.9 M_b) and R2.7 (F_b <= 0.229-0.733) print single ranges spanning both footings,
  where CPF1 RESULT.md:38-39, :45-46 gives them per footing (-7.5 to -19.7 / -8.4 to -21.9; 0.253-0.733 / 0.229-0.663).
- KiDS miss of the truncated profile: NDT1 RESULT.md:26 prints 1.40-1.49 / 1.44-1.53 dex (z 0.3 cells); DEC1 conformal
  branch prints 1.320-1.485 / 1.361-1.526 dex over 8 cells and calls them "NDT1's truncated-profile numbers cell by cell"
  (ELM13:765-766); the cell sets differ, so the ranges differ.
- CLA1 (STILL SHORT) and CLA2 (DELIVERS / DELIVERS EXCEPT DWARFS) differ in graded words; CLA2 states CLA1 is superseded
  (ELM13:284-285).


kappa = 1/2 and the share 5.41 are FITTED. Rule 5 and rule 6 are rules, not solutions of the action.
