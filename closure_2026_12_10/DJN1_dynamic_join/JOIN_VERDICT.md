# DJN1 verdict: the time-dependent join of a falling and a held clock, read against the one-stiffness problem

2026-12-10. Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word, edits no other
lane's file. kappa = 1/2, 5.41 and L* stay FITTED. Rule 6 stays an input. Footings never pooled. Cold dark energy is a
gravitating field component. This file is the lead's reading of `RESULT.md` and `RESULT_A1.md`; it adds no number and
no theorem. Rebuilt by the lead from source in a fresh folder: `DJN1.lean` 113 declarations, `DJN1_A1.lean` 38, exit 0,
standard axioms only, 0 sorryAx, seven twins exit 1; the numbers and both sympy outputs reproduce byte for byte.

## Verdict in plain words

**The join does not separate the law from the cold term.** In the record's 1+1 weak-field equations of action (A), for
any smooth clock and any motion in time:

- the cold density is tied to the clock's rate at every event (`lock`), so the law is on at an event only where the
  cold density has a gradient there (`law_on_forces_gradient`), with the same stiffness as everywhere else;
- a region with no cold density has no law, whether the clock there falls, is held or does anything else
  (`no_third_option_any_motion`); and if the cold density stays within eps across an interval, the law's argument
  integrated across it is at most 2 K eps / mu^2 at every instant (`law_integral_bound`).

So a join that moves, forms or oscillates is **closed as a keep-out** for the one-stiffness problem, in the same way
the static join was (FPC1 A8, A11; BHS1 A1, A2). The time dependence buys nothing because the cold term's equation has
no time derivative in it.

## What the join is, from the same equations

- **One conserved charge.** N = rho + P_x is carried with the clock (`EL_theta`). It has two carriers: the cold
  density rho (pressure) and the law's phantom P_x. The split is fixed at every event by the one stiffness
  (`helmholtz`: S_xx - mu^2 S = K N at linear response, which is the record's share k^2 / (k^2 + mu^2), TFD1
  INITIAL_RESPONSE.md:5).
- **Held, falling, free.** A held zone's charge does not change in time (`held_box_charge_const`). A zone falling at
  the proper-time rate (S = 0, the stealth case) is empty (`falling_zone_empty`). A merely free-falling zone (S_x = 0)
  carries a uniform cold charge and no phantom (`freefall_zone_uniform`).
- **Switching on.** If a region's charge is zero at one time and not at a later one, charge crossed its boundary on a
  clock that was moving and not in the stealth state there (`charge_balance`, `switch_on_carrier`).
- **Equation of motion.** d_x (v_t + v v_x) = -K (rho_b + rho) + (W''(P) - K) P_x (`eom`). The clock is pulled by the
  baryons and by the cold part; the phantom part of its own charge exerts no force on it at linear response
  (`eom_linear`) and repels itself beyond. A held zone is where this vanishes: the law in differential form
  (`eom_held`).
- **Energy.** H_t + F_x = Phi d_t rho_b on shell (`energy_on_shell`). The only source is the baryons' changing
  density. This is the identity behind the record's no-outlet results (OUT1 RESULT.md:14; JCL1
  JOINT_CLOSURE_STATEMENT.md:79), now for any smooth clock and for a clock-time stiffness as well.
- **Supply.** With non-negative charge, the cold charge between a point of the law zone and the free-falling zone is
  at least the law's flux at that point (`supply_reading`, `supply_weighted`). For 6e10 solar masses of baryons the
  law's phantom mass at 99.5 kpc is 10.0 / 11.1 times the baryons (canonical / alt), so at least that much cold
  charge sits outside it (illustrative mass; `djn1_a1_numbers.out`).
- **A stiffness that depends on the clock's own time** takes one value across a held zone at each time
  (`held_theta_const`, `held_lock_m`), so it is a time-only switch; it breaks charge conservation only by
  -m'(theta) S^2 / (2 K), a relative 9e-10 to 9e-7 per e-fold for sound speeds of 13 to 400 km/s (`charge_source`).
  The record closed time-only switches (SLR1 REQUIREMENTS.md:56; census_A.md:23 against :24). CITED, not re-graded.

## The one-stiffness list after this lane

| candidate | status | where |
|---|---|---|
| any cold term f(cold density) | CLOSED, conditional on H and F; one static loophole named, closed by L or F | OSP1 RESULT.md:9 |
| stiffness keyed on local densities | CLOSED, conditional on D and the budget bracket | OSP2 RESULT.md:9 |
| a one-sided cold term | static: FPC1 A11 `L4_one_sided`; any motion: `lock_general` (rho_x e''(rho) = -(v_t + v v_x + Phi_x), so the law needs e'' != 0 and a gradient at the event) | this lane |
| a stiffness of clock time, mu_K(tau) | a time-only switch (PROVED on held zones); time-only switches closed by the record (CITED) | A1 T1, T2 |
| the time-dependent join | CLOSED as a keep-out (PROVED, 1+1 weak field) | D3 to D5 |
| keys on history | on record: entropy keys FAIL (EN1 RESULT.md:1, SE1 RESULT.md:1, CKC1 RESULT.md:13); nonlocal and history actions, no candidate survives (SLR1 census_A.md:114) | CITED |

No untested entry of the lead's list is left. This is closure in the record's member sense only (JCL1
JOINT_CLOSURE_STATEMENT.md:14-18): a term nobody has written is outside it.

## What the record already had on the join (lines opened and checked by the lead)

- Rule 6 is a rule, not a solution of the action (FORM6 FORM_B_SIX_RULES.md:28-31, :50-51); R_3 is a lane's
  construction (:41).
- A static held edge does not exist; a region bounded by P = 0 holds zero phantom charge (HRE1 RESULT.md:14, :29,
  :39-41). No static Lipschitz join around a point mass; a weak-class shell family with a free radius (BHS1 A1, A2).
- The charge is N = mu_K^2 h / K + div P, carried with the clock; a stationary interface cannot join a standing
  interior to inflow (codex_mass_budget_2026_11_14/latest_review/JUNCTION_THEOREM.md:123-124, :138, :143-144); ZBS2
  RESULT.md:20-24.
- The infall does not deliver the law's charge (CSD1 RESULT.md:12-14); nothing removes the infall energy (NED5
  RESULT.md:21-22); the tested clock does not produce the standing halo (TFD1 README.md).
- Owed by a formation theory, unchanged: evolve the conserved charge through the first crossing, say what makes the
  third passage special, and say where the infall energy goes (TFD1 README.md:36; JUNCTION_THEOREM.md:197).

## Limits

- 1+1 weak field. The covariant reduction is cited (JSS1 MEMBERS.md:27); covariantly the lock is the clock's
  kinematic identity A = -h grad ln Q with n = f'(Q) (JSS1 MEMBERS.md:29), which holds for any motion, but only the
  1+1 form is in Lean here.
- Smooth clocks only. Nothing is said past the first fold of the clock, and no forming galaxy is evolved.
- N >= 0 in the supply bound is a hypothesis. The closures cited in the table keep their own conditions.
- kappa = 1/2, 5.41 and L* stay FITTED; rule 6 stays an input; no gate word changes.

## Addendum (2026-12-10, later): the cited closure of a clock-time stiffness does not hold; see lane CTS1

Append-only. Nothing above is rewritten, and no DJN1 theorem is affected.

- This file (lines 47-49 and the table row "a stiffness of clock time") CITED the record's closure of time-only
  switches (SLR1 REQUIREMENTS.md:56; census_A.md:23 against :24) and did not re-grade it. Lane
  `closure_2026_12_10/CTS1_clock_time_stiffness_regrade/` re-graded it.
- The cited reason does not stand: it was graded on a lensing kernel the record corrected on 2026-11-07 (on the
  standing kernel census row R11 no longer contradicts R12, as GL3 had already recorded), and with a single-fluid
  pressure term that is not the growth law of this lane's own equations (CTS1.lean: `helmholtz_m`, `shares`,
  `growth_root`).
- CTS1's words: SPLIT GROWTH LAW PROVED; SHEET ROW R11 STALE ON THE STANDING KERNEL; LATE WINDOW, CAPPED HOST SET:
  OPEN (linear response; X-COP unchanged), [0.912, 1.00] / [0.759, 0.765] per Mpc; LATE WINDOW, UNCAPPED HOST BOUND:
  EMPTY BY ROWS.
- So the table above should read, for that row: "a time-only switch (PROVED on held zones); NOT closed by growth or
  lensing at linear response; open only on the capped host model, with a fitted history; nothing nonlinear
  evolved". The sentence that no untested entry of the lead's list is left was too strong: this entry is a
  candidate at the lowest tier, not a closed one.
- Unchanged: the join itself is a keep-out (the lock holds for any motion and for any m(theta)); rule 6 stays an
  input; kappa = 1/2, 5.41 and L* stay FITTED; no gate word changes.
